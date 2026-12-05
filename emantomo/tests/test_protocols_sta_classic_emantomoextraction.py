# **************************************************************************
# *
# * Authors:    Scipion Team (scipion@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
import os
import re
from os.path import join, basename
from unittest import mock

import mrcfile
import numpy as np

from pyworkflow.utils import magentaStr
from tomo.constants import SCIPION
from tomo.objects import SetOfTomograms, Tomogram, SetOfCoordinates3D, Coordinate3D, SetOfSubTomograms, SubTomogram
from tomo.tests.protocol_test_utils import SyntheticInputsTest
from pwem.objects import Transform
from ..protocols import protocol_extraction_from_tomo as extraction
from tomo.constants import TR_EMAN
from tomo.protocols import ProtTomoExtractCoords
from tomo.protocols.protocol_extract_coordinates import Output3dCoordExtraction
from tomo.tests import DataSetEmd10439
from .test_eman_sta_classic_base import TestEmantomoStaClassicBase
from ..protocols.protocol_extraction_from_tomo import OTHER, SAME_AS_PICKING, OutputExtraction, EmanProtTomoExtraction


class TestEmanTomoExtractionStaClassic(TestEmantomoStaClassicBase):
    """This class check if the protocol to extract subtomograms
    in Eman works properly.
    """

    tomosImported = None
    tomosBinned = None
    coordsImported = None

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.tomosImported, cls.coordsImported, cls.tomosBinned = cls.runPreviousProtocols()
        cls.coordExtremeValsBin2 = super().getMinAndMaxCoordValuesFromSet(cls.coordsImported)
        cls.subtomosSameAsPicking = super().runExtractSubtomograms(cls.coordsImported, boxSize=super().boxSize / 2)
        cls.subtomosAnotherTomo = super().runExtractSubtomograms(cls.coordsImported,
                                                                 tomoSource=OTHER,
                                                                 tomograms=cls.tomosImported,
                                                                 boxSize=super().boxSize)

        cls.subtomosFromSubtomos = super().runExtractSubtomograms(cls.subtomosSameAsPicking,
                                                                  boxSize=super().boxSize / 2,
                                                                  label="Extraction from subtomograms")

    @classmethod
    def runPreviousProtocols(cls):
        tomoImported = super().runImportTomograms()  # Import tomograms
        tomosBinned = super().runBinTomograms(tomoImported)  # Bin the tomogram to make it smaller
        coordsImported = super().runImport3dCoords(
            tomosBinned,
            cls.ds.getFile(DataSetEmd10439.coords39Sqlite.name))  # Import coordinates

        return tomoImported, coordsImported, tomosBinned

    @classmethod
    def runExtract3dCoords(cls, inputSubTomos=None, inputTomos=None, boxSize=None):
        print(magentaStr("\n==> Extracting the 3D coordinates:"))
        protExtract3dCoords = cls.newProtocol(ProtTomoExtractCoords,
                                              inputSubTomos=inputSubTomos,
                                              inputTomos=inputTomos,
                                              boxSize=boxSize)

        cls.launchProtocol(protExtract3dCoords)
        coordsExtracted = getattr(protExtract3dCoords, Output3dCoordExtraction.coordinates3d.name, None)
        cls.assertIsNotNone(coordsExtracted, "There was a problem with the 3d coordinates extraction")
        return coordsExtracted

    def test_extractParticlesSameAsPicking(self):
        # The imported 3d coordinates were picked from the binned tomogram
        self.checkExtractedSubtomos(self.coordsImported, self.subtomosSameAsPicking,
                                    expectedSetSize=self.nParticles,
                                    expectedSRate=self.binnedSRate,
                                    expectedBoxSize=self.binnedBoxSize,
                                    convention=TR_EMAN,
                                    orientedParticles=True)  # The coords imported were picked with PySeg

    def test_extractParticlesSameAsPickingSubtomos(self):
        # The imported 3d coordinates were picked from the binned tomogram
        self.checkExtractedSubtomos(self.coordsImported, self.subtomosFromSubtomos,
                                    expectedSetSize=self.nParticles,
                                    expectedSRate=self.binnedSRate,
                                    expectedBoxSize=self.binnedBoxSize,
                                    convention=TR_EMAN,
                                    orientedParticles=True)  # The coords imported were picked with PySeg

    def test_extractParticlesOtherTomoSource(self):
        self.checkExtractedSubtomos(self.coordsImported, self.subtomosAnotherTomo,
                                    expectedSetSize=self.nParticles,
                                    expectedSRate=self.origSRate,
                                    expectedBoxSize=self.boxSize,
                                    convention=TR_EMAN,
                                    orientedParticles=True)  # The coords imported were picked with PySeg

    # __________________________________________________________________________________________________________________
    # NOTE:
    # Although the coordinates extraction is not a part of the plugin emantomo, a part of its functionality
    # will be tested here as it has a very direct relation with the particle extraction. In the coordinates
    # extraction a new set of coordinates is generated, so in this case not only the shifts but the coordinates
    # are expected to be scaled properly according to the sampling rate of the introduced tomograms.
    # __________________________________________________________________________________________________________________

    def test_extract3dCoordsToBiggerTomo(self):
        """Subtomos extracted from the same tomo used for the picking, which was at bin 2. Coordinates will
        be extracted to the original size (unbinned)."""
        extractedCoords = self.runExtract3dCoords(inputSubTomos=self.subtomosSameAsPicking,
                                                  inputTomos=self.tomosImported,
                                                  boxSize=self.boxSize)

        self.checkExtracted3dCoordinates(self.coordsImported, extractedCoords,
                                         expectedSetSize=self.nParticles,
                                         expectedSRate=self.origSRate,
                                         expectedBoxSize=self.boxSize,
                                         convention=TR_EMAN,
                                         positionTol=1,
                                         shiftTol=1,
                                         orientedParticles=True)  # The coords imported were picked with PySeg

    def test_extract3dCoordsToSmallerTomo(self):
        """Subtomos extracted from the another tomo source, which was unbinned. Coordinates will
        be extracted to bin 2."""
        extractedCoords = self.runExtract3dCoords(inputSubTomos=self.subtomosAnotherTomo,
                                                  inputTomos=self.tomosBinned,
                                                  boxSize=self.binnedBoxSize)

        self.checkExtracted3dCoordinates(self.coordsImported, extractedCoords,
                                         expectedSetSize=self.nParticles,
                                         expectedSRate=self.binnedSRate,
                                         expectedBoxSize=self.binnedBoxSize,
                                         convention=TR_EMAN,
                                         positionTol=1,
                                         shiftTol=1,
                                         orientedParticles=True)  # The coords imported were picked with PySeg

    def test_extract3dCoordsToTheSameTomo(self):
        """Subtomos extracted from the same tomo used for the picking, which was at bin 2. Coordinates will
               be extracted to the same tomogram."""
        extractedCoords = self.runExtract3dCoords(inputSubTomos=self.subtomosSameAsPicking,
                                                  inputTomos=self.tomosBinned,
                                                  boxSize=self.binnedBoxSize)

        self.checkExtracted3dCoordinates(self.coordsImported, extractedCoords,
                                         expectedSetSize=self.nParticles,
                                         expectedSRate=self.binnedSRate,
                                         expectedBoxSize=self.binnedBoxSize,
                                         convention=TR_EMAN,
                                         positionTol=1,
                                         shiftTol=1,
                                         orientedParticles=True)  # The coords imported were picked with PySeg


class TestEmanExtractionFromTomoSteps(SyntheticInputsTest):
    """Steps of the extraction from tomograms, with what EMAN does simulated: e2spt_boxer_old.py boxes the
    coordinates in order but skips the empty boxes, and e2proc3d.py unstacks the boxes into numbered files."""

    def setUp(self):
        super().setUp()
        self.boxed = {}  # {tsId: coordinates EMAN boxed, as in the header of its stack}
        self.skipped = set()  # Lines of the coordinates file that EMAN finds empty
        self.boxerFails = set()  # tsIds whose boxing fails

    def _coordsPointer(self, positions, tsIds=('TS_01',)):
        """Coordinates at the given positions (SCIPION convention) in each tomogram."""
        tomos = self._volumeSet('tomos', SetOfTomograms, Tomogram, {tsId: (64, 64, 64) for tsId in tsIds})
        coords = SetOfCoordinates3D(filename=self._newSetFile('coords'))
        coords.setSamplingRate(1.0)
        coords.setBoxSize(8)
        coords.setPrecedents(tomos)
        for tomo, (x, y, z) in [(tomo.clone(), position) for tomo in tomos.get() for position in positions]:
            coord = Coordinate3D()
            coord.setVolume(tomo)
            coord.setX(x, SCIPION)
            coord.setY(y, SCIPION)
            coord.setZ(z, SCIPION)
            coord.setMatrix(np.eye(4))
            coords.append(coord)
        coords.write()
        return self._publish(coords)

    def _newExtraction(self, inputPointer):
        prot = self.proj.newProtocol(EmanProtTomoExtraction, tomoSource=SAME_AS_PICKING, boxSize=8)
        prot.inputCoordinates.copy(inputPointer)
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        prot._initialize()
        return prot

    def _eman(self, prot):
        def runJob(program, args, cwd=None, **kwargs):
            if 'e2spt_boxer' in program:
                coordsFn = re.search(r'--coords (\S+)', args).group(1)
                tsId = basename(coordsFn).split('.')[0]
                if tsId in self.boxerFails:
                    raise Exception('e2spt_boxer_old.py failed')
                with open(join(cwd, coordsFn)) as f:
                    lines = [line.split() for line in f]
                self.boxed[tsId] = [[int(round(float(v))) for v in line] for i, line in enumerate(lines)
                                    if i not in self.skipped]
                path = re.search(r'--path (\S+)', args)
                stem = join(cwd, path.group(1) if path else 'sptboxer')
                number = 1
                while os.path.exists('%s_%02d' % (stem, number)):  # EMAN numbers a new folder in each run
                    number += 1
                outDir = '%s_%02d' % (stem, number)
                os.makedirs(outDir)
                open(join(outDir, 'basename.hdf'), 'w').close()
            elif '--unstacking' in args:
                stackFn, outFn = args.split()[1:3]
                tsId = basename(stackFn).split('.')[0]
                n = len(self.boxed[tsId])
                for i in range(n):
                    with mrcfile.new('%s-%s.mrc' % (outFn[:-4], str(i + 1).zfill(len(str(n)))), overwrite=True) as mrc:
                        mrc.set_data(np.full((8, 8, 8), i, dtype=np.float32))

        class Header:
            def __init__(handler, fileName):
                handler.tsId = basename(fileName).split('.')[0]

            def get3dCoordsFrom3dStack(handler, scaleFactor=1, invertZ=False):
                return [[float(v) for v in coords] for coords in self.boxed[handler.tsId]]

        return mock.patch.object(prot, 'runJob', side_effect=runJob), \
            mock.patch.object(extraction, 'EmanHdf5Handler', Header, create=True)

    def _extract(self, prot, tsId='TS_01'):
        patchJob, patchHeader = self._eman(prot)
        with patchJob, patchHeader:
            prot.writeSetOfCoordinates3D(tsId)
            prot.extractParticles(tsId)
            prot.convertOutput(tsId)
            prot.createOutputStep(tsId)
        return getattr(prot, OutputExtraction.subtomograms.name, None)

    @staticmethod
    def _contents(subtomos):
        """{subtomogram file number: rounded SCIPION coordinates}"""
        result = {}
        for subtomo in subtomos.iterSubtomos():
            coord = subtomo.getCoordinate3D()
            number = int(subtomo.getFileName()[:-4].rsplit('-', 1)[1])
            result[number] = (coord.getX(SCIPION), coord.getY(SCIPION), coord.getZ(SCIPION))
        return result

    def testAnEmptyBoxSkippedByEmanDoesNotShiftTheOtherParticles(self):
        prot = self._newExtraction(self._coordsPointer([(-10, -10, -10), (0, 0, 0), (10, 10, 10)]))
        self.skipped = {1}  # The box of (0, 0, 0) is empty

        subtomos = self._extract(prot)

        self.assertEqual(self._contents(subtomos), {1: (-10, -10, -10), 2: (10, 10, 10)})

    def testTheRoundingOfEachAxisGoesToItsOwnShift(self):
        prot = self._newExtraction(self._coordsPointer([(10.4, 20.2, 30.3)]))

        subtomo = self._extract(prot).getFirstItem()

        shifts = subtomo.getTransform().getMatrix()[:3, 3]
        np.testing.assert_allclose(shifts, [10 - 10.4, 20 - 20.2, 30 - 30.3], atol=1e-6)

    def testOnlyTheSubtomogramsOfTheSetAreExtracted(self):
        coordsPointer = self._coordsPointer([(-10, -10, -10), (0, 0, 0), (10, 10, 10)])
        coords = coordsPointer.get()
        # A set of subtomograms with the particle at (0, 0, 0) only
        subtomos = SetOfSubTomograms(filename=self._newSetFile('subtomos'))
        subtomos.setSamplingRate(1.0)
        subtomos.setCoordinates3D(coordsPointer)
        stack = join(self.dataDir, 'subtomo.mrc')
        with mrcfile.new(stack, overwrite=True) as mrc:
            mrc.set_data(np.zeros((8, 8, 8), dtype=np.float32))
        coord = coords[2]
        subtomo = SubTomogram(location=stack)
        subtomo.setSamplingRate(1.0)
        subtomo.setCoordinate3D(coord)
        subtomo.setVolName(coord.getTomoId())
        subtomo.setTransform(Transform(np.eye(4)))
        subtomos.append(subtomo)
        subtomos.write()
        prot = self._newExtraction(self._publish(subtomos))

        extracted = self._extract(prot)

        self.assertEqual(list(self._contents(extracted).values()), [(0, 0, 0)])

    def testTwoTomogramsExtractedAtTheSameTimeKeepTheirOwnParticles(self):
        prot = self._newExtraction(self._coordsPointer([(-10, -10, -10)]))
        patchJob, _ = self._eman(prot)
        with patchJob:
            prot.writeSetOfCoordinates3D('TS_01')
            # Another tomogram extracted in parallel left its EMAN folder before this one
            os.makedirs(prot._getExtraPath('sptboxer_01'))
            prot.extractParticles('TS_01')

        self.assertTrue(os.path.exists(prot._getOutHdfCoordsStack('TS_01')))

    def _published(self, prot):
        subtomos = getattr(prot, OutputExtraction.subtomograms.name, None)
        return sorted(subtomo.getCoordinate3D().getTomoId() for subtomo in subtomos.iterSubtomos()) if subtomos else []

    def testATomogramThatFailsDoesNotStopTheOthers(self):
        prot = self._newExtraction(self._coordsPointer([(-10, -10, -10)], tsIds=('TS_01', 'TS_02')))
        self.boxerFails = {'TS_01'}

        self._extract(prot, 'TS_01')
        self._extract(prot, 'TS_02')
        prot.closeOutputSet()

        self.assertEqual(self._published(prot), ['TS_02'])
        self.assertTrue(getattr(prot, OutputExtraction.subtomograms.name).isStreamClosed())

    def testRepeatedConversionAndOutputStepsPublishOnce(self):
        prot = self._newExtraction(self._coordsPointer([(-10, -10, -10), (10, 10, 10)]))
        self._extract(prot)

        patchJob, patchHeader = self._eman(prot)
        with patchJob, patchHeader:  # Run again (they were not marked as finished before a crash)
            prot.convertOutput('TS_01')
            prot.createOutputStep('TS_01')

        self.assertEqual(self._published(prot), ['TS_01', 'TS_01'])

    def testThePublishedParticlesAreStored(self):
        prot = self._newExtraction(self._coordsPointer([(-10, -10, -10), (10, 10, 10)]))
        self._extract(prot)

        # As another run, or a Continue, reads it
        stored = self.proj.getProtocol(prot.getObjId())

        self.assertEqual(self._published(stored), ['TS_01', 'TS_01'])
