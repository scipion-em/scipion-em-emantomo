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
import json
import os
from os.path import join, basename
from unittest import mock

import mrcfile
import numpy as np

from pyworkflow.protocol.protocol import FunctionStep
from pyworkflow.utils import magentaStr
from tomo.objects import SetOfTomograms, Tomogram
from tomo.tests.protocol_test_utils import SyntheticInputsTest
from ..protocols import protocol_clip_tomograms as clipModule
from ..protocols.protocol_base import IN_TOMOS
from ..protocols import EmanProtTomoBoxing
from ..convert import jsonFilesFromSet, setCoords3D2Jsons, jsons2SetCoords3D
from tomo.objects import SetOfCoordinates3D, Coordinate3D
from tomo.constants import BOTTOM_LEFT_CORNER
from .test_eman_sta_classic_base import TestEmantomoStaClassicBase
from ..protocols import EmanProtTomoClip


class TestEmanTomoClipTomograms(TestEmantomoStaClassicBase):
    tomosImported = None
    newCenter = [645, 783, 251]
    newDimensions = [389, 335, 240]
    biggerXdim = 1200

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.tomosImported = super().runImportTomograms()
        x, y, z = cls.tomosImported.getDimensions()
        cls.origDimensions = [x, y, z]

    @classmethod
    def _runClipTomograms(cls, cx=None, cy=None, cz=None, dx=None, dy=None, dz=None, objectLabel=None):
        protClipTomograms = cls.newProtocol(EmanProtTomoClip,
                                            inputTomograms=cls.tomosImported,
                                            xc=cx,
                                            yc=cy,
                                            zc=cz,
                                            xDim=dx,
                                            yDim=dy,
                                            zDim=dz)
        if objectLabel:
            protClipTomograms.setObjLabel(objectLabel)
        cls.launchProtocol(protClipTomograms)
        outTomos = getattr(protClipTomograms, protClipTomograms._possibleOutputs.tomograms.name, None)
        cls.assertIsNotNone(outTomos, 'The tomograms were not generated.')
        return outTomos

    def test_clip_tomograms_new_dims_01(self):
        print(magentaStr("\n==> Clipping the tomograms with smaller new dimensions:"))
        outTomos = self._runClipTomograms(dx=self.newDimensions[0],
                                          dy=self.newDimensions[1],
                                          objectLabel='smaller xDim and yDim')
        self.checkTomograms(outTomos,
                            expectedSetSize=1,
                            expectedSRate=self.origSRate,  # This protocol does not change the sampling rate
                            expectedDimensions=[self.newDimensions[0], self.newDimensions[1], self.origDimensions[2]],
                            expectedOriginShifts=[-self.origDimensions[0] / 2 * self.origSRate,
                                                  -self.origDimensions[1] / 2 * self.origSRate,
                                                  -self.origDimensions[2] / 2 * self.origSRate])

    def test_clip_tomograms_new_dims_02(self):
        # TODO--> review whis one, I think the expected ortigin should be updated
        print(magentaStr("\n==> Clipping the tomograms with bigger new dimensions:"))
        outTomos = self._runClipTomograms(dx=self.biggerXdim,
                                          objectLabel='Bigger xDim')
        self.checkTomograms(outTomos,
                            expectedSetSize=1,
                            expectedSRate=self.origSRate,  # This protocol does not change the sampling rate
                            expectedDimensions=[self.biggerXdim, self.origDimensions[1], self.origDimensions[2]],
                            expectedOriginShifts=[-self.origDimensions[0] / 2 * self.origSRate,
                                                  -self.origDimensions[1] / 2 * self.origSRate,
                                                  -self.origDimensions[2] / 2 * self.origSRate])

    def test_tomograms_recenter(self):
        print(magentaStr("\n==> Re-centering the tomograms:"))
        outTomos = self._runClipTomograms(cx=self.newCenter[0],
                                          cy=self.newCenter[1],
                                          cz=self.newCenter[2],
                                          objectLabel='Re-centered only')
        self.checkTomograms(outTomos,
                            expectedSetSize=1,
                            expectedSRate=self.origSRate,  # This protocol does not change the sampling rate
                            expectedDimensions=[self.origDimensions[0], self.origDimensions[1], self.origDimensions[2]],
                            expectedOriginShifts=[-self.newCenter[0] * self.origSRate,
                                                  -self.newCenter[1] * self.origSRate,
                                                  -self.newCenter[2] * self.origSRate])

    def test_clip_tomograms_and_recenter(self):
        print(magentaStr("\n==> Clipping and re-centering the tomograms:"))
        outTomos = self._runClipTomograms(cx=self.newCenter[0],
                                          cy=self.newCenter[1],
                                          cz=self.newCenter[2],
                                          dx=self.newDimensions[0],
                                          dy=self.newDimensions[1],
                                          dz=self.newDimensions[2],
                                          objectLabel='Clipped and Re-centered')
        self.checkTomograms(outTomos,
                            expectedSetSize=1,
                            expectedSRate=self.origSRate,  # This protocol does not change the sampling rate
                            expectedDimensions=[self.newDimensions[0], self.newDimensions[1], self.newDimensions[2]],
                            expectedOriginShifts=[-self.newCenter[0] * self.origSRate,
                                                  -self.newCenter[1] * self.origSRate,
                                                  -self.newCenter[2] * self.origSRate])


class TestEmanTomoClipSteps(SyntheticInputsTest):
    """Steps of the tomogram clipping, with e2proc3d.py simulated: it writes the clipped tomogram."""

    def setUp(self):
        super().setUp()
        self.failing = set()  # Input file names whose clipping fails

    def _tomoSet(self, files):
        """Tomograms {tsId: file name relative to the test folder}."""
        tomos = SetOfTomograms(filename=self._newSetFile('tomos'))
        tomos.setSamplingRate(1.0)
        for tsId, fileName in files.items():
            fn = join(self.dataDir, fileName)
            os.makedirs(os.path.dirname(fn), exist_ok=True)
            with mrcfile.new(fn, overwrite=True) as mrc:
                mrc.set_data(np.full((16, 16, 16), int(tsId[-1]), dtype=np.float32))
            tomo = Tomogram(location=fn)
            tomo.setTsId(tsId)
            tomo.setSamplingRate(1.0)
            tomos.append(tomo)
        tomos.write()
        return self._publish(tomos)

    def _newProt(self, files=None):
        prot = self.proj.newProtocol(EmanProtTomoClip, xDim=8, yDim=8, zDim=8)
        getattr(prot, IN_TOMOS).copy(self._tomoSet(files or {'TS_01': 'TS_01.mrc', 'TS_02': 'TS_02.mrc'}))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        return prot

    def _steps(self, prot):
        steps = []

        def insert(func, *args, **kwargs):
            steps.append((func, args))
            return len(steps)

        with mock.patch.object(prot, '_insertFunctionStep', side_effect=insert):
            prot._insertAllSteps()
        return steps

    def _run(self, prot, steps=None):
        def runJob(log, program, args, cwd=None, **kwargs):
            inFn, outFn = args.split()[:2]
            if basename(os.path.realpath(join(cwd, inFn))) in self.failing:
                raise Exception('e2proc3d.py failed')
            with mrcfile.open(join(cwd, inFn)) as inMrc, mrcfile.new(join(cwd, outFn), overwrite=True) as mrc:
                mrc.set_data(inMrc.data[:8, :8, :8].copy())

        with mock.patch.object(clipModule, 'runJob', side_effect=runJob):
            for func, args in steps or self._steps(prot):
                func(*args)

    @staticmethod
    def _clipped(prot):
        """{tsId: value of its clipped tomogram}"""
        tomos = getattr(prot, clipModule.clipTomogramsOuts.tomograms.name, None)
        result = {}
        for tomo in (tomos or []):
            with mrcfile.open(tomo.getFileName()) as mrc:
                result[tomo.getTsId()] = float(mrc.data.mean())
        return result

    def testATomogramThatFailsDoesNotStopTheOthers(self):
        prot = self._newProt()
        self.failing = {'TS_01.mrc'}

        self._run(prot)

        self.assertEqual(self._clipped(prot), {'TS_02': 2.0})

    def testWhatWasPublishedSurvivesAContinue(self):
        prot = self._newProt()
        steps = self._steps(prot)
        self._run(prot, [(f, a) for f, a in steps if a and a[0] in ('TS_01',) or
                         (a and not isinstance(a[0], str) and a[0].getTsId() == 'TS_01')])

        # Continue loads the run as it was stored and runs what is left
        prot = self.proj.getProtocol(prot.getObjId())
        self._run(prot, [(f, a) for f, a in self._steps(prot) if not a or
                         (a[0] if isinstance(a[0], str) else a[0].getTsId()) == 'TS_02'])

        self.assertEqual(self._clipped(prot), {'TS_01': 1.0, 'TS_02': 2.0})

    def testTomogramsWithTheSameFileNameKeepTheirOwnClip(self):
        prot = self._newProt({'TS_01': 'a/tomo.mrc', 'TS_02': 'b/tomo.mrc'})

        self._run(prot)

        self.assertEqual(self._clipped(prot), {'TS_01': 1.0, 'TS_02': 2.0})

    def testTheStepsRunFromTheirPersistedArguments(self):
        prot = self._newProt({'TS_01': 'TS_01.mrc'})

        stored = [json.loads(FunctionStep(func, func.__name__, *args).argsStr.get()) for func, args in self._steps(prot)]

        self.assertTrue(all(args in ([], ['TS_01']) for args in stored),
                        "Some steps store objects instead of the tsId: %s" % stored)


class TestEmanBoxingCoordinates(SyntheticInputsTest):
    """How the boxing GUI gets the coordinates to modify, and reads the ones it saves."""

    def _tomos(self, tsIds=('TS_01', 'TS_02')):
        return self._volumeSet('tomos', SetOfTomograms, Tomogram, {tsId: (32, 32, 32) for tsId in tsIds})

    def _coords(self, tomos, perTomo):
        """Coordinates {tsId: [(x, y, z)]} (bottom left corner)."""
        coords = SetOfCoordinates3D(filename=self._newSetFile('coords'))
        coords.setSamplingRate(1.0)
        coords.setBoxSize(8)
        coords.setPrecedents(tomos)
        for tomo in [tomo.clone() for tomo in tomos.get()]:
            for x, y, z in perTomo.get(tomo.getTsId(), []):
                coord = Coordinate3D()
                coord.setVolume(tomo)
                coord.setPosition(x, y, z, BOTTOM_LEFT_CORNER)
                coord.setGroupId(1)
                coords.append(coord)
        coords.write()
        return self._publish(coords)

    def testTheJsonFilesOfTheTomogramsAreListed(self):
        tomos = self._tomos()

        jsonFiles, tomoFiles = jsonFilesFromSet(tomos.get(), self.dataDir)

        self.assertEqual(sorted(basename(fn) for fn in jsonFiles),
                         ['%s-tomos_TS_01_info.json' % basename(self.dataDir),
                          '%s-tomos_TS_02_info.json' % basename(self.dataDir)])
        self.assertEqual(sorted(basename(fn) for fn in tomoFiles), ['tomos_TS_01.mrc', 'tomos_TS_02.mrc'])

    def testEachTomogramGetsItsOwnCoordinates(self):
        tomos = self._tomos()
        coords = self._coords(tomos, {'TS_02': [(5, 6, 7)]})  # None in TS_01
        jsonFiles, _ = jsonFilesFromSet(tomos.get(), self.dataDir)

        setCoords3D2Jsons(jsonFiles, coords.get())

        written = {basename(fn): json.load(open(fn))['boxes_3d'] for fn in jsonFiles if os.path.exists(fn)}
        self.assertEqual(written, {'%s-tomos_TS_02_info.json' % basename(self.dataDir): [[5, 6, 7, 'manual', 0.0, 0]]})

    def testThePreviousCoordinatesAreOnlyCopiedWhenModifyingThem(self):
        tomos = self._tomos()
        prot = self.proj.newProtocol(EmanProtTomoBoxing, selection=1)  # No
        prot.inputTomograms.copy(tomos)
        prot.inputCoordinates.copy(self._coords(tomos, {'TS_01': [(5, 6, 7)]}))
        steps = []
        with mock.patch.object(prot, '_insertFunctionStep', side_effect=lambda f, *a, **k: steps.append(f)):
            prot._insertAllSteps()

        self.assertNotIn('copyInputCoords', [getattr(f, '__name__', f) for f in steps])

    def testSavedCoordinatesWithoutAClassZeroAreRead(self):
        tomos = self._tomos(['TS_01'])
        prot = self.proj.newProtocol(EmanProtTomoBoxing)
        prot.inputTomograms.copy(tomos)
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        infoPath = prot._getExtraPath('info')
        os.makedirs(infoPath)
        with open(join(infoPath, 'x-tomos_TS_01_info.json'), 'w') as f:
            json.dump({'boxes_3d': [[5, 6, 7, 'manual', 0.0, 1]],
                       'class_list': {'1': {'boxsize': 8, 'name': 'particles_01'}}}, f)

        jsons2SetCoords3D(prot, tomos.get(), infoPath)

        coords = [output for _, output in prot.iterOutputAttributes()][0]
        self.assertEqual((coords.getSize(), coords.getBoxSize()), (1, 8))
