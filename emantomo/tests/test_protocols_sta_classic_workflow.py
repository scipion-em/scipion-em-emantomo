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
# from os.path import exists
import json
import os
from os.path import join, exists
from unittest import mock

import mrcfile
import numpy as np

from pwem.objects import Transform, VolumeMask
from pyworkflow.utils import magentaStr
from tomo.tests.protocol_test_utils import SyntheticInputsTest
from ..constants import SPT_00_DIR, INPUT_PTCLS_LST, THREED_01
from ..objects import EmanParticle, EmanSetOfParticles
from ..protocols import EmanProtSubTomoAverage
from ..protocols.protocol_average_subtomos import OutputsAverageSubtomos
from ..protocols import protocol_tomo_subtomogram_refinement as classicRefinement
from ..convert import convert as emanConvert
from tomo.objects import SetOfSubTomograms, SubTomogram, SetOfTomograms, Tomogram
from ..protocols.protocol_template_matching import OutputsTemplateMatch
from ..protocols.protocol_base import IN_TOMOS, REF_VOL
from tomo.tests import DataSetEmd10439
from .test_eman_sta_classic_base import TestEmantomoStaClassicBase
# from ..constants import SPTCLS_00_DIR
from tomo.constants import TR_EMAN
from ..protocols import EmanProtTomoInitialModel, EmanProtTemplateMatching
from ..protocols.protocol_extraction_from_tomo import SAME_AS_PICKING
# from emantomo.protocols.deprecated_20230914.protocol_pca_kmeans_classify_subtomos import pcaOutputObjects, EmanProtPcaKMeansClassifySubtomos
from ..protocols.protocol_tomo_initialmodel import OutputsInitModel
from ..protocols.protocol_tomo_subtomogram_refinement import EmanTomoRefinementOutputs, EmanProtTomoRefinement


class TestEmanTomoAverageSubtomogramsStaClassic(TestEmantomoStaClassicBase):

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.runPreviousProtocols()

    @classmethod
    def runPreviousProtocols(cls):
        try:
            cls.tomoImported = cls.runImportTomograms()  # Import tomograms
            cls.coordsImported = cls.runImport3dCoords(
                cls.tomoImported,
                cls.ds.getFile(DataSetEmd10439.coords39Bin4Sqlite.name))  # Import the coordinates from the binned tomogram
            # Extract subtomograms
            cls.subtomosExtracted = cls.runExtractSubtomograms(cls.coordsImported,
                                                               tomoSource=SAME_AS_PICKING,
                                                               boxSize=cls.boxSize)
        except Exception as e:
            raise Exception('Some of the previous protocols failed --> \n%s' % e)

    def test_averageSubtomograms(self):
        avgSubtomo = super().runAverageSubtomograms()
        super().checkAverage(avgSubtomo,
                             expectedSRate=self.origSRate,
                             expectedBoxSize=self.boxSize)


class TestEmanTomoInitialModelStaClassic(TestEmantomoStaClassicBase):
    avgSubtomo = None

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.runPreviousProtocols()

    @classmethod
    def runPreviousProtocols(cls):
        try:
            cls.tomoImported = cls.runImportTomograms()  # Import tomograms
            cls.coordsImported = cls.runImport3dCoords(
                cls.tomoImported,
                cls.ds.getFile(DataSetEmd10439.coords39Bin4Sqlite.name))  # Import the coordinates from the binned tomogram
            # Extract subtomograms
            cls.subtomosExtracted = cls.runExtractSubtomograms(cls.coordsImported,
                                                               tomoSource=SAME_AS_PICKING,
                                                               boxSize=cls.boxSize)
            cls.avgSubtomo = super().runAverageSubtomograms()
        except Exception as e:
            raise Exception('Some of the previous protocols failed --> \n%s' % e)

    @classmethod
    def runGenInitialModel(cls):
        print(magentaStr("\n==> Generating the initial model:"))
        protInitModel = cls.newProtocol(EmanProtTomoInitialModel,
                                        particles=cls.subtomosExtracted,
                                        reference=cls.avgSubtomo,
                                        numberOfIterations=2)
        cls.launchProtocol(protInitModel)
        initModel = getattr(protInitModel, OutputsInitModel.average.name, None)
        cls.assertIsNotNone(initModel, "There was a problem calculating the initial model")
        return initModel

    def test_genInitialModel(self):
        initModel = self.runGenInitialModel()
        super().checkAverage(initModel,
                             expectedSRate=self.origSRate,
                             expectedBoxSize=self.boxSize,
                             hasHalves=False)


# class TestEmanTomoPcaClassificationStaClassic(TestEmantomoStaClassicBase):
#     pcaNumClasses = 2
#     mask = None
#
#     @classmethod
#     def setUpClass(cls):
#         super().setUpClass()
#         cls.pcaResults = cls.genTestPcaClassifResults()
#         cls.runPreviousProtocols()
#
#     @classmethod
#     def runPreviousProtocols(cls):
#         try:
#             cls.mask = super().runCreate3dMask()  # Generate a mask
#             super().runPreviousProtocols()
#         except Exception as e:
#             raise Exception('Some of the previous protocols failed --> \n%s' % e)
#
#     @staticmethod
#     def genTestPcaClassifResults():
#         # keys --> classId, values --> subtomogram indices in the stack generated by eman
#         # (the same as the objId of the particles)
#         return {1: [0, 1, 10, 11, 15, 18, 2, 22, 27, 28, 3, 4, 5, 6, 7, 8, 9],
#                 2: [12, 13, 14, 16, 17, 19, 20, 21, 23, 24, 25, 26, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38]}
#
#     @classmethod
#     def runPcaClassification(cls, mask=None):
#         print(magentaStr("\n==> Running a PCA classification of the subtomograms:"))
#         argDict = {
#             'inSubtomos': cls.subtomosExtracted,
#             'nClass': cls.pcaNumClasses
#         }
#         objLabel = 'PCA classif'
#         if mask:
#             argDict['mask'] = mask
#             objLabel += ' with mask'
#
#         protPcaClassif = cls.newProtocol(EmanProtPcaKMeansClassifySubtomos, **argDict)
#         protPcaClassif.setObjLabel(objLabel)
#         cls.launchProtocol(protPcaClassif)
#         return protPcaClassif
#
#     @staticmethod
#     def getRepresentativeTestName(prot, classId, ext='.mrc'):
#         return prot._getExtraPath(SPTCLS_00_DIR, 'threed_%02i%s' % (classId, ext))
#
#     @staticmethod
#     def getRepresentativeTestHalves(prot, classId):
#         ext = '.mrc'
#         pathAndBaseName = TestEmanTomoPcaClassificationStaClassic.getRepresentativeTestName(prot, classId, ext='')
#         return [pathAndBaseName + '_even' + ext, pathAndBaseName + '_odd' + ext]
#
#     def test_pcaClassifWithoutMask(self):
#         pcaProt = self.runPcaClassification()
#         self.checkPcaResults(pcaProt)
#
#     def test_pcaClassifWithMask(self):
#         pcaProt = self.runPcaClassification(mask=self.mask)
#         self.checkPcaResults(pcaProt)
#
#     def checkPcaResults(self, protPca):
#         outSubtomos = getattr(protPca, pcaOutputObjects.subtomograms.name, None)
#         outClasses = getattr(protPca, pcaOutputObjects.classes.name, None)
#         outAverages = getattr(protPca, pcaOutputObjects.representatives.name, None)
#
#         # CHECK SUBTOMO OUTPUT SET
#         # Output set size must be lower or equal than the input set because some classes can have been purged
#         testBozSize = (super().binnedBoxSize, super().binnedBoxSize, super().binnedBoxSize)
#         self.assertLessEqual(outSubtomos.getSize(), super().nParticles)
#         self.assertEqual(outSubtomos.getSamplingRate(), super().binnedSRate)
#         self.assertEqual(outSubtomos.getDim(), testBozSize)
#         # The subtomograms haven't been previously classified --> Each must have a classId in range(1, nClasses + 1)
#         subtomoClassRange = range(1, self.pcaNumClasses + 1)
#         for subtomo in outSubtomos:
#             self.assertTrue(subtomo.getClassId() in subtomoClassRange)
#             self.assertEqual(subtomo.getSamplingRate(), super().binnedSRate)
#             self.assertEqual(subtomo.getDim(), testBozSize)
#
#         # CHECK CLASSES OUTPUT SET
#         self.assertSetSize(outClasses, self.pcaNumClasses)
#         for class3d in outClasses:
#             representative = class3d.getRepresentative()
#             classId = class3d.getObjId()
#             self.assertEqual(class3d.getSamplingRate(), super().binnedSRate)
#             self.assertTrue(exists(representative.getFileName()))
#             # The object id of each class corresponds to the class id number
#             self.assertEqual(representative.getFileName(), self.getRepresentativeTestName(protPca, classId))
#             self.assertTrue(representative.getHalfMaps(), self.getRepresentativeTestHalves(protPca, classId))
#             for subtomo in class3d:
#                 self.assertEqual(subtomo.getClassId(), classId)
#
#         # CHECK AVERAGES OUTPUT SET
#         self.assertSetSize(outAverages, self.pcaNumClasses)
#         for avg in outAverages:
#             self.assertEqual(avg.getSamplingRate(), super().binnedSRate)
#             # The object id of each class corresponds to the class id number
#             classId = avg.getClassId()
#             self.assertEqual(classId, avg.getObjId())
#             self.assertEqual(avg.getFileName(), self.getRepresentativeTestName(protPca, classId))
#             self.assertTrue(avg.getHalfMaps(), self.getRepresentativeTestHalves(protPca, classId))


class TestEmanTomoSubtomogramRefinementStaClassic(TestEmantomoStaClassicBase):
    mask = None
    avgSubtomo = None

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.runPreviousProtocols()

    @classmethod
    def runPreviousProtocols(cls):
        try:
            cls.tomoImported = cls.runImportTomograms()  # Import tomograms
            cls.coordsImported = cls.runImport3dCoords(
                cls.tomoImported,
                cls.ds.getFile(DataSetEmd10439.coords39Bin4Sqlite.name))  # Import the coordinates from the binned tomogram
            # Extract subtomograms
            cls.subtomosExtracted = cls.runExtractSubtomograms(cls.coordsImported,
                                                               tomoSource=SAME_AS_PICKING,
                                                               boxSize=cls.boxSize)
            cls.avgSubtomo = super().runAverageSubtomograms()
        except Exception as e:
            raise Exception('Some of the previous protocols failed --> \n%s' % e)

    @classmethod
    def runSubtomogramRefinement(cls, inputRef, mask=None):
        print(magentaStr("\n==> Refining the subtomograms:"))
        inputDict = {'inputSetOfSubTomogram': cls.subtomosExtracted,
                     'inputRef': inputRef,
                     'pkeep': 1,
                     'niter': 2,
                     'binThreads': 10}

        objLabel = 'Subtomo refinement'
        if mask:
            inputDict['maskFile'] = mask
            objLabel += ' with mask'

        protTomoRefinement = cls.newProtocol(EmanProtTomoRefinement, **inputDict)
        protTomoRefinement.setObjLabel(objLabel)
        cls.launchProtocol(protTomoRefinement)
        return protTomoRefinement

    def test_subtomoRefinement(self):
        protSubtomoRefinement = self.runSubtomogramRefinement(self.avgSubtomo)
        refinedSubtomos = getattr(protSubtomoRefinement, EmanTomoRefinementOutputs.subtomograms.name, None)
        self._checkRefinmentResults(refinedSubtomos)

    def test_subTomoRefinementWithMask(self):
        protSubtomoRefinement = self.runSubtomogramRefinement(self.avgSubtomo, mask=self.mask)
        refinedSubtomos = getattr(protSubtomoRefinement, EmanTomoRefinementOutputs.subtomograms.name, None)
        self._checkRefinmentResults(refinedSubtomos)

    def _checkRefinmentResults(self, outSubtomos):
        self.checkRefinedSubtomograms(self.subtomosExtracted, outSubtomos,
                                      expectedSetSize=self.nParticles,
                                      expectedBoxSize=self.boxSize,
                                      expectedSRate=self.origSRate,
                                      convention=TR_EMAN,
                                      orientedParticles=True)  # The coords imported were picked with PySeg


class TestEmanTemplateMatchingStaClassic(TestEmantomoStaClassicBase):
    avgSubtomo = None
    outNoParticles = 100

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.runPreviousProtocols()

    @classmethod
    def runPreviousProtocols(cls):
        try:
            cls.tomoImported = cls.runImportTomograms()  # Import tomograms
            cls.coordsImported = cls.runImport3dCoords(
                cls.tomoImported,
                cls.ds.getFile(DataSetEmd10439.coords39Bin4Sqlite.name))
            cls.subtomosExtracted = cls.runExtractSubtomograms(cls.coordsImported,
                                                               tomoSource=SAME_AS_PICKING,
                                                               boxSize=cls.boxSize)
            cls.avgSubtomo = super().runAverageSubtomograms()
        except Exception as e:
            raise Exception('Some of the previous protocols failed --> \n%s' % e)

    @classmethod
    def runTemplateMatching(cls):
        print(magentaStr("\n==> Running the template matching:"))
        protTempMatch = cls.newProtocol(EmanProtTemplateMatching,
                                        inputTomograms=cls.tomoImported,
                                        refVol=cls.avgSubtomo,
                                        nptcl=cls.outNoParticles,
                                        delta=45,
                                        dthr=10)
        cls.launchProtocol(protTempMatch)
        return getattr(protTempMatch, protTempMatch._possibleOutputs.coordinates.name, None)

    def test_template_matching(self):
        # The imported coordinates were referred to the tomo used for the picking, which was at bin 2
        extractedCoords = self.runTemplateMatching()
        self.checkCoordinates(extractedCoords,
                              expectedSetSize=self.outNoParticles,
                              expectedSRate=self.origSRate,
                              expectedBoxSize=self.boxSize,
                              orientedParticles=False)  # The template matching generates non-oriented coords


class TestEmanAverageSteps(SyntheticInputsTest):
    """Steps of the subtomogram averaging, without EMAN."""

    def _particles(self, members):
        """EMAN particles; members are (tsId, index in its 3d stack), the index also used as x shift."""
        particles = EmanSetOfParticles(filename=self._newSetFile('particles'))
        particles.setSamplingRate(1.0)
        for tsId, index in members:
            stack = join(self.dataDir, '%s__tomobox.hdf' % tsId)
            particle = EmanParticle(stack3dHdf=stack)
            particle.setLocation(index, stack)
            particle.setTsId(tsId)
            particle.setSamplingRate(1.0)
            transform = Transform()
            transform.setMatrix(np.array([[1, 0, 0, index], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], dtype=float))
            particle.setTransform(transform, convention=TR_EMAN)
            particles.append(particle)
        particles.write()
        return particles

    def _newAverage(self, members):
        prot = self.proj.newProtocol(EmanProtSubTomoAverage)
        prot.inputSetOfSubTomogram.copy(self._publish(self._particles(members)))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        prot._initialize()
        return prot

    def testTheVirtualStackListsEachParticleInTheOrderOfItsAlignment(self):
        # A subset (ts_54 index 0 left out) whose input order is not the order of the stacks
        prot = self._newAverage([('ts_54', 1), ('ts_03', 0)])

        with mock.patch.object(prot, 'runJob'):
            prot.convertInputStep()

        with open(prot._getExtraPath(SPT_00_DIR, INPUT_PTCLS_LST)) as f:
            lines = [line.split() for line in f if not line.startswith('#')]
        with open(prot._getExtraPath(SPT_00_DIR, 'particle_parms_01.json')) as f:
            parms = json.load(f)
        shifts = [json.loads(parms[key]['xform.align3d']['matrix'])[3]
                  for key in sorted(parms, key=lambda k: int(k.rsplit(',', 1)[1].strip(' )')))]
        self.assertEqual(lines, [['1', 'subtomograms/ts_54__tomobox.hdf'], ['0', 'subtomograms/ts_03__tomobox.hdf']])
        self.assertEqual(shifts, [1, 0], "Each alignment must be numbered as the line of its particle.")

    def _averageWritten(self, prot, ext):
        for suffix in ('', '_even', '_odd'):
            fn = prot._getExtraPath(SPT_00_DIR, THREED_01 + suffix + ext)
            with open(fn, 'w') as f:
                f.write('volume')

    def testTheOutputIsCreatedAfterAContinue(self):
        prot = self._newAverage([('ts_03', 0)])
        self._averageWritten(prot, '.mrc')

        # What Continue rebuilds: the conversion step already finished, nothing kept in memory
        with mock.patch.object(AverageVolume, 'fixMRCVolume'):
            prot.createOutputStep()

        self.assertTrue(getattr(prot, OutputsAverageSubtomos.averageSubTomos.name).getFileName().endswith('.mrc'))

    def testTheConversionRunAgainDoesNotFailOnWhatItAlreadyRemoved(self):
        prot = self._newAverage([('ts_03', 0)])
        self._averageWritten(prot, '.mrc')  # Converted, and the HDF files and subtomograms already removed
        os.rmdir(prot.hdfSubtomosDir)

        with mock.patch.object(prot, 'runJob') as runJob:
            prot.converOutputStep()

        runJob.assert_not_called()



class FakeEmanWriter:
    """Stands for the e2converter.py process writing subtomograms: it records them, and adds them to their stack file
    as one line each."""

    def __init__(self):
        self.written = []
        self.stdin = self
        self.stdout = mock.Mock(readline=lambda: '')

    def write(self, text):
        if text.strip():
            objDict = json.loads(text)
            self.written.append((objDict['_itemId'], objDict['_index']))
            with open(objDict['hdfFn'], 'a') as f:
                f.write('%s\n' % objDict['_itemId'])

    def flush(self):
        pass

    def kill(self):
        pass


class TestEmanClassicRefinementSteps(SyntheticInputsTest):
    """Steps of the classic subtomogram refinement, without EMAN."""

    def _subtomos(self, members, ext='mrc'):
        """Subtomograms; members are (volName, index in a common stack); objIds follow the members order."""
        stack = join(self.dataDir, 'subtomos.' + ext)
        with mrcfile.new(join(self.dataDir, 'subtomos.mrc'), overwrite=True) as mrc:
            mrc.set_data(np.zeros((8, 8, 8), dtype=np.float32))
        if ext != 'mrc':
            open(stack, 'w').close()
        subtomos = SetOfSubTomograms(filename=self._newSetFile('subtomos'))
        subtomos.setSamplingRate(1.0)
        for volName, index in members:
            subtomo = SubTomogram(location=(index, stack))
            subtomo.setVolName(volName)
            subtomo.setSamplingRate(1.0)
            subtomo.setTransform(Transform(np.eye(4)))
            with mock.patch.object(SubTomogram, 'getDim', return_value=(8, 8, 8)):
                subtomos.append(subtomo)
        subtomos.write()
        return self._publish(subtomos)

    def _newRefinement(self, members, ext='mrc'):
        prot = self.proj.newProtocol(EmanProtTomoRefinement)
        prot.inputSetOfSubTomogram.copy(self._subtomos(members, ext))
        ref = SubTomogram(location=join(self.dataDir, 'ref.hdf'))
        prot.inputRef.copy(self._publish(ref))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        prot._initialize()
        return prot

    def _appendToWholeStack(self, program, args):
        """What e2proc3d.py --append does: add the particles of a stack file to the whole stack."""
        if '--append' in args:
            stackFn, wholeFn = args.split()[2:4]
            with open(stackFn) as f, open(wholeFn, 'a') as whole:
                whole.write(f.read())

    def _convertInput(self, prot):
        writer = FakeEmanWriter()
        with mock.patch.object(emanConvert.Plugin, 'createEmanProcess', return_value=writer), \
                mock.patch.object(prot, 'runJob', side_effect=self._appendToWholeStack):
            prot.convertInputStep()
        return writer

    def _wholeStack(self, prot):
        with open(prot.whole3dStack) as f:
            return [int(line) for line in f]

    def testTheAlignmentsGoToTheParticlesInTheOrderOfTheStack(self):
        # objId 1 is in the stack of tomo_b, which goes after the one of tomo_a in the whole stack
        prot = self._newRefinement([('tomo_b', 1), ('tomo_a', 2)])
        self._convertInput(prot)
        # EMAN numbers its results by position in the whole stack: the shift is the position here
        params = {position: {'coverage': 1.0, 'score': 1.0,
                             'alignMatrix': [1, 0, 0, position, 0, 1, 0, 0, 0, 0, 1, 0]}
                  for position in range(2)}

        with mock.patch.object(classicRefinement, 'getLastParticlesParams', return_value=params), \
                mock.patch.object(classicRefinement, 'emanFSCsToScipion'), \
                mock.patch.object(prot, 'getLastFromOutputPath'):
            prot.createOutputStep()

        positions = {objId: position for position, objId in enumerate(self._wholeStack(prot))}
        out = getattr(prot, EmanTomoRefinementOutputs.subtomograms.name)
        shifts = {subtomo.getObjId(): subtomo.getTransform(convention=TR_EMAN).getMatrix()[0, 3] for subtomo in out}
        self.assertEqual(shifts, positions)

    def testTheWholeStackIsBuiltOnceWhenTheConversionRunsAgain(self):
        prot = self._newRefinement([('tomo_a', 1), ('tomo_b', 2)])

        self._convertInput(prot)
        self._convertInput(prot)  # Run again (it was not marked as finished before a crash)

        self.assertEqual(sorted(self._wholeStack(prot)), [1, 2])

    def testOnlyTheParticlesOfTheSetAreRefined(self):
        # A subset of HDF subtomograms: their stack holds more particles than the set
        prot = self._newRefinement([('tomo_a', 1), ('tomo_a', 3)], ext='hdf')

        writer = self._convertInput(prot)

        self.assertEqual(sorted(objId for objId, _ in writer.written), [1, 2])

    def testTheRefinementRunsAfterAContinue(self):
        # What Continue rebuilds: the conversion step already finished, so it does not run in this execution
        prot = self._newRefinement([('tomo_a', 1)])

        with mock.patch.object(prot, 'runJob') as runJob:
            prot.refinementSubtomogram()

        self.assertIn('refVol.hdf', runJob.call_args[0][1])



class TestEmanTemplateMatchingSteps(SyntheticInputsTest):
    """Steps of the template matching, with EMAN simulated: e2spt_tempmatch.py writes info/<tsId>_info.json."""

    def setUp(self):
        super().setUp()
        self.failing = set()  # tsIds whose input conversion fails
        self.workDirs = []  # working directories of the template matchings run

    def _newProt(self, tsIds=('TS_01', 'TS_02')):
        prot = self.proj.newProtocol(EmanProtTemplateMatching)
        getattr(prot, IN_TOMOS).copy(self._volumeSet('tomos', SetOfTomograms, Tomogram, {t: (8, 8, 8) for t in tsIds}))
        refFn = join(self.dataDir, 'ref.mrc')
        with mrcfile.new(refFn, overwrite=True) as mrc:
            mrc.set_data(np.zeros((8, 8, 8), dtype=np.float32))
        ref = SubTomogram(location=refFn)
        ref.setSamplingRate(1.0)
        getattr(prot, REF_VOL).copy(self._publish(ref))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        prot._initialize()
        with open(prot._getExtraPath('reference.hdf'), 'w'):  # What convertRefVolStep writes
            pass
        return prot

    def _runJob(self, prot):
        def runJob(program, args, cwd=None, **kwargs):
            tsId = next((tsId for tsId in prot.inTomosDict if tsId in args), None)
            if tsId in self.failing:
                raise Exception('Conversion failed')
            if 'tempmatch' in str(program):
                # As EMAN: the tomogram, the reference and info are read and written relative to the working dir,
                # and the score map goes to a fixed tmp_ccc.hdf there
                self.assertTrue(exists(join(cwd, 'tomograms')) and exists(join(cwd, 'reference.hdf')))
                self.workDirs.append(cwd)
                with open(join(cwd, 'tmp_ccc.hdf'), 'x'):
                    pass
                with open(join(cwd, 'info', '%s_info.json' % tsId), 'w') as f:
                    json.dump({'boxes_3d': [[1, 2, 3, 'tm', 0.5], [4, 5, 6, 'tm', 0.7]]}, f)
        return runJob

    def _process(self, prot, tsId):
        with mock.patch.object(prot, 'runJob', side_effect=self._runJob(prot)):
            prot.prepareEmanPrj(tsId)
            prot.templateMatchingStep(tsId)
            prot.createOutputStep(tsId)

    @staticmethod
    def _picked(prot):
        coords = getattr(prot, OutputsTemplateMatch.coordinates.name, None)
        return sorted(coord.getTomoId() for coord in coords) if coords else []

    def testATomogramThatCannotBeConvertedFailsAlone(self):
        prot = self._newProt()
        self.failing = {'TS_01'}

        self._process(prot, 'TS_01')
        self._process(prot, 'TS_02')
        prot.closeOutputSet()

        self.assertEqual(self._picked(prot), ['TS_02', 'TS_02'])
        self.assertTrue(getattr(prot, OutputsTemplateMatch.coordinates.name).isStreamClosed())

    def testEachTomogramIsMatchedInADirectoryOfItsOwn(self):
        """EMAN's fixed tmp_ccc.hdf made the tomograms matched in parallel fail when they shared extra."""
        prot = self._newProt()

        self._process(prot, 'TS_01')
        self._process(prot, 'TS_02')
        prot.closeOutputSet()

        self.assertEqual(len(set(self.workDirs)), 2)
        self.assertEqual(self._picked(prot), ['TS_01', 'TS_01', 'TS_02', 'TS_02'])

    def testARepeatedOutputStepDoesNotDuplicateCoordinates(self):
        prot = self._newProt(tsIds=['TS_01'])
        self._process(prot, 'TS_01')

        prot.createOutputStep('TS_01')  # Run again (it was not marked as finished before a crash)

        self.assertEqual(self._picked(prot), ['TS_01', 'TS_01'])



class TestEmanClassicInitialModelSteps(SyntheticInputsTest):
    """Steps and checks of the classic initial model, without EMAN."""

    def _volume(self, name, size=8):
        fn = join(self.dataDir, name)
        with mrcfile.new(fn, overwrite=True) as mrc:
            mrc.set_data(np.zeros((size, size, size), dtype=np.float32))
        return fn

    def _newProt(self, mask=None):
        subtomos = SetOfSubTomograms(filename=self._newSetFile('subtomos'))
        subtomos.setSamplingRate(1.0)
        subtomo = SubTomogram(location=self._volume('subtomo.mrc'))
        subtomo.setSamplingRate(1.0)
        subtomos.append(subtomo)
        subtomos.write()
        prot = self.proj.newProtocol(EmanProtTomoInitialModel)
        prot.particles.copy(self._publish(subtomos))
        if mask:
            prot.mask.copy(self._publish(mask))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        return prot

    def testTheOutputIsCreatedAfterAContinue(self):
        prot = self._newProt()
        with mock.patch.object(prot, 'runJob'):
            prot.converOutputStep()
        mrcFn = prot._getVolumeFileMrc()
        with mrcfile.new(mrcFn, overwrite=True) as mrc:
            mrc.set_data(np.zeros((8, 8, 8), dtype=np.float32))

        # What Continue rebuilds: the conversion step already finished, nothing kept in memory
        prot = self.proj.getProtocol(prot.getObjId())
        prot.createOutputStep()

        self.assertEqual(getattr(prot, OutputsInitModel.average.name).getFileName(), mrcFn)

    def testTheMaskIsCheckedAlsoWithoutAReference(self):
        mask = VolumeMask(location=self._volume('mask.mrc', size=6))
        mask.setSamplingRate(1.0)
        prot = self._newProt(mask=mask)

        self.assertTrue(any('mask' in msg for msg in prot._validate()))


AverageVolume = OutputsAverageSubtomos.averageSubTomos.value
