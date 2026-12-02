# **************************************************************************
# *
# * Authors:     Scipion Team (scipion@cnb.csic.es) [1]
# *
# * [1] Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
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
from os.path import exists, basename, join
from emantomo.constants import TOMOBOX
from emantomo.protocols import EmanProtTsAlignTomoRec, EmanProtEstimateCTF, EmanProtTSExtraction, \
    EmanProtTomoInitialModelNew, EmanProtTomoRefinementNew, EmanProtMultiRefinementNew
from emantomo.utils import getPresentPrecedents
from imod.protocols import ProtImodImportTransformationMatrix
from imod.protocols.protocol_base import OUTPUT_TILTSERIES_NAME
from pwem import ALIGN_2D
from pwem.protocols import ProtImportVolumes
from pyworkflow.tests import setupTestProject, DataSet
from pyworkflow.utils import magentaStr
from reliontomo.protocols import ProtImportCoordinates3DFromStar
from tomo.constants import TR_EMAN
from tomo.objects import Coordinate3D, SetOfCoordinates3D
from tomo.protocols import ProtImportTs, ProtImportTomograms, ProtImportTsCTF
from tomo.protocols.protocol_import_ctf import ImportChoice
from tomo.protocols.protocol_import_tomograms import OUTPUT_NAME
from tomo.tests import RE4_STA_TUTO, DataSetRe4STATuto
from tomo.tests.test_base_centralized_layer import TestBaseCentralizedLayer
from tomo.tests.protocol_test_utils import SyntheticInputsTest
from emantomo.constants import MATRIX, ROT_TR_MATRIX, SCORE, PARTICLES_3D_DIR
from emantomo.convert.lstConvert import EmanLstReader
from emantomo.objects import EmanParticle, EmanSetOfParticles
from emantomo.protocols.protocol_base import IN_SUBTOMOS
from emantomo.protocols.protocol_refine_multi_new import EmanMultiRefineNewOutputs
from emantomo.protocols import protocol_ts_align_and_tomo_rec as tsAlignModule
from emantomo.protocols.protocol_ts_align_and_tomo_rec import outputObjects as tsAlignOutputs
from emantomo.constants import ALI_LOSS, TLT_PARAMS, TOMOGRAMS_DIR
from unittest import mock
import json as jsonModule
import mrcfile
import numpy as np
from pyworkflow.protocol.protocol import FunctionStep
from emantomo.protocols import protocol_extraction_from_ts as tsExtractionModule
from emantomo.protocols.protocol_extraction_from_ts import outputObjects as tsExtractionOutputs
from emantomo.objects import EmanMetaData
from emantomo.constants import PARTICLES_3D_DIR as P3D_DIR, PARTICLES_DIR as P2D_DIR
from tomo.objects import SetOfTomograms, Tomogram, SetOfCTFTomoSeries
from tomo.constants import SCIPION
from emantomo.protocols import protocol_estimate_ctf as estimateCtfModule
from emantomo.protocols.protocol_base import REF_VOL
from pwem.objects import Volume, Transform
from tomo.objects import AverageSubTomogram

TS_ALIGN_FAILED = getattr(tsAlignModule, 'OUTPUT_TS_FAILED_NAME', 'FailedTiltSeries')

TS_54 = 'TS_54'
TS_03 = 'TS_03'


class TestEmanBasePPPT(TestBaseCentralizedLayer):
    ds = None
    importedTs = None
    particlesExtractedBoxSize = 64
    unbinnedSRate = DataSetRe4STATuto.unbinnedPixSize.value

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.ds = DataSet.getDataSet(RE4_STA_TUTO)

    @classmethod
    def _runImportTs(cls):
        print(magentaStr("\n==> Importing the tilt series:"))
        protTsImport = cls.newProtocol(ProtImportTs,
                                       filesPath=cls.ds.getFile(DataSetRe4STATuto.tsPath.value),
                                       filesPattern=DataSetRe4STATuto.tsPattern.value,
                                       exclusionWords=DataSetRe4STATuto.exclusionWordsTs03ts54.value,
                                       anglesFrom=2,  # From tlt file
                                       voltage=DataSetRe4STATuto.voltage.value,
                                       magnification=DataSetRe4STATuto.magnification.value,
                                       sphericalAberration=DataSetRe4STATuto.sphericalAb.value,
                                       amplitudeContrast=DataSetRe4STATuto.amplitudeContrast.value,
                                       samplingRate=DataSetRe4STATuto.unbinnedPixSize.value,
                                       doseInitial=DataSetRe4STATuto.initialDose.value,
                                       dosePerFrame=DataSetRe4STATuto.dosePerTiltImgWithTltFile.value,
                                       tiltAxisAngle=DataSetRe4STATuto.tiltAxisAngle.value)

        cls.launchProtocol(protTsImport)
        tsImported = getattr(protTsImport, protTsImport.OUTPUT_NAME, None)
        return tsImported


class TestEmanTsAlignAndTomoRec(TestEmanBasePPPT):
    nAnglesDict = DataSetRe4STATuto.nAnglesDict.value
    nTiltSeries = len(nAnglesDict)
    expectedDimsTs = DataSetRe4STATuto.dimsTsBin1Dict.value
    tsAcqDict = DataSetRe4STATuto.tsAcqDict.value
    expectedTomoThk = 250
    expectedTomoDimsDict = {TS_54: [1080, 1050, expectedTomoThk]}

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.importedTs = cls._runImportTs()

    def test_ts_align_tomo_rec_01(self):
        print(magentaStr("\n==> Testing Emantomo Tilt-Series Alignment and Tomogram Reconstruction:"
                         "\n\t- Align the TS"
                         "\n\t- Reconstruct the tomograms"))
        protTsAlignTomoRec = self.newProtocol(EmanProtTsAlignTomoRec,
                                              inputTS=self.importedTs,
                                              boxSizeTrk=32,
                                              clipz=self.expectedTomoThk,
                                              correctrot=True,
                                              extrapad=True,
                                              numberOfThreads=8)
        protTsAlignTomoRec.setObjLabel('Align & Rec')
        self.launchProtocol(protTsAlignTomoRec)

        # CHECK THE OUTPUTS
        self.expectedTomoDimsDict[TS_03] = [1024, 1000, self.expectedTomoThk]
        tsAligned = getattr(protTsAlignTomoRec, tsAlignOutputs.tiltSeries.name, None)
        tomosRec = getattr(protTsAlignTomoRec, tsAlignOutputs.tomograms.name, None)
        self.assertIsNotNone(tsAligned, msg="There was a problem aligning the tilt-series")
        self.assertIsNotNone(tomosRec, msg="There was a problem reconstructing the tomograms")
        # Check the tilt series
        self.checkTiltSeries(tsAligned,
                             expectedSetSize=self.nTiltSeries,
                             expectedSRate=self.unbinnedSRate,
                             expectedDimensions=self.expectedDimsTs,
                             testAcqObj=self.tsAcqDict,
                             hasAlignment=True,
                             alignment=ALIGN_2D,
                             anglesCount=self.nAnglesDict)
        # Check the tomograms
        self.checkTomograms(tomosRec,
                            expectedSetSize=self.nTiltSeries,
                            expectedSRate=DataSetRe4STATuto.unbinnedPixSize.value * 4,  # Bin 4
                            expectedDimensions=self.expectedTomoDimsDict)

    def test_ts_align_tomo_rec_02(self):
        print(magentaStr("\n==> Testing Emantomo Tilt-Series Alignment and Tomogram Reconstruction:"
                         "\n\t- Only reconstruct the tomogram"))
        # Import the transformation matrix
        protImportTrMatrix = self.newProtocol(ProtImodImportTransformationMatrix,
                                              filesPath=self.ds.getFile(DataSetRe4STATuto.tsPath.value),
                                              filesPattern=DataSetRe4STATuto.transformPattern.value,
                                              inputSetOfTiltSeries=self.importedTs)
        self.launchProtocol(protImportTrMatrix)
        outTsSet = getattr(protImportTrMatrix, OUTPUT_TILTSERIES_NAME, None)
        # Reconstruct the tomograms
        protTsAlignTomoRec = self.newProtocol(EmanProtTsAlignTomoRec,
                                              inputTS=outTsSet,
                                              doAlignment=False,
                                              clipz=self.expectedTomoThk,
                                              correctrot=True,
                                              extrapad=True,
                                              numberOfThreads=8)
        protTsAlignTomoRec.setObjLabel('Tomo rec')
        self.launchProtocol(protTsAlignTomoRec)

        # Check the results
        self.expectedTomoDimsDict[TS_03] = [1050, 1000, self.expectedTomoThk]
        tomosRec = getattr(protTsAlignTomoRec, tsAlignOutputs.tomograms.name, None)
        tsAligned = getattr(protTsAlignTomoRec, tsAlignOutputs.tiltSeries.name, None)
        self.assertIsNone(tsAligned, msg="There was a problem aligning the tilt-series")
        self.assertIsNotNone(tomosRec, msg="There was a problem reconstructing the tomograms")
        # Check the tomograms
        self.checkTomograms(tomosRec,
                            expectedSetSize=self.nTiltSeries,
                            expectedSRate=DataSetRe4STATuto.unbinnedPixSize.value * 4,  # Bin 4
                            expectedDimensions=self.expectedTomoDimsDict)


class TestEmanEstimateCtf(TestEmanBasePPPT):

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.importedTs = cls._runImportTs()

    def test_estimate_ctf(self):
        print(magentaStr("\n==> Estimating the CTF:"))
        protEstimateCtf = self.newProtocol(EmanProtEstimateCTF,
                                           inputTS=self.importedTs,
                                           minDefocus=2,
                                           maxDefocus=4,
                                           stepDefocus=0.02,
                                           tilesize=512,
                                           numberOfThreads=8)
        self.launchProtocol(protEstimateCtf)
        outCtfs = getattr(protEstimateCtf, protEstimateCtf._possibleOutputs.CTFs.name, None)
        self.assertIsNotNone(outCtfs, "There was a problem estimating the CTFs")
        # Check the CTFs
        self.checkCTFs(outCtfs, expectedSetSize=len(self.importedTs))


class TestBaseRefineCyclePPPT(TestEmanBasePPPT):
    expectedSetSize = DataSetRe4STATuto.nCoordsFromTs03.value + DataSetRe4STATuto.nCoordsFromTs54.value
    tsWithAlignment = None
    importedCtfs = None
    importedTomos = None
    importedCoords = None
    extractedParticles = None
    particlesUnbinnedBoxSize = 256

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls._runPreviousProtocols()

    @classmethod
    def _runPreviousProtocols(cls):
        cls.importedTs = cls._runImportTs()
        cls.tsWithAlignment = cls._runImportTrMatrix()
        cls.importedCtfs = cls._runImportCtfs()
        cls.importedTomos = cls._runImportTomograms()
        cls.importedCoords = cls._runImportCoordinatesFromStar()

    @classmethod
    def _runImportTrMatrix(cls):
        print(magentaStr("\n==> Importing the TS' transformation matrices with IMOD:"))
        protImportTrMatrix = cls.newProtocol(ProtImodImportTransformationMatrix,
                                             filesPath=cls.ds.getFile(DataSetRe4STATuto.tsPath.value),
                                             filesPattern=DataSetRe4STATuto.transformPattern.value,
                                             inputSetOfTiltSeries=cls.importedTs)
        cls.launchProtocol(protImportTrMatrix)
        outTsSet = getattr(protImportTrMatrix, OUTPUT_TILTSERIES_NAME, None)
        return outTsSet

    @classmethod
    def _runImportCtfs(cls):
        print(magentaStr("\n==> Importing the TS' CTFs with Cistem:"))
        protImportCtfs = cls.newProtocol(ProtImportTsCTF,
                                         importFrom=ImportChoice.CTFFIND.value,
                                         filesPath=cls.ds.getFile(DataSetRe4STATuto.cistemFilesPath.value),
                                         filesPattern='*.txt',
                                         inputSetOfTiltSeries=cls.importedTs)
        cls.launchProtocol(protImportCtfs)
        outCtfSet = getattr(protImportCtfs, protImportCtfs._possibleOutputs.CTFs.name, None)
        return outCtfSet

    @classmethod
    def _runImportTomograms(cls):
        print(magentaStr("\n==> Importing the tomograms:"))
        protImportTomos = cls.newProtocol(ProtImportTomograms,
                                          filesPath=cls.ds.getFile(DataSetRe4STATuto.tsPath.value),
                                          filesPattern=DataSetRe4STATuto.tomosPattern.value,
                                          samplingRate=DataSetRe4STATuto.sRateBin4.value)  # Bin 4
        cls.launchProtocol(protImportTomos)
        outTomos = getattr(protImportTomos, OUTPUT_NAME, None)
        return outTomos

    @classmethod
    def _runImportCoordinatesFromStar(cls):
        print(magentaStr("\n==> Importing the coordinates with Relion:"))
        protImportCoords = cls.newProtocol(ProtImportCoordinates3DFromStar,
                                           starFile=cls.ds.getFile(DataSetRe4STATuto.coordsStarSubset.value),
                                           inTomos=cls.importedTomos,
                                           samplingRate=DataSetRe4STATuto.unbinnedPixSize.value)
        cls.launchProtocol(protImportCoords)
        outCoords = getattr(protImportCoords, ProtImportCoordinates3DFromStar._possibleOutputs.coordinates.name, None)
        return outCoords

    @classmethod
    def _runExtractParticlesFromTs(cls):
        print(magentaStr("\n==> Extracting the particles from the TS:"))
        protExtractFromTs = cls.newProtocol(EmanProtTSExtraction,
                                            inputSubtomos=cls.importedCoords,
                                            inputCTF=cls.importedCtfs,
                                            inputTS=cls.tsWithAlignment,
                                            boxSize=cls.particlesUnbinnedBoxSize,
                                            shrink=4,
                                            numberOfThreads=8)
        cls.launchProtocol(protExtractFromTs)
        outParticles = getattr(protExtractFromTs, protExtractFromTs._possibleOutputs.subtomograms.name, None)
        return outParticles

    def checkEmanParticles(self, inSet, outParticles, hasEman2dAliFile=False, hasEman3dAliFile=False):
        """Check the specific attributes of EmanSetOfParticles and EmanParticle objects.

        :param inSet: SetOf3DCoordinates or SetOfSubTomograms introduced.
        :param outParticles: the resulting SetOfSubTomograms.
        :param hasEman2dAliFile: used to indicate if the 2d particles have been aligned by EMAN or not.
        :param hasEman3dAliFile: the same as hasEmanAli2dFile, but for 3d particles.
        """

        def _checkEmanFile(inFile, expectedBaseName):
            self.assertTrue(exists(inFile), msg=f'{inFile} does not exist')
            self.assertEqual(basename(inFile), expectedBaseName)

        inCoords = inSet if type(inSet) is SetOfCoordinates3D else inSet.getCoordinates3D()
        ali2dFile = outParticles.getAli2dLstFile()
        if hasEman2dAliFile:
            self.assertTrue(exists(ali2dFile), msg=f'{ali2dFile} does not exist')
        else:
            self.assertIsNone(ali2dFile)
        ali3dFile = outParticles.getAli3dLstFile()
        if hasEman3dAliFile:
            self.assertTrue(exists(ali3dFile), msg=f'{ali3dFile} does not exist')
        else:
            self.assertIsNone(ali3dFile)
        presentTsIds = inCoords.getUniqueValues(Coordinate3D.TOMO_ID_ATTR)
        for tomo in getPresentPrecedents(inCoords, presentTsIds):
            tomoId = tomo.getTsId()
            expectedInfoJson = f'{tomoId}_info.json'
            expectedTsBaseName = f'{tomoId}.hdf'  # Converted into HDF
            expectedHdfStacksBaseName = f'{tomoId}__{TOMOBOX}_bin4.hdf'
            for particle in outParticles.iterSubtomos(volume=tomo):
                infoJson = particle.getInfoJson()
                _checkEmanFile(infoJson, expectedInfoJson)
                tsHdfFile = particle.getTsHdf()
                _checkEmanFile(tsHdfFile, expectedTsBaseName)
                stack2dFile = particle.getStack2dHdf()
                _checkEmanFile(stack2dFile, expectedHdfStacksBaseName)
                stack3dFile = particle.getStack3dHdf()
                _checkEmanFile(stack3dFile, expectedHdfStacksBaseName)


class TestEmanExtractParticlesFromTS(TestBaseRefineCyclePPPT):

    def test_extract_particle_from_ts(self):
        extractedParticles = self._runExtractParticlesFromTs()
        # Check the results
        expectedSetSize = DataSetRe4STATuto.nCoordsFromTs03.value + DataSetRe4STATuto.nCoordsFromTs54.value
        expectedSRate = DataSetRe4STATuto.sRateBin4.value
        expectedBozxSize = self.particlesExtractedBoxSize
        # Check the subtomograms attributes as EmanSetOfParticles inherits from SetOfSubTomograms
        self.checkExtractedSubtomos(self.importedCoords, extractedParticles,
                                    expectedSetSize=expectedSetSize,
                                    expectedSRate=expectedSRate,
                                    expectedBoxSize=expectedBozxSize,
                                    convention=TR_EMAN,
                                    orientedParticles=True)  # The tutorial dataset provides them oriented
        self.checkEmanParticles(self.importedCoords, extractedParticles,
                                hasEman2dAliFile=False,
                                hasEman3dAliFile=False,  # False as EMAN has not aligned them. The orientations
                                # provided will be used as initial condition for the refinement
                                )


class TestEmanInitialVolumeNew(TestBaseRefineCyclePPPT):

    @classmethod
    def _runPreviousProtocols(cls):
        super()._runPreviousProtocols()
        cls.extractedParticles = cls._runExtractParticlesFromTs()

    @classmethod
    def _runNewInitialModel(cls, inEmanParticles):
        print(magentaStr("\n==> Generating the initial model:"))
        protNewInitModel = cls.newProtocol(EmanProtTomoInitialModelNew,
                                           inputSubtomos=inEmanParticles,
                                           nIters=10,
                                           nClasses=1,
                                           symmetry='c6',
                                           numberOfThreads=8)
        cls.launchProtocol(protNewInitModel)
        outAvgs = getattr(protNewInitModel, EmanProtTomoInitialModelNew._possibleOutputs.average.name, None)
        return outAvgs

    def test_new_initial_volume(self):
        initModel = self._runNewInitialModel(self.extractedParticles)
        # Check the results
        expectedSRate = DataSetRe4STATuto.sRateBin4.value
        expectedBozxSize = self.particlesExtractedBoxSize
        self.checkAverage(initModel,
                          expectedSRate=expectedSRate,
                          expectedBoxSize=expectedBozxSize,
                          hasHalves=False)  # EMAN's e2spt_sgd_new.py does not generate the halves


class TestEmanRefinementAndClassif(TestBaseRefineCyclePPPT):
    importedRef = None

    @classmethod
    def _runPreviousProtocols(cls):
        super()._runPreviousProtocols()
        cls.extractedParticles = cls._runExtractParticlesFromTs()
        cls.importedRef = cls._runImportReference()

    @classmethod
    def _runImportReference(cls):
        print(magentaStr("\n==> Importing the reference volume:"))
        protImportRef = cls.newProtocol(ProtImportVolumes,
                                        filesPath=cls.ds.getFile(DataSetRe4STATuto.initVolByEman.name),
                                        samplingRate=DataSetRe4STATuto.sRateBin4.value)
        cls.launchProtocol(protImportRef)
        return getattr(protImportRef, ProtImportVolumes._possibleOutputs.outputVolume.name, None)

    @classmethod
    def _runSubtomoRefineNew(cls, inEmanParticles, refVol):
        print(magentaStr("\n==> Refining the particles:"))
        protNewRefine = cls.newProtocol(EmanProtTomoRefinementNew,
                                        inputSubtomos=inEmanParticles,
                                        refVol=refVol,
                                        iters='p2,t',  # Only 3 to avoid the test taking too long
                                        symmetry='c6',
                                        numberOfThreads=8)
        cls.launchProtocol(protNewRefine)
        outAvg = getattr(protNewRefine, EmanProtTomoRefinementNew._possibleOutputs.average.name, None)
        outParticles = getattr(protNewRefine, EmanProtTomoRefinementNew._possibleOutputs.subtomograms.name, None)
        outFscs = getattr(protNewRefine, EmanProtTomoRefinementNew._possibleOutputs.FSCs.name, None)
        return outAvg, outParticles, outFscs

    @classmethod
    def _runMultiRefClassif(cls, inEmanParticles, doAlignment=None, labelMsg='', nClasses=-1, ref=None):
        print(magentaStr(f"\n==> Running the multi ref classification {labelMsg}:"))
        inputDict = {
            'inputSubtomos': inEmanParticles,
            'maxRes': 30,
            'symmetry': 'c6',
            'numberOfThreads': 8
        }
        if nClasses > 0:
            inputDict['nClasses'] = nClasses
        if ref:
            inputDict['refVol'] = ref
        if doAlignment:
            inputDict['doAlignment'] = True
        protMultiCl = cls.newProtocol(EmanProtMultiRefinementNew, **inputDict)
        cls.launchProtocol(protMultiCl)
        protMultiCl.setObjLabel(f'MultiRefCl {labelMsg}')
        outParticles = getattr(protMultiCl, EmanProtMultiRefinementNew._possibleOutputs.subtomograms.name, None)
        outClasses = getattr(protMultiCl, EmanProtMultiRefinementNew._possibleOutputs.classes.name, None)
        return outParticles, outClasses

    def checkAliEmanParticles(self, inParticles, outParticles):
        expectedSRate = DataSetRe4STATuto.sRateBin4.value
        expectedBozxSize = self.particlesExtractedBoxSize
        self.checkRefinedSubtomograms(inParticles, outParticles,
                                      expectedSetSize=self.expectedSetSize,
                                      expectedBoxSize=expectedBozxSize,
                                      expectedSRate=expectedSRate,
                                      convention=TR_EMAN,
                                      orientedParticles=True
                                      )
        self.checkEmanParticles(inParticles, outParticles,
                                hasEman2dAliFile=True,
                                hasEman3dAliFile=True)

    def test_refine_and_classify(self):
        expectedSRate = DataSetRe4STATuto.sRateBin4.value
        expectedBozxSize = self.particlesExtractedBoxSize
        # [1] REFINEMENT ###############################################################################################
        refinedAvg, refinedParticles, outFscs = self._runSubtomoRefineNew(self.extractedParticles, self.importedRef)
        # Check the average
        self.checkAverage(refinedAvg,
                          expectedSRate=expectedSRate,
                          expectedBoxSize=expectedBozxSize,
                          hasHalves=True)
        # Check the particles
        self.checkAliEmanParticles(self.extractedParticles, refinedParticles)
        # Check the FSCs
        self.assertSetSize(outFscs, size=3)

        # [2A] CLASSIFY WITHOUT ALIGNMENT, N CLASSES 1, NO REF #########################################################
        nClasses = 1
        outParticles, outClasses = self._runMultiRefClassif(refinedParticles,
                                                            doAlignment=False,
                                                            nClasses=nClasses,
                                                            labelMsg='no ali, 1 cl, no ref')
        # Check the particles
        self.checkAliEmanParticles(refinedParticles, outParticles)
        # Check the classes
        self.checkClasses(outClasses, expectedSetSize=nClasses, expectedSRate=expectedSRate)

        # [2B] CLASSIFY WITHOUT ALIGNMENT, N CLASSES 3, NO REF #########################################################
        nClasses = 3
        outParticles, outClasses = self._runMultiRefClassif(refinedParticles,
                                                            doAlignment=False,
                                                            nClasses=nClasses,
                                                            labelMsg='no ali, 3 cl, no ref')
        # Check the particles
        self.checkAliEmanParticles(refinedParticles, outParticles)
        # Check the classes
        self.checkClasses(outClasses, expectedSetSize=nClasses, expectedSRate=expectedSRate)

        # [2C] CLASSIFY WITHOUT ALIGNMENT WITH 1 REF ###################################################################
        nClasses = 1
        outParticles, outClasses = self._runMultiRefClassif(refinedParticles,
                                                            doAlignment=False,
                                                            ref=refinedAvg,
                                                            labelMsg='no ali, with 1 ref')
        # Check the particles
        self.checkAliEmanParticles(refinedParticles, outParticles)
        # Check the classes
        self.checkClasses(outClasses, expectedSetSize=nClasses, expectedSRate=expectedSRate)

        # [2D] CLASSIFY WITH ALIGNMENT AND REF #########################################################################
        nClasses = 1
        outParticles, outClasses = self._runMultiRefClassif(refinedParticles,
                                                            doAlignment=True,
                                                            ref=refinedAvg,
                                                            labelMsg='Ali with ref')
        # Check the particles
        self.checkAliEmanParticles(refinedParticles, outParticles)
        # Check the classes
        self.checkClasses(outClasses, expectedSetSize=nClasses, expectedSRate=expectedSRate)

        # [2E] CLASSIFY WITH ALIGNMENT, N CLASSES 1 ####################################################################
        nClasses = 1
        outParticles, outClasses = self._runMultiRefClassif(refinedParticles,
                                                            doAlignment=True,
                                                            nClasses=nClasses,
                                                            labelMsg='Ali, 1 cl, no ref')
        # Check the particles
        self.checkAliEmanParticles(refinedParticles, outParticles)
        # Check the classes
        self.checkClasses(outClasses, expectedSetSize=nClasses, expectedSRate=expectedSRate)


class TestEmanResultsArePairedByParticle(SyntheticInputsTest):
    """EMAN lists its results by stack and index within the stack: each result must go to that particle, whatever
    the order of the input set (e.g. ts_54 extracted before ts_03 when the extraction runs in parallel)."""
    INPUT = [('ts_54', 0), ('ts_54', 1), ('ts_03', 0)]  # Input order, by objId

    def _particles(self, name='particles'):
        particles = EmanSetOfParticles(filename=self._newSetFile(name))
        particles.setSamplingRate(1.0)
        for tsId, index in self.INPUT:
            stack = join(self.dataDir, '%s__tomobox.hdf' % tsId)
            particle = EmanParticle(stack3dHdf=stack)
            particle.setLocation(index, stack)
            particle.setTsId(tsId)
            particle.setSamplingRate(1.0)
            particles.append(particle)
        particles.write()
        return particles

    @staticmethod
    def _writeLst(fileName, rows):
        """An EMAN 3d alignment LST file; rows are (tsId, index, score), the score also used as the x shift."""
        os.makedirs(os.path.dirname(fileName), exist_ok=True)
        with open(fileName, 'w') as f:
            f.write('#LSX\n# fast LST format\n# 200\n')
            for tsId, index, score in rows:
                data = {SCORE: score, ROT_TR_MATRIX: {'__class__': 'Transform',
                                                      MATRIX: str([1, 0, 0, score, 0, 1, 0, 0, 0, 0, 1, 0])}}
                f.write('%i\t%s\t%s\n' % (index, join(PARTICLES_3D_DIR, '%s__tomobox.hdf' % tsId), json.dumps(data)))

    @staticmethod
    def _results(particles):
        """{(tsId, index): (score, x shift)} of a set of particles."""
        return {(p.getTsId(), p.getIndex()): (round(p.getEmanScore(), 3),
                                              round(p.getTransform(convention=TR_EMAN).getMatrix()[0, 3], 3))
                for p in particles}

    def testARefinementGivesEachParticleItsOwnAlignment(self):
        lstFn = join(self.dataDir, 'aliptcls3d_01_00.lst')
        # EMAN writes them sorted by stack, not in the order of the input set
        self._writeLst(lstFn, [('ts_03', 0, 3.0), ('ts_54', 0, 5.0), ('ts_54', 1, 6.0)])
        outParticles = EmanSetOfParticles(filename=self._newSetFile('out'))

        EmanLstReader.align3dLst2Scipion(lstFn, self._particles(), outParticles)

        self.assertEqual(self._results(outParticles), {('ts_03', 0): (3.0, 3.0), ('ts_54', 0): (5.0, 5.0),
                                                       ('ts_54', 1): (6.0, 6.0)})

    def _multiRefinement(self, classRows):
        prot = self.proj.newProtocol(EmanProtMultiRefinementNew, nIter=2)
        particles = self._particles()
        getattr(prot, IN_SUBTOMOS).copy(self._publish(particles))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        prot.inParticles = getattr(prot, IN_SUBTOMOS).get()
        prot.numClasses = len(classRows)
        for classId, rows in enumerate(classRows):
            self._writeLst(prot.getAlign3dFile(classId), rows)
        prot.createOutputStep()
        return prot

    def testAMultiRefinementPutsEachParticleInItsClassWithItsAlignment(self):
        # EMAN classes are numbered from 0, one LST file per class
        prot = self._multiRefinement([[('ts_03', 0, 3.0), ('ts_54', 1, 6.0)], [('ts_54', 0, 5.0)]])

        classes = getattr(prot, EmanMultiRefineNewOutputs.classes.name)
        members = {cls.getObjId(): self._results(cls) for cls in classes.iterItems()}
        self.assertEqual(members, {1: {('ts_03', 0): (3.0, 3.0), ('ts_54', 1): (6.0, 6.0)},
                                   2: {('ts_54', 0): (5.0, 5.0)}})

    def testAMultiRefinementWithASingleClassKeepsEveryParticle(self):
        prot = self._multiRefinement([[('ts_03', 0, 3.0), ('ts_54', 0, 5.0), ('ts_54', 1, 6.0)]])

        classes = getattr(prot, EmanMultiRefineNewOutputs.classes.name)
        self.assertEqual([cls.getSize() for cls in classes.iterItems()], [3])


class TestEmanTsAlignAndTomoRecSteps(SyntheticInputsTest):
    """Steps of the TS alignment and tomogram reconstruction, with EMAN simulated: e2tomogram.py writes the
    alignment json and tomograms/<tsId>__bin2.hdf, whose header sampling rate is 2."""

    def setUp(self):
        super().setUp()
        self.emanFails = set()

    def _newProt(self, tsIds=('TS_01', 'TS_02'), **kwargs):
        params = dict(doAlignment=True, doRec=True)
        params.update(kwargs)
        prot = self.proj.newProtocol(EmanProtTsAlignTomoRec, **params)
        prot.inputTS.copy(self._tsSet('input', {tsId: 3 for tsId in tsIds}, aligned=True))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        prot._insertAllSteps = mock.Mock()  # Only to keep the step list out of these tests
        return prot

    def _runJob(self, prot):
        def runJob(program, args, cwd=None, **kwargs):
            if 'e2tomogram' in program:
                tsFile = args.split()[0]
                tsId = basename(tsFile)[:-4]
                if tsId in self.emanFails:
                    raise Exception('e2tomogram failed')
                with open(join(prot.getInfoDir(), '%s_info.json' % tsId), 'w') as f:
                    jsonModule.dump({ALI_LOSS: [0.1] * 3, TLT_PARAMS: [[1, 2, 0, a, 0] for a in (-3, 0, 3)]}, f)
                with mrcfile.new(prot._getExtraPath(TOMOGRAMS_DIR, '%s__bin2.hdf' % tsId), overwrite=True) as mrc:
                    mrc.set_data(np.zeros((4, 8, 8), dtype=np.float32))
            else:  # A conversion: write the output file
                inFn, outFn = args.split()[:2]
                outFn = outFn if os.path.isabs(outFn) or cwd is None else join(cwd, outFn)
                with mrcfile.new(outFn, overwrite=True) as mrc:
                    mrc.set_data(np.zeros((4, 8, 8), dtype=np.float32))
        return runJob

    def _steps(self, prot):
        steps = []

        def insert(func, *args, **kwargs):
            steps.append((func, args))
            return len(steps)

        with mock.patch.object(prot, '_insertFunctionStep', side_effect=insert):
            type(prot)._insertAllSteps(prot)
        return steps

    def _run(self, prot, tsId=None, skip=()):
        """Run the steps (of tsId only, when given), as scheduled."""
        with mock.patch.object(prot, 'runJob', side_effect=self._runJob(prot)), \
                mock.patch.object(tsAlignModule, 'EmanHdf5Handler', return_value=mock.Mock(getSamplingRate=lambda: 2.0)):
            for func, args in self._steps(prot):
                if func.__name__ == 'closeOutputSetsStep' and tsId is not None:
                    continue
                if tsId is not None and (args[0] if isinstance(args[0], str) else args[0].tsId) != tsId:
                    continue
                if func.__name__ not in skip:
                    func(*args)

    @staticmethod
    def _published(prot, name):
        output = getattr(prot, name, None)
        return sorted(item.getTsId() for item in output) if output else []

    def testATiltSeriesWithoutResultsFailsAlone(self):
        prot = self._newProt()
        self.emanFails = {'TS_01'}

        self._run(prot)

        self.assertEqual(self._published(prot, tsAlignOutputs.tiltSeries.name), ['TS_02'])
        self.assertEqual(self._published(prot, tsAlignOutputs.tomograms.name), ['TS_02'])
        self.assertEqual(self._published(prot, TS_ALIGN_FAILED), ['TS_01'])

    def testARepeatedOutputStepPublishesOnce(self):
        prot = self._newProt(tsIds=['TS_01'])
        self._run(prot, 'TS_01')

        self._run(prot, 'TS_01', skip=('convertTsStep', 'emanStep', 'convertOutputStep'))  # Output step run again

        self.assertEqual(self._published(prot, tsAlignOutputs.tiltSeries.name), ['TS_01'])
        self.assertEqual(self._published(prot, tsAlignOutputs.tomograms.name), ['TS_01'])

    def testWhatWasPublishedSurvivesAContinue(self):
        prot = self._newProt()
        self._run(prot, 'TS_01')

        # Continue loads the run as it was stored
        stored = self.proj.getProtocol(prot.getObjId())

        self.assertEqual(self._published(stored, tsAlignOutputs.tiltSeries.name), ['TS_01'])
        self.assertEqual(self._published(stored, tsAlignOutputs.tomograms.name), ['TS_01'])

    def testTheStepsRunFromTheirPersistedArguments(self):
        prot = self._newProt(tsIds=['TS_01'])

        firstArgs = {func.__name__: jsonModule.loads(FunctionStep(func, func.__name__, *args).argsStr.get())[0]
                     for func, args in self._steps(prot) if args}

        self.assertEqual(set(firstArgs.values()), {'TS_01'}, "Some steps store objects instead of the tsId: %s" % firstArgs)

    def testTheTiltAxisFromTheFormIsSetAfterAContinue(self):
        prot = self._newProt(tsIds=['TS_01'], doAlignment=False, tiltAxisAngle=42.0)
        self._run(prot, 'TS_01', skip=('createOutputStep',))

        # Continue: a new execution where only the output step is left
        prot = self.proj.getProtocol(prot.getObjId())
        self._run(prot, 'TS_01', skip=('convertTsStep', 'writeData2JsonFileStep', 'emanStep', 'convertOutputStep'))

        tomo = getattr(prot, tsAlignOutputs.tomograms.name).getFirstItem()
        self.assertEqual(tomo.getAcquisition().getTiltAxisAngle(), 42.0)

    def testATsIdThatStartsAnotherDoesNotTakeItsTomogram(self):
        prot = self._newProt(tsIds=['TS_1', 'TS_10'])
        self.emanFails = {'TS_1'}

        self._run(prot)

        self.assertEqual(self._published(prot, tsAlignOutputs.tomograms.name), ['TS_10'])
        self.assertEqual(self._published(prot, TS_ALIGN_FAILED), ['TS_1'])


class TestEmanExtractionFromTsSteps(SyntheticInputsTest):
    """Steps of the extraction from tilt series, with EMAN simulated: e2spt_extract.py appends one particle per
    coordinate to the stacks particles[3d]/<tsId>__tomobox.hdf (here, one line "x y z" each), e2proc3d.py unstacks
    them into numbered files, and the 3d stack header keeps where each particle comes from."""
    POSITIONS = [(-10, -10, -10), (10, 10, 10)]

    def setUp(self):
        super().setUp()
        self.failing = set()

    def _newProt(self, tsIds=('TS_01', 'TS_02')):
        prot = self.proj.newProtocol(EmanProtTSExtraction, boxSize=8)
        tsPointer = self._tsSet('ts', {tsId: 3 for tsId in tsIds}, aligned=True)
        prot.inputTS.copy(tsPointer)
        tomos = self._volumeSet('tomos', SetOfTomograms, Tomogram, {tsId: (64, 64, 64) for tsId in tsIds})
        coords = SetOfCoordinates3D(filename=self._newSetFile('coords'))
        coords.setSamplingRate(1.0)
        coords.setBoxSize(8)
        coords.setPrecedents(tomos)
        mdDict, procInd = {}, 0
        for tomo in [tomo.clone() for tomo in tomos.get()]:
            tsCoords = []
            for x, y, z in self.POSITIONS:
                coord = Coordinate3D()
                coord.setVolume(tomo)
                coord.setPosition(x, y, z, SCIPION)
                coord.setMatrix(np.eye(4))
                coord.setGroupId(1)
                coords.append(coord)
                tsCoords.append(coord.clone())
            tsId = tomo.getTsId()
            mdDict[tsId] = EmanMetaData(tsId=tsId, inTomo=tomo, ts=tsPointer.get().getTiltSeriesFromTsId(tsId).clone(),
                                        tsHdfName=join('tiltseries', tsId + '.hdf'), coords=tsCoords,
                                        jsonFile=join(self.dataDir, tsId + '_info.json'), processingInd=procInd)
            procInd += len(tsCoords)
        coords.write()
        prot.inputSubtomos.copy(self._publish(coords))
        ctfs = SetOfCTFTomoSeries(filename=self._newSetFile('ctfs'))
        ctfs.write()
        prot.inputCTF.copy(self._publish(ctfs))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        prot.createInitEmanPrjDirs()
        prot.mdDict = mdDict
        prot.currentSRate, prot.currentBoxSize, prot.scaleFactor, prot.fiducialSize = 1.0, 8, 1.0, 1.0
        return prot

    def _eman(self, prot):
        def runJob(program, args, cwd=None, **kwargs):
            if 'e2spt_extract' in str(program):
                tsId = next(tsId for tsId, md in prot.mdDict.items()
                            if '/%s ' % basename(md.inTomo.getFileName()) in args + ' ')
                if tsId in self.failing:
                    raise Exception('e2spt_extract.py failed')
                for stackDir in (P3D_DIR, P2D_DIR):
                    os.makedirs(prot._getExtraPath(stackDir), exist_ok=True)
                    with open(prot._getExtraPath(stackDir, prot._getEmanFName(tsId)), 'a') as f:  # --append
                        for coord in prot.mdDict[tsId].coords:
                            f.write('%s %s %s\n' % coord.getPosition(SCIPION))
            elif '--unstacking' in args:
                stackFn, outFn = args.split()[1:3]
                with open(join(cwd, stackFn)) as f:
                    n = len(f.readlines())
                for i in range(n):
                    with mrcfile.new(join(cwd, '%s-%s.mrc' % (outFn[:-4], str(i + 1).zfill(len(str(n))))),
                                     overwrite=True) as mrc:
                        mrc.set_data(np.zeros((8, 8, 8), dtype=np.float32))

        class Header:
            def __init__(handler, fileName):
                handler.fileName = fileName

            def get3dCoordsFrom3dStack(handler, scaleFactor=1, invertZ=False):
                with open(handler.fileName) as f:
                    return [[float(v) for v in line.split()] for line in f]

            def getProjsFrom2dStack(handler, shrink=1):
                return []

        return [mock.patch.object(prot, 'runJob', side_effect=runJob),
                mock.patch.object(tsExtractionModule, 'EmanHdf5Handler', Header),
                mock.patch.object(tsExtractionModule, 'coords2Json'), mock.patch.object(tsExtractionModule, 'ts2Json'),
                mock.patch.object(tsExtractionModule, 'ctfTomo2Json')]

    def _run(self, prot, tsId, steps=('createExtractionEmanPrjStep', 'convertTsStep', 'writeData2JsonFileStep',
                                      'extractParticlesStep', 'convertOutputStep', 'createOutputStep')):
        patches = self._eman(prot)
        for patch in patches:
            patch.start()
        try:
            for step in steps:
                getattr(prot, step)(tsId)
        finally:
            for patch in patches:
                patch.stop()

    @staticmethod
    def _particles(prot):
        """{tsId: [file of each particle]}"""
        out = getattr(prot, tsExtractionOutputs.subtomograms.name, None)
        result = {}
        for particle in (out or []):
            result.setdefault(particle.getTsId(), []).append(basename(particle.getFileName()))
        return result

    def testATiltSeriesThatFailsDoesNotStopTheOthers(self):
        prot = self._newProt()
        self.failing = {'TS_01'}

        self._run(prot, 'TS_01')
        self._run(prot, 'TS_02')
        prot._closeOutputSet()

        self.assertEqual(sorted(self._particles(prot)), ['TS_02'])

    def testTheOutputIsOpenUntilItIsClosed(self):
        prot = self._newProt()
        self._run(prot, 'TS_01')

        self.assertTrue(getattr(prot, tsExtractionOutputs.subtomograms.name).isStreamOpen(),
                        "Consumers would take the particles of TS_01 as all there is.")
        self._run(prot, 'TS_02')
        prot._closeOutputSet()
        self.assertTrue(getattr(prot, tsExtractionOutputs.subtomograms.name).isStreamClosed())

    def testExtractingAgainDoesNotDuplicateParticles(self):
        prot = self._newProt(tsIds=['TS_01'])
        self._run(prot, 'TS_01', steps=('createExtractionEmanPrjStep', 'convertTsStep', 'writeData2JsonFileStep',
                                         'extractParticlesStep'))

        self._run(prot, 'TS_01', steps=('extractParticlesStep', 'convertOutputStep', 'createOutputStep'))

        self.assertEqual(len(self._particles(prot)['TS_01']), 2)

    def testARepeatedOutputStepPublishesOnce(self):
        prot = self._newProt(tsIds=['TS_01'])
        self._run(prot, 'TS_01')

        self._run(prot, 'TS_01', steps=('createOutputStep',))

        self.assertEqual(len(self._particles(prot)['TS_01']), 2)

    def testATsIdThatStartsAnotherKeepsItsOwnParticles(self):
        prot = self._newProt(tsIds=['TS_1', 'TS_10'])

        self._run(prot, 'TS_10')
        self._run(prot, 'TS_1')

        self.assertEqual(self._particles(prot)['TS_1'], ['TS_1__tomobox-1.mrc', 'TS_1__tomobox-2.mrc'])

    def testTheStepsRunFromTheirPersistedArguments(self):
        prot = self._newProt(tsIds=['TS_01'])
        steps = []

        def insert(func, *args, **kwargs):
            steps.append((func, args))
            return len(steps)

        with mock.patch.object(prot, '_initialize', return_value=prot.mdDict), \
                mock.patch.object(prot, '_insertFunctionStep', side_effect=insert):
            prot._insertAllSteps()

        firstArgs = {func.__name__: jsonModule.loads(FunctionStep(func, func.__name__, *args).argsStr.get())[0]
                     for func, args in steps if args}
        self.assertEqual(set(firstArgs.values()), {'TS_01'}, "Some steps store objects instead of the tsId: %s" % firstArgs)


class TestEmanEstimateCtfSteps(SyntheticInputsTest):
    """Steps of the CTF estimation, with EMAN simulated: e2spt_tomoctf.py writes defocus and phase into the json
    of each tilt series."""

    def setUp(self):
        super().setUp()
        self.failing = set()

    def _newProt(self, tsIds=('TS_01', 'TS_02')):
        prot = self.proj.newProtocol(EmanProtEstimateCTF)
        prot.inputTS.copy(self._tsSet('ts', {tsId: 3 for tsId in tsIds}, aligned=True))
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

    def _run(self, prot):
        def runJob(program, args, cwd=None, **kwargs):
            if 'tomoctf' in str(program):
                tsId = basename(args.split()[0])[:-4]
                if tsId in self.failing:
                    raise Exception('e2spt_tomoctf.py failed')
                with open(join(prot.getInfoDir(), '%s_info.json' % tsId), 'w') as f:
                    jsonModule.dump({'defocus': [1.0, 2.0, 3.0], 'phase': [0, 0, 0]}, f)

        with mock.patch.object(prot, 'runJob', side_effect=runJob), mock.patch.object(estimateCtfModule, 'ts2Json'):
            for func, args in self._steps(prot):
                func(*args)

    def testATiltSeriesWhoseEstimationFailsDoesNotStopTheOthers(self):
        prot = self._newProt()
        self.failing = {'TS_01'}

        self._run(prot)

        ctfs = getattr(prot, prot._possibleOutputs.CTFs.name)
        self.assertEqual({ctf.getTsId(): [round(c.getDefocusU()) for c in ctf] for ctf in ctfs},
                         {'TS_02': [10000, 20000, 30000]})

    def testTheStepsRunFromTheirPersistedArguments(self):
        prot = self._newProt(tsIds=['TS_01'])

        stored = [jsonModule.loads(FunctionStep(func, func.__name__, *args).argsStr.get())
                  for func, args in self._steps(prot)]

        self.assertTrue(all(args in ([], ['TS_01']) for args in stored),
                        "Some steps store objects instead of the tsId: %s" % stored)


class TestEmanRefinementChecks(SyntheticInputsTest):
    """What the new refinements check before running EMAN, and how they build its command."""

    def _volume(self, name):
        fn = join(self.dataDir, name)
        with mrcfile.new(fn, overwrite=True) as mrc:
            mrc.set_data(np.zeros((8, 8, 8), dtype=np.float32))
        return fn

    def _particles(self, previousRefinement=False):
        particles = EmanSetOfParticles(filename=self._newSetFile('particles'))
        particles.setSamplingRate(1.0)
        fn = self._volume('ptcl.mrc')
        particle = EmanParticle(stack3dHdf=fn)
        particle.setLocation(fn)
        particle.setSamplingRate(1.0)
        particle.setTransform(Transform(np.eye(4)))
        particles.append(particle)
        if previousRefinement:
            particles.setAli2dLstFile('aliptcls2d_01.lst')
            particles.setAli3dLstFile('aliptcls3d_01.lst')
        particles.write()
        return self._publish(particles)

    def _reference(self, halves=False, volumeClass=AverageSubTomogram):
        ref = volumeClass(location=self._volume('ref.mrc'))
        ref.setSamplingRate(1.0)
        if halves:
            ref.setHalfMaps([self._volume('ref_even.mrc'), self._volume('ref_odd.mrc')])
        return self._publish(ref)

    def _newProt(self, protClass, particles, ref=None, **kwargs):
        prot = self.proj.newProtocol(protClass, **kwargs)
        getattr(prot, IN_SUBTOMOS).copy(particles)
        if ref:
            getattr(prot, REF_VOL).copy(ref)
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        return prot

    def testPIterationsAreCountedWithTheirRepetitions(self):
        prot = self._newProt(EmanProtTomoRefinementNew, self._particles(), iters='p12,t,r')

        self.assertEqual(prot._getNoPIters(), 12, "The alignments would be read from the file of another iteration.")

    def testARefinementWithoutPIterationsIsRejected(self):
        prot = self._newProt(EmanProtTomoRefinementNew, self._particles(), self._reference(), iters='t,r')

        self.assertTrue(any("'p'" in msg for msg in prot._validate()))

    def testContinuingARefinementNeedsAReferenceWithHalves(self):
        particles = self._particles(previousRefinement=True)
        prot = self._newProt(EmanProtTomoRefinementNew, particles, self._reference(halves=False))

        self.assertTrue(any('even/odd' in msg for msg in prot._validate()))
        prot = self._newProt(EmanProtTomoRefinementNew, particles, self._reference(halves=True))
        self.assertFalse(any('even/odd' in msg for msg in prot._validate()))

    def testAMultiRefinementAcceptsASingleVolumeAsReference(self):
        prot = self._newProt(EmanProtMultiRefinementNew, self._particles(), self._reference(volumeClass=Volume),
                             nClasses=0)

        self.assertEqual((prot.getNoRefs(), len(prot.getReferenceFiles())), (1, 1))
        self.assertEqual(prot._validate(), [])

    def testAMultiRefinementPassesTheExtraParametersToEman(self):
        prot = self._newProt(EmanProtMultiRefinementNew, self._particles(), self._reference(), extraParams='--foo 7')
        prot.refFiles = None

        self.assertIn('--foo 7', prot._genRefineMultiCmd())
