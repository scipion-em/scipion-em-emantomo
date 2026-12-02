# **************************************************************************
# *
# * Authors:     Scipion Team (scipion@cnb.csic.es)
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
import functools
import glob
import logging
from enum import Enum
from os import remove
from os.path import join, exists
from typing import List
import numpy as np
import emantomo
from emantomo.constants import TS_DIR, TLT_DIR, TOMOGRAMS_DIR, EMAN_ALI_LOSS, ALI_LOSS, TLT_PARAMS, \
    EMAN_OFF_TILT_AXIS
from emantomo.convert import ts2Json, loadJson, convertBetweenHdfAndMrc
from emantomo.objects import EmanMetaData, EmanHdf5Handler
from emantomo.protocols.protocol_base import ProtEmantomoBase, IN_TS
from emantomo.utils import genJsonFileName, getPresentTsIdsInSet
from pwem import ALIGN_2D
from pwem.convert.headers import fixVolume
from pwem.emlib.image import ImageHandler
from pwem.objects import Transform
from pyworkflow.object import Set, Float
from pyworkflow.protocol import PointerParam, BooleanParam, IntParam, FloatParam, LEVEL_ADVANCED, \
    EnumParam, StringParam, GT, LE
from pwem.protocols import EMProtocol
from pyworkflow.utils import makePath, createLink, Message, redStr, removeBaseExt, cleanPath, cyanStr
from tomo.objects import SetOfTiltSeries, SetOfTomograms, TiltSeries, Tomogram

logger = logging.getLogger(__name__)

# Tomo size choices
SIZE_1K = 0
SIZE_2K = 1
SIZE_4K = 2
R1K = '1k'
R2K = '2k'
R4K = '4k'
OUT_TOMO_SIZE_CHOICES = [R1K, R2K, R4K]
RESOLUTION = {R1K: 1024, R2K: 2048, R4K: 4096}


class outputObjects(Enum):
    tiltSeries = SetOfTiltSeries
    tomograms = SetOfTomograms


OUTPUT_TS_FAILED_NAME = 'FailedTiltSeries'
# The steps return one file here as their result file. On Continue, pyworkflow keeps a finished step
# finished only while its result files exist, so removing the ones of a tilt series that failed makes its
# steps run again.
STEP_RESULTS_DIR = 'STEP_RESULTS'
# The steps of each tilt series, by the name of their result files.
TS_STEPS = ('convert', 'json', 'eman', 'convertOutput', 'output')


def _withStepResult(kind):
    """ Have a step of a tilt series return its result file, whatever became of the tilt series. """
    def decorator(func):
        @functools.wraps(func)
        def step(self, tsId, *args, **kwargs):
            func(self, tsId, *args, **kwargs)
            return self._stepResultFile('%s_%s' % (kind, tsId))
        return step
    return decorator


class EmanProtTsAlignTomoRec(ProtEmantomoBase):
    """
    This protocol wraps *e2tomogram.py* EMAN2 program.

    Tilt series alignment and tomogram reconstruction.
    Tomograms are not normally reconstructed at full resolution, generally limited to 1k x 1k or 2k x 2k,
    but the tilt-series are aligned at full resolution. For high resolution subtomogram averaging, the raw
    tilt-series data is used, based on coordinates from particle picking in the downsampled tomograms.
    On a typical workstation reconstruction takes about 4-5 minutes per tomogram.
    """

    _label = 'Alignment and reconstruction'
    _possibleOutputs = {**{output.name: output.value for output in outputObjects},
                        OUTPUT_TS_FAILED_NAME: SetOfTiltSeries}
    program = "e2tomogram.py"

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._tiltAxisAngle = None
        self._finalSamplingRate = None
        self.inTsSet = None
        self._doUpdateTiltAxisAng = False  # If the user introduces a value manually, it must be updated in the metadata

    # --------------------------- DEFINE param functions ----------------------
    def _defineParams(self, form):
        alignCond = 'doAlignment'
        recCond = 'doRec'

        form.addSection(label=Message.LABEL_INPUT)
        form.addParam(IN_TS, PointerParam,
                      pointerClass='SetOfTiltSeries',
                      label="Tilt Series",
                      important=True,
                      help='Select the set of tilt series to be aligned and/or to reconstruct the corresponding '
                           'tomograms.')
        form.addParam('compressBits', IntParam,
                      default=8,
                      label='Bit compression',
                      expertLevel=LEVEL_ADVANCED,
                      help='Number of bits of precision in outputs with lossless compression. Value -1 means '
                           'uncompressed float')
        form.addParam('keepHdfFile', BooleanParam,
                      default=False,
                      label='Keep hdf files?',
                      expertLevel=LEVEL_ADVANCED,
                      help='If set to Yes, the generated files will be saved in both HDF and MRC formats. They are '
                           'generated in HDF and then converted into MRC. The HDF files are deleted by default to '
                           'save storage.')
        self._addBinThreads(form)

        form.addSection(label='Tilt series alignment')
        form.addParam('doAlignment', BooleanParam,
                      default=True,
                      label='Align the tilt series?')
        form.addParam('nLandmarks', IntParam,
                      default=20,
                      condition=alignCond,
                      label='No. landmarks to use')
        form.addParam('pkKeep', FloatParam,
                      default=0.9,
                      label='Fraction of landmarks to keep in the tracking',
                      validators=[GT(0), LE(1)],
                      expertLevel=LEVEL_ADVANCED,
                      condition=alignCond)
        form.addParam('patchTrack', EnumParam,
                      display=EnumParam.DISPLAY_HLIST,
                      choices=['0', '1', '2'],
                      default=0,
                      condition=alignCond,
                      label='No. patch tracking iterations',
                      expertLevel=LEVEL_ADVANCED,
                      help='use patch tracking before landmark based alignment. input 0/1/2 as the number of patch ' \
                           'tracking iterations.')
        form.addParam('boxSizeTrk', IntParam,
                      default=32,
                      label='Box size of the particles for tracking (px)',
                      condition=alignCond,
                      expertLevel=LEVEL_ADVANCED,
                      help='It may be helpful to use a larger one for fiducial-less cases.')
        form.addParam('letEmanEstimateTilts', BooleanParam,
                      default=False,
                      label='Should Eman estimate the tilt angles?',
                      condition=alignCond,
                      expertLevel=LEVEL_ADVANCED,
                      help='If set to No, a .tlt file will be generated containing the tilt angles read from Scipion '
                           'imported tilt series metadata and passed to Eman. Default=True will let Eman to estimate '
                           'the tilt angles, following the Eman original default behavior.')
        form.addParam('zeroId', IntParam,
                      default=-1,
                      label='Index of the center tilt',
                      condition=f'{alignCond} and letEmanEstimateTilts',
                      help='If set -1, it will be estimated by EMAN.')
        form.addParam('tiltAxisAngle', FloatParam,
                      allowsNull=True,
                      label='Tilt axis angle',
                      condition=alignCond,
                      expertLevel=LEVEL_ADVANCED,
                      help='If not provided, it will be read from the tilt series metadata. If it is not '
                           'contained in the metadata, it will be estimated by EMAN.')
        form.addParam('writeIntermediateRes', BooleanParam,
                      default=False,
                      condition=alignCond,
                      expertLevel=LEVEL_ADVANCED,
                      label='Write intermediate results?')

        form.addSection(label='Tomogram reconstruction')
        form.addParam('doRec', BooleanParam,
                      default=True,
                      label='Reconstruct the tomograms?')
        form.addParam('outsize', EnumParam,
                      display=EnumParam.DISPLAY_HLIST,
                      default=SIZE_1K,
                      choices=OUT_TOMO_SIZE_CHOICES,
                      condition=recCond,
                      label='Size of the output tomograms')
        form.addParam('nIters', StringParam,
                      default='2,1,1,1',
                      condition=recCond,
                      expertLevel=LEVEL_ADVANCED,
                      label='No. iterations for 500, 1K, 2K, and 8K images')
        form.addParam('clipz', IntParam,
                      default=-1,
                      condition=recCond,
                      label='Thickness (px)',
                      help='Z thickness of the final tomogram output. default is -1, (5/16 of tomogram length).')
        form.addParam('tltkeep', FloatParam,
                      default=0.9,
                      label='Fraction of tilts to keep in the reconstruction',
                      expertLevel=LEVEL_ADVANCED,
                      condition=recCond,
                      validators=[GT(0), LE(1)])
        form.addParam('bytile', BooleanParam,
                      default=True,
                      condition=recCond,
                      expertLevel=LEVEL_ADVANCED,
                      label='Make final tomogram by tiles?')
        form.addParam('moreTile', BooleanParam,
                      default=False,
                      label='Sample more tiles during rec.?',
                      condition=recCond,
                      expertLevel=LEVEL_ADVANCED,
                      help='If set to Yes, the processing time will be greater, but it can be useful to reduce the '
                           'boundary artifacts when the sample is thick.')
        form.addParam('correctrot', BooleanParam,
                      default=False,
                      label='Correct rotation',
                      condition=recCond,
                      expertLevel=LEVEL_ADVANCED,
                      help='Correct for global rotation and position sample flat in tomogram.')
        form.addParam('correctXDrift', BooleanParam,
                      default=False,
                      condition=recCond,
                      label='Correct drifting along the X axis?',
                      expertLevel=LEVEL_ADVANCED)
        form.addParam('filterres', FloatParam,
                      default=40,
                      condition=recCond,
                      label='Filter final tomogram to target resolution (Å)')
        form.addParam('rmbeadthr', FloatParam,
                      default=-1.0,
                      label='Density value threshold for removing beads',
                      expertLevel=LEVEL_ADVANCED,
                      condition=recCond,
                      help='"Density value threshold (of sigma) for removing beads. High contrast objects beyond this '
                           'value will be removed. Default is -1 for not removing.')
        form.addParam('extrapad', BooleanParam,
                      default=False,
                      label='Extra pad',
                      expertLevel=LEVEL_ADVANCED,
                      condition=recCond,
                      help='Use extra padding for tilted reconstruction. It is slower and costs more memory, '
                           'but reduces the boundary artifacts when the sample is thick.')
        form.addParallelSection(threads=4, mpi=0)

    # --------------------------- INSERT steps functions ----------------------

    def _insertAllSteps(self):
        self._initialize()
        self._prepareFailedForRetry()
        # Only persistable arguments: Continue rebuilds the steps from them
        for tsId in self.mdDict:
            self._insertFunctionStep(self.convertTsStep, tsId, needsGPU=False)
            # Generate initial json file required by EMAN for the reconstruction considering a previous alignment
            if self.doRec.get() and not self.doAlignment.get():
                self._insertFunctionStep(self.writeData2JsonFileStep, tsId, needsGPU=False)
            self._insertFunctionStep(self.emanStep, tsId, needsGPU=False)
            self._insertFunctionStep(self.convertOutputStep, tsId, needsGPU=False)
            self._insertFunctionStep(self.createOutputStep, tsId, needsGPU=False)
        self._insertFunctionStep(self.closeOutputSetsStep)

    # --------------------------- STEPS functions -----------------------------
    def _initialize(self) -> List[EmanMetaData]:
        self.inTsSet = getattr(self, IN_TS).get()
        tltDir = self._getExtraPath(TLT_DIR)
        self.createInitEmanPrjDirs()
        makePath(tltDir)
        if self.tiltAxisAngle.get():  # Value from form
            self._doUpdateTiltAxisAng = True

        mdObjList = []
        presentTsIds = getPresentTsIdsInSet(self.inTsSet)
        tsDict = {ts.getTsId(): ts.clone(ignoreAttrs=[]) for ts in self.inTsSet if ts.getTsId() in presentTsIds}
        counter = 0
        for tsId, ts in tsDict.items():
            if not self.letEmanEstimateTilts.get():
                # Generate tlt file depending on the user choice about the tilt angles
                ts.generateTltFile(join(tltDir, tsId + '.tlt'))
            mdObjList.append(EmanMetaData(tsId=tsId,
                                          ts=ts,
                                          tsHdfName=join(TS_DIR, f'{tsId}.hdf'),
                                          jsonFile=genJsonFileName(self.getInfoDir(), tsId),
                                          processingInd=counter))
            counter += 1
        self.mdDict = {mdObj.tsId: mdObj for mdObj in mdObjList}
        # Set in every execution, as the output steps use it, also when Continue only has those left
        self.getTAxisAngle()
        return mdObjList

    def writeData2JsonFileStep(self, tsId: str):
        mdObj = self._getMd(tsId)
        if tsId in self.failedItems:
            return
        try:
            # Generate initial json file required by EMAN for the reconstruction considering a previous alignment
            ts2Json(mdObj, mode='w')
        except Exception as e:
            self.failedItems.append(tsId)
            logger.error(redStr(f'tsId = {tsId} -> ts2Json execution failed '
                                f'with the exception -> {e}'))

    def emanStep(self, tsId: str):
        mdObj = self._getMd(tsId)
        if tsId in self.failedItems:
            return
        try:
            program = emantomo.Plugin.getProgram(self.program)
            self.runJob(program, self._genCmd(mdObj), cwd=self._getExtraPath())
        except Exception as e:
            self.failedItems.append(tsId)
            logger.error(redStr(f'tsId = {tsId} -> {self.program} execution failed '
                                f'with the exception -> {e}'))

    def convertOutputStep(self, tsId: str):
        mdObj = self._getMd(tsId)
        if tsId in self.failedItems:
            return
        try:
            # Create a link that will be the non-interpolated TS output file name
            outFile = self.getOutTsNonInterpFName(tsId)
            if not exists(outFile):
                createLink(mdObj.ts.getFirstItem().getFileName(), outFile)
            # Convert the tomogram from HDF format into MRC, unless a previous execution of this step did it
            outFName = self.getOutTomoFName(tsId)
            if self.doRec.get() and not exists(outFName):
                hdfTomo = self.getCurrentHdfFile(TOMOGRAMS_DIR, tsId)
                eh = EmanHdf5Handler(hdfTomo)
                extraArgs = '--apix %.3f ' % eh.getSamplingRate()
                convertBetweenHdfAndMrc(self, hdfTomo, outFName, extraArgs=extraArgs)
                fixVolume(outFName)
        except Exception as e:
            self.failedItems.append(tsId)
            logger.error(redStr(f'tsId = {tsId} -> Unable to convert output with exception {e}. Skipping... '))

    def createOutputStep(self, tsId: str):
        mdObj = self._getMd(tsId)
        with self._lock:
            try:
                # Each output only once, also when this step is run again after publishing
                # TS alignment
                if self.doAlignment.get() and tsId not in self._getPublishedTsIds(outputObjects.tiltSeries.name):
                    jsonDict = loadJson(mdObj.jsonFile)
                    aliLoss = jsonDict[ALI_LOSS]
                    alignParams = jsonDict[TLT_PARAMS]
                    self._createOutputTs(mdObj, alignParams, aliLoss)

                # Tomogram reconstruction
                if self.doRec.get() and tsId not in self._getPublishedTsIds(outputObjects.tomograms.name):
                    sRate = EmanHdf5Handler(self.getCurrentHdfFile(TOMOGRAMS_DIR, tsId)).getSamplingRate()
                    tomogram = Tomogram()
                    tomogram.setFileName(self.getOutTomoFName(tsId))
                    tomogram.setSamplingRate(sRate)
                    tomogram.setTsId(tsId)
                    acq = mdObj.ts.getAcquisition().clone()
                    if self._doUpdateTiltAxisAng:
                        acq.setTiltAxisAngle(self._tiltAxisAngle)
                    tomogram.setAcquisition(acq)
                    # Set default tomogram origin
                    tomogram.setOrigin(newOrigin=False)
                    outTomoSet = self.getOutputSetOfTomograms(sRate)
                    outTomoSet.append(tomogram)
                    outTomoSet.update(tomogram)
                    outTomoSet.write()
                    self._store(outTomoSet)
            except Exception as e:
                # One tilt series failing must not take the whole run down, nor vanish from the outputs
                logger.error(redStr(f'tsId = {tsId} -> Unable to register the output with exception {e}.'))
                self._addToFailedTs(mdObj.ts)

    def closeOutputSetsStep(self):
        # Closed in any case: an open output keeps its consumers waiting
        self._closeOutputSet()
        outPutDict = {}
        if self.doAlignment.get():
            outPutDict[outputObjects.tiltSeries.name] = None
        if self.doRec.get():
            outPutDict[outputObjects.tomograms.name] = None

        # Remove HDF files if requested
        # Delete de HDF files if requested
        if not self.keepHdfFile.get():
            hdfExt = '*.hdf'
            tsHdfs = glob.glob(join(self.getTsDir(), hdfExt))
            tomoHdfs = glob.glob(join(self.getTomogramsDir(), hdfExt))
            for hdfFile in tsHdfs + tomoHdfs:
                remove(hdfFile)

        # Check if any output was generated before finishing the execution
        failedOutputList = []
        for attr in outPutDict.keys():
            output = getattr(self, attr, None)
            if not output or (output and len(output) == 0):
                failedOutputList.append(attr)
        if failedOutputList:
            raise Exception(f'No output/s {failedOutputList} were generated. Please check the '
                            f'Output Log > run.stdout and run.stderr')
        return self._stepResultFile('close')

    convertTsStep = _withStepResult('convert')(ProtEmantomoBase.convertTsStep)
    writeData2JsonFileStep = _withStepResult('json')(writeData2JsonFileStep)
    emanStep = _withStepResult('eman')(emanStep)
    convertOutputStep = _withStepResult('convertOutput')(convertOutputStep)
    createOutputStep = _withStepResult('output')(createOutputStep)

    # --------------------------- Continue -----------------------------------
    def _stepResultPath(self, name: str) -> str:
        return self._getExtraPath(STEP_RESULTS_DIR, '%s.TXT' % name)

    def _stepResultFile(self, name: str) -> str:
        """ The result file of a step: Continue runs the step again once it is removed. """
        makePath(self._getExtraPath(STEP_RESULTS_DIR))
        path = self._stepResultPath(name)
        open(path, 'a').close()
        return path

    def _doneTsIds(self) -> set:
        """ The tilt series in every output this run produces. """
        doneTsIds = None
        for enabled, outputName in ((self.doAlignment.get(), outputObjects.tiltSeries.name),
                                    (self.doRec.get(), outputObjects.tomograms.name)):
            if enabled:
                tsIds = self._getPublishedTsIds(outputName)
                doneTsIds = tsIds if doneTsIds is None else doneTsIds & tsIds
        return doneTsIds or set()

    def _prepareFailedForRetry(self):
        """ Have Continue process again the tilt series that failed (or were not published everywhere).

        pyworkflow does not run a finished step again, so their steps, and the closing one, lose their
        result files. The failed output is dropped and made again with whatever fails this time, so it
        never lists a tilt series processed well since. """
        failedTs = getattr(self, OUTPUT_TS_FAILED_NAME, None)
        if failedTs is not None:
            logger.info(cyanStr(f'{OUTPUT_TS_FAILED_NAME}: processing again what failed before'))
            self.deleteOutput(failedTs)

        doneTsIds = self._doneTsIds()
        retried = [tsId for tsId in self.mdDict if tsId not in doneTsIds
                   and any(exists(self._stepResultPath('%s_%s' % (kind, tsId))) for kind in TS_STEPS)]

        for tsId in retried:
            cleanPath(*[self._stepResultPath('%s_%s' % (kind, tsId)) for kind in TS_STEPS])

        if retried:
            cleanPath(self._stepResultPath('close'))

    # --------------------------- INFO functions --------------------------------
    def _validate(self):
        errMsg = super()._validate()
        if not self.doAlignment.get() and not self.doRec.get():
            errMsg.append('No TS alignment nor tomogram reconstruction selected!')
        return errMsg

    # --------------------------- UTILS functions ----------------------------
    def getCommonArgs(self, tsId):
        args = ' %s ' % self._getTsFile(tsId)
        args += '--threads=%i ' % self.binThreads.get()
        return args

    def _genCmd(self, mdObj: EmanMetaData) -> str:
        cmd = [self.getCommonArgs(mdObj.tsId)]
        if self.doAlignment.get():
            cmd.append(self._getAlignArgs(mdObj))
        if self.doRec.get():
            cmd.append(self._getRecArgs())
        else:
            cmd.append('--dryrun')
        return ' '.join(cmd)

    # --------------------------- TS alignment UTILS functions ----------------------------
    @staticmethod
    def _getTsFile(tsId):
        return join(TS_DIR, f'{tsId}.hdf')  # Written by convertTsStep

    def getTAxisAngle(self):
        """The tilt axis angles is expected to be in the metadata at this point, but the user can introduce it manually
        if necessary. The hierarchy to choose the tilt axis angle value is: if no tilt axis value is introduced, it
        will be read from the tilt series metadata."""
        if not self._tiltAxisAngle:
            ts = self.inTsSet.getFirstItem()
            if self.tiltAxisAngle.get():  # Value from form
                self._tiltAxisAngle = self.tiltAxisAngle.get()
            elif ts.getAcquisition().getTiltAxisAngle():  # Value from the TS metadata
                self._tiltAxisAngle = ts.getAcquisition().getTiltAxisAngle()
        return self._tiltAxisAngle

    def _getAlignArgs(self, mdObj):
        tAx = self.getTAxisAngle()
        args = [
            f'--npk={self.nLandmarks.get()}',
            f'--pkkeep={self.pkKeep.get():.2f}',
            f'--bxsz={self.boxSizeTrk.get()}',
            f'--patchtrack={self.patchTrack.get()}',
            f'--compressbits={self.compressBits.get()}'
        ]
        if self.letEmanEstimateTilts.get():
            # Introduce angular step and zero id
            args.append(f'--tltstep={mdObj.ts.getAcquisition().getStep()}')
            args.append(f'--zeroid={self.zeroId.get()}')
        else:
            args.append(f'--rawtlt={join(TLT_DIR, mdObj.tsId + ".tlt")}')
        if not self.writeIntermediateRes.get():
            args.append('--notmp')
        if tAx:
            args.append(f'--tltax={tAx:.2f}')
        args.append('--verbose=9')
        return ' '.join(args)

    def getOutputSetOfTs(self):
        inTs = self.inputTS.get()
        outTsSet = self.getTiltSeries()
        if outTsSet:
            outTsSet.enableAppend()
        else:
            outTsSet = SetOfTiltSeries.create(self._getPath(), prefix='tiltseries')
            outTsSet.copyInfo(inTs)
            alignment = ALIGN_2D

            outTsSet.setAlignment(alignment)
            outTsSet.setStreamState(Set.STREAM_OPEN)
            # Defined as soon as it exists, so a Continue keeps what was published
            self._defineOutputs(**{outputObjects.tiltSeries.name: outTsSet})
            self._defineSourceRelation(self.inputTS, outTsSet)

        return outTsSet

    def getTiltSeries(self):
        return getattr(self, outputObjects.tiltSeries.name, None)

    def setTiltSeries(self, tsSet):
        setattr(self, outputObjects.tiltSeries.name, tsSet)

    def _createOutputTs(self, mdObj, alignParams, aliLoss):
        tiltSeries = self._createCurrentOutTs(mdObj)
        outFileName = self.getOutTsNonInterpFName(mdObj.tsId)
        # Every tilt image is built before anything is published
        outTis = []
        for idx, ti in enumerate(mdObj.ts.iterItems()):
            outTi = ti.clone()
            transform = Transform()
            outTi.setFileName(outFileName)
            curerntAlignParams = alignParams[idx]
            setattr(outTi, EMAN_ALI_LOSS, Float(aliLoss[idx]))
            # Transformation matrix
            transformMatrix = self._genTrMatrixFromEmanAlign(curerntAlignParams)
            transform.setMatrix(transformMatrix)
            outTi.setTransform(transform)
            tiltAngleRefined = curerntAlignParams[3]
            outTi.setTiltAngle(tiltAngleRefined)
            offTiltAngle = curerntAlignParams[4]
            setattr(outTi, EMAN_OFF_TILT_AXIS, Float(offTiltAngle))  # Extended parameter
            outTis.append(outTi)

        outTsSet = self.getOutputSetOfTs()
        outTsSet.append(tiltSeries)
        for outTi in outTis:
            tiltSeries.append(outTi)
        outTsSet.update(tiltSeries)
        outTsSet.write()
        self._store(outTsSet)
        return tiltSeries

    def _createCurrentOutTs(self, mdObj):
        ts = mdObj.ts
        tsId = ts.getTsId()
        tiltSeries = TiltSeries(tsId=tsId)
        tiltSeries.copyInfo(ts)
        tiltSeries.setAlignment2D()
        if self._doUpdateTiltAxisAng:
            acq = ts.getAcquisition()
            acq.setTiltAxisAngle(self._tiltAxisAngle)
            tiltSeries.setAcquisition(acq)
        return tiltSeries
        # --------------------------- reconstruct tomograms UTILS functions ----------------------------

    def _getRecArgs(self):
        args = [f'--outsize={OUT_TOMO_SIZE_CHOICES[self.outsize.get()]}',
                f'--niter={self.nIters.get()}',
                f'--clipz={self.clipz.get()}',
                f'--filterres={self.filterres.get():.2f}',
                f'--rmbeadthr={self.rmbeadthr.get():.2f}',
                f'--tltkeep={self.tltkeep.get()}']

        if self.doRec.get() and not self.doAlignment.get():
            args.append('--load')  # Load existing tilt parameters
            args.append('--noali')  # Skip initial alignment

        if self.bytile.get():
            args.append('--bytile')
            if self.doAutoclipXY():
                args.append('--autoclipxy')

        if self.moreTile.get():
            args.append('--moretile')

        if self.correctrot.get():
            args.append('--correctrot')

        if self.extrapad.get():
            args.append('--extrapad')

        if self.correctXDrift.get():
            args.append('--xdrift')

        return ' '.join(args)

    # def getFinalSampligRate(self):
    #     # It has to be recalculated due to EMAN size management
    #     if not self._finalSamplingRate:
    #         tsSet = self.inputTS.get()
    #         sizeX = tsSet.getDimensions()[0]
    #         exponent = np.ceil(np.log2(sizeX / RESOLUTION[OUT_TOMO_SIZE_CHOICES[self.outsize.get()]]).clip(min=0))
    #         binning = 2 ** exponent
    #         self._finalSamplingRate = binning * tsSet.getSamplingRate()
    #     return self._finalSamplingRate

    # def _getOutTomoName(self, tsId):
    #     return glob.glob(self._getExtraPath(TOMOGRAMS_DIR, '%s*.mrc' % tsId))[0]

    def getOutputSetOfTomograms(self, sRate: float = None):
        """ :param sRate: sampling rate of the tomograms, from the header of the HDF written by EMAN. """
        outTomograms = self.getTomograms()
        if outTomograms:
            outTomograms.enableAppend()
            tomograms = outTomograms
        else:
            tomograms = SetOfTomograms.create(self._getPath(), prefix='tomograms')
            tomograms.copyInfo(self.inputTS.get())
            tomograms.setSamplingRate(sRate)
            tomograms.setStreamState(Set.STREAM_OPEN)
            # Defined as soon as it exists, so a Continue keeps what was published
            self._defineOutputs(**{outputObjects.tomograms.name: tomograms})
            self._defineSourceRelation(self.inputTS, tomograms)

        return tomograms

    def _getPublishedTsIds(self, outputName: str) -> set:
        output = getattr(self, outputName, None)
        return set(output.getTSIds()) if output else set()

    def _addToFailedTs(self, ts: TiltSeries) -> None:
        """ Register the input tilt series ts in the failed output, once. """
        tsId = ts.getTsId()
        if tsId in self._getPublishedTsIds(OUTPUT_TS_FAILED_NAME):
            return
        failedTs = getattr(self, OUTPUT_TS_FAILED_NAME, None)
        if failedTs:
            failedTs.enableAppend()
        else:
            failedTs = SetOfTiltSeries.create(self._getPath(), prefix='tiltseriesFailed')
            failedTs.copyInfo(self.inputTS.get())
            failedTs.setStreamState(Set.STREAM_OPEN)
            self._defineOutputs(**{OUTPUT_TS_FAILED_NAME: failedTs})
            self._defineSourceRelation(self.inputTS, failedTs)
        tiltImages = [ti.clone() for ti in ts.iterItems()]
        newTs = ts.clone()
        failedTs.append(newTs)
        for ti in tiltImages:
            newTs.append(ti)
        failedTs.update(newTs)
        failedTs.write()
        self._store(failedTs)

    def getTomograms(self):
        return getattr(self, outputObjects.tomograms.name, None)

    def setTomograms(self, tomoSet):
        setattr(self, outputObjects.tomograms.name, tomoSet)

    def getCurrentHdfFile(self, dirName, tsId):
        """ The HDF file of tsId in dirName: <tsId>.hdf, or <tsId>__<suffix>.hdf as EMAN names them (e.g. __bin4),
        never the one of another tsId that starts the same (TS_1 and TS_10). """
        return [fn for fn in glob.glob(self._getExtraPath(dirName, tsId + '*.hdf'))
                if removeBaseExt(fn) == tsId or removeBaseExt(fn).startswith(tsId + '__')][0]

    @staticmethod
    def _genTrMatrixFromEmanAlign(alignParams):
        matrix = np.eye(3)
        rotMatrix = np.eye(2)
        # tlt_params: (N, 5) list, where N is the number of tilt in the tilt series. The columns are translation
        # along x,y axis, and rotation around z, y, x axis in the EMAN coordinates. The translation is in unbinned
        # pixels, and rotation is in degrees
        rotAngle = -np.deg2rad(alignParams[2])
        offTiltAngle = alignParams[4]
        tx = -alignParams[0]
        ty = -alignParams[1]
        rotAngleCorrected = rotAngle + np.deg2rad(offTiltAngle)
        rotMatrix[0, 0] = rotMatrix[1, 1] = np.cos(rotAngleCorrected)
        rotMatrix[0, 1] = np.sin(rotAngleCorrected)
        rotMatrix[1, 0] = -np.sin(rotAngleCorrected)
        shiftsEman = np.array([tx, ty])
        shiftsImod = rotMatrix.dot(shiftsEman)
        matrix[0, 0] = matrix[1, 1] = rotMatrix[0, 0]
        matrix[0, 1] = rotMatrix[0, 1]
        matrix[1, 0] = rotMatrix[1, 0]
        matrix[0, 2] = shiftsImod[0]
        matrix[1, 2] = shiftsImod[1]
        return matrix

    def doAutoclipXY(self):
        """Code behavior expected for EMAN's option autoclipxy to be automatic.
        From EMAN tutorial https://blake.bcm.edu/emanwiki/EMAN2/e2tomo_p22:
        'Always check --autoclipxy for non-square micrographs'."""
        ih = ImageHandler()
        x, y, _, _ = ih.getDimensions(self.inTsSet.getFirstItem().getFirstItem().getFileName())
        return True if x != y else False

    def getOutTsNonInterpFName(self, tsId):
        return join(self.getTsDir(), tsId + '.mrc')

    def getOutTomoFName(self, tsId):
        return join(self.getTomogramsDir(), tsId + '.mrc')



