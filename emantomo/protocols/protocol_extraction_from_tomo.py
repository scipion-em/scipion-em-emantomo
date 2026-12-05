# **************************************************************************
# *
# * Authors:    Scipion Team (scipion@cnb.csic.es)
# *
# *  BCU, Centro Nacional de Biotecnologia, CSIC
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
import copy
import enum
import glob
import json
import logging
import typing
from os.path import abspath, join, basename, exists
from typing import Tuple
import numpy as np
from emantomo import Plugin
from emantomo.constants import PROC_NORMALIZE
from emantomo.objects import EmanHdf5Handler
from pwem.objects import Transform
from pyworkflow import utils as pwutils
import pyworkflow.protocol.params as params
from pyworkflow.object import Set
from pyworkflow.protocol import STEPS_PARALLEL
from pyworkflow.utils import Message, yellowStr, cyanStr, redStr
from pyworkflow.utils.path import moveFile, cleanPath, cleanPattern, makePath
from pwem.protocols import EMProtocol
from pyworkflow.utils.retry_streaming import retry_on_sqlite_lock
from tomo.constants import BOTTOM_LEFT_CORNER, TR_SCIPION, SCIPION
from tomo.protocols import ProtTomoBase
from tomo.objects import SetOfCoordinates3D, SetOfSubTomograms, SubTomogram, TomoAcquisition, Coordinate3D, Tomogram

logger = logging.getLogger(__name__)

SAME_AS_PICKING = 0
OTHER = 1


class OutputExtraction(enum.Enum):
    subtomograms = SetOfSubTomograms


class EmanProtTomoExtraction(EMProtocol, ProtTomoBase):
    """ Extraction for Tomo. Uses EMAN2 e2spt_boxer_old.py."""
    _label = 'Subtomograms extraction from tomogram'
    _possibleOutputs = OutputExtraction
    stepsExecutionMode = STEPS_PARALLEL
    OUTPUT_PREFIX = _possibleOutputs.subtomograms.name

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.tomosDict = None
        self.scaleFactor = None

    # --------------------------- DEFINE param functions ----------------------
    def _defineParams(self, form):
        form.addSection(label=Message.LABEL_INPUT)
        form.addParam('inputCoordinates', params.PointerParam, label="Coordinates/Subtomograms", important=True,
                      pointerClass=[SetOfCoordinates3D, SetOfSubTomograms],
                      help='Choose coordinates or subtomograms derived from 3d coordinates.')

        form.addParam('tomoSource', params.EnumParam,
                      choices=['same as picking', 'other'],
                      default=0,
                      display=params.EnumParam.DISPLAY_HLIST,
                      label='Tomogram source',
                      help='By default the subtomograms will be extracted '
                           'from the tomogram used in the picking '
                           'step ( _same as picking_ option ). \n'
                           'If you select _other_ option, you must provide '
                           'a different tomogram to extract from. \n'
                           '*Note*: In the _other_ case, ensure that provided '
                           'tomogram and coordinates are related ')

        form.addParam('inputTomograms', params.PointerParam,
                      pointerClass='SetOfTomograms',
                      condition='tomoSource != %s' % SAME_AS_PICKING,
                      label='Input tomogram',
                      help='Select the tomogram from which to extract.')

        form.addParam('boxSize', params.FloatParam,
                      label='Box size',
                      help='The subtomograms are extracted as a cubic box of this size. '
                           'The wizard will select the box size considering the sampling rate ratio between the '
                           'introduced coordinates and the tomograms that will br used for the extraction.')

        form.addSection(label='Preprocess')
        form.addParam('doInvert', params.BooleanParam, default=True,
                      label='Invert contrast?',
                      help='Invert the contrast if your tomogram is black '
                           'over a white background.  Xmipp, Spider, Relion '
                           'and Eman require white particles over a black '
                           'background. Frealign (up to v9.07) requires black '
                           'particles over a white background')

        form.addParam('doNormalize', params.BooleanParam, default=True,
                      label='Normalize subtomogram?',
                      help='Normalization processor applied to subtomograms before extraction.')

        form.addParam('normproc', params.EnumParam,
                      choices=['normalize', 'normalize.edgemean'],
                      label='Normalize method',
                      condition='doNormalize',
                      default=PROC_NORMALIZE,
                      display=params.EnumParam.DISPLAY_COMBO,
                      help='Use normalize.edgemean if the particles have a clear solvent background '
                           '(i.e., they are not part of a larger complex or embeded in a membrane)')
        form.addParallelSection(threads=1, mpi=0)

    # --------------------------- INSERT steps functions ----------------------

    def _insertAllSteps(self):
        self._initialize()
        closeSetStepDeps = []
        for tsId in self.tomosDict.keys():
            pId = self._insertFunctionStep(self.writeSetOfCoordinates3D, tsId,
                                           prerequisites=[],
                                           needsGPU=False)
            pId = self._insertFunctionStep(self.extractParticles, tsId,
                                           prerequisites=pId,
                                           needsGPU=False)
            pId = self._insertFunctionStep(self.convertOutput, tsId,
                                           prerequisites=pId,
                                           needsGPU=False)
            pId = self._insertFunctionStep(self.createOutputStep, tsId,
                                           prerequisites=pId,
                                           needsGPU=False)
            closeSetStepDeps.append(pId)
        self._insertFunctionStep(self.closeOutputSet,
                                 prerequisites=closeSetStepDeps,
                                 needsGPU=False)

    # --------------------------- STEPS functions -----------------------------
    def _initialize(self):
        matchingTsIds, nonMatchingTsIds = self._getMatchingTsIds()
        if len(nonMatchingTsIds) > 0:
            logger.warning(yellowStr(f'Some tsIds do not match: {nonMatchingTsIds}'))
        self.tomosDict = {tsId: tomo.clone() for tomo in self.getInputTomograms()
                          if (tsId := tomo.getTsId()) in matchingTsIds}
        inCoords = self._getSetOfCoordinates()
        # Calculate the scale factor
        firstTomo = self.getInputTomograms().getFirstItem()
        samplingRateInput = inCoords.getSamplingRate()
        samplingRateTomo = firstTomo.getSamplingRate()
        self.scaleFactor = samplingRateInput / samplingRateTomo

    def _runTsStep(self, tsId: str, what: str, func) -> None:
        """ Run func(tsId), unless tsId already failed in this execution. One tomogram failing must not take the whole
        run down: it is logged and its next steps skip it. """
        failedTsIds = self.__dict__.setdefault('_failedTsIds', set())
        if tsId in failedTsIds:
            return
        try:
            func(tsId)
        except Exception as e:
            failedTsIds.add(tsId)
            logger.error(redStr(f'tsId = {tsId} - {what} failed: {e}'), exc_info=e)

    def writeSetOfCoordinates3D(self, tsId: str):
        self._runTsStep(tsId, 'writing the coordinates', self._writeSetOfCoordinates3D)

    def extractParticles(self, tsId: str):
        self._runTsStep(tsId, 'extracting the particles', self._extractParticles)

    def convertOutput(self, tsId: str):
        self._runTsStep(tsId, 'unstacking the particles', self._convertOutput)

    def createOutputStep(self, tsId: str):
        self._runTsStep(tsId, 'registering the particles', self._createOutput)

    def _writeSetOfCoordinates3D(self, tsId: str):
        logger.info(cyanStr(f"tsId = {tsId} - Writing the coordinates of tomogram into EMAN format..."))
        inputSet = self._getSetOfCoordinates()
        tomo = self.tomosDict[tsId]

        # Calculate ratio/factor
        samplingRateCoord = inputSet.getSamplingRate()
        samplingRateTomo = self.getInputTomograms().getFirstItem().getSamplingRate()
        scale = samplingRateCoord / samplingRateTomo

        # One line per item, in the order the output step matches them with what EMAN boxes
        with open(self._getCoordsFile(tsId), "w") as emanCoordFile:
            for item in self._iterInputItems(tomo):
                coord3D = self._getCoordinateFromItem(item)
                xScaled = coord3D.getX(BOTTOM_LEFT_CORNER) * scale
                yScaled = coord3D.getY(BOTTOM_LEFT_CORNER) * scale
                zScaled = coord3D.getZ(BOTTOM_LEFT_CORNER) * scale
                emanCoordFile.write(f"{xScaled:.3f}\t{yScaled:.3f}\t{zScaled:.3f}\n")

    def _extractParticles(self, tsId: str):
        logger.info(cyanStr(f"tsId = {tsId} - Extracting the particles from tomogram..."))
        tomo = self.tomosDict[tsId]
        args = '%s ' % abspath(tomo.getFileName())
        # Its own folder, as EMAN numbers a new one in each run (e.g. of other tomograms extracted at the same time)
        boxerDir = f'sptboxer_{tsId}'
        cleanPattern(self._getExtraPath(boxerDir + '_*'))  # Left by a previous execution of this step
        args += "--coords %s --boxsize %i --path %s" % (f'{tsId}.coords', self.boxSize.get(), boxerDir)
        if self.doInvert:
            args += ' --invert'
        if self.doNormalize:
            args += ' --normproc %s' % self.getEnumText('normproc')
        # args += ' --cshrink %i' % (samplingRateTomo / samplingRateCoord)

        program = Plugin.getProgram('e2spt_boxer_old.py')
        self.runJob(program, args, cwd=self._getExtraPath())
        moveFile(self._getExtraPath(join(f'{boxerDir}_01', 'basename.hdf')),
                 self._getExtraPath(f'{tsId}.hdf'))
        cleanPath(self._getExtraPath(f'{boxerDir}_01'))

    def _convertOutput(self, tsId: str):
        logger.info(cyanStr(f"tsId = {tsId} - Unstacking the particles extracted from tomogram..."))
        resultsDir = self._getUnstackedResultsDir(tsId)
        makePath(resultsDir)
        coordsFile = self._getCoordsFile(tsId)
        if exists(coordsFile):  # Not moved yet by a previous execution of this step
            moveFile(coordsFile, join(resultsDir, basename(coordsFile)))
        hdfFile = self._getOutHdfCoordsStack(tsId)
        if not exists(hdfFile):  # Unstacked and removed by a previous execution of this step
            return
        program = Plugin.getProgram('e2proc3d.py')
        args = ' --unstacking'
        args += ' %s' % hdfFile
        args += ' %s' % join(resultsDir, pwutils.replaceBaseExt(hdfFile, 'mrc'))
        args += ' --apix %.3f' % self.getOutputSamplingRate()
        self.runJob(program, args)
        # EMAN skips the empty boxes: where each box comes from is kept, to match the particles with their items
        with open(self._getBoxedCoordsFile(tsId), 'w') as f:
            json.dump(EmanHdf5Handler(hdfFile).get3dCoordsFrom3dStack(), f)
        cleanPattern(hdfFile)

    def _createOutput(self, tsId: str):
        logger.info(cyanStr(f"tsId = {tsId} - Registering the results..."))
        tomo = self.tomosDict[tsId]
        self._registerOutput(tomo)

    @retry_on_sqlite_lock(log=logger)
    def _registerOutput(self, tomo: Tomogram):
        with self._lock:
            outSubtomos = getattr(self, self._possibleOutputs.subtomograms.name, None)
            if outSubtomos and tomo.getFileName() in outSubtomos.getUniqueValues('_volName'):
                # Registered by a previous execution of this step, e.g. before a Continue
                logger.info(cyanStr(f'tsId = {tomo.getTsId()} - already in the output, skipping.'))
                return
            outSubtomos = self._createOutputSet()
            items = [item.clone() for item in self._iterInputItems(tomo)]
            self.readSetOfSubTomograms(tomo, outSubtomos, items, self.scaleFactor)
            outSubtomos.write()
            self._store(outSubtomos)

    def closeOutputSet(self):
        self._closeOutputSet()
        outSubtomos = getattr(self, self._possibleOutputs.subtomograms.name, None)
        if not outSubtomos or outSubtomos.getSize() == 0:
            raise Exception("No particles were extracted!")

    # --------------------------- INFO functions --------------------------------
    def _methods(self):
        methodsMsgs = []
        if self.getOutputsSize() >= 1:
            msg = ("A total of %s subtomograms of size %s were extracted"
                   % (str(self._getSetOfCoordinates().getSize()), self.boxSize.get()))
            if self._tomosOther():
                msg += (" from another set of tomograms: %s"
                        % self.getObjectTag('inputTomogram'))
            msg += " using coordinates from %s" % self.getObjectTag('inputCoordinates')
            msg += self.methodsVar.get('')
            methodsMsgs.append(msg)
        else:
            methodsMsgs.append("Set of Subtomograms not ready yet")
        if self.doInvert:
            methodsMsgs.append("Inverted contrast on images.")
        if self.doNormalize:
            methodsMsgs.append("Particles were normalised. Using normalization method %s"
                               % self.getEnumText('normproc'))
        return methodsMsgs

    def _summary(self):
        summary = ["Tomogram source: *%s*" % self.getEnumText("tomoSource")]
        if self.getOutputsSize() >= 1:
            summary.append("Particle box size: *%s*" % self.boxSize.get())
            summary.append("Subtomogram extracted: *%s*" % self._getSetOfCoordinates().getSize())
        else:
            summary.append("Output subtomograms not ready yet.")
        if self.doInvert:
            summary.append('*Contrast was inverted.*')
        return summary

    def _validate(self):
        errors = []
        matches, _ = self._getMatchingTsIds()
        if len(matches) == 0:
            errors.append("Cannot relate coordinates tsIds and new tomograms tsIds.")
        return errors

    # --------------------------- UTILS functions ----------------------------------
    def _getSetOfCoordinates(self):
        if self._isInputASetOfSubtomograms():
            return self.inputCoordinates.get().getCoordinates3D()
        else:
            return self.inputCoordinates.get()

    def getInputTomograms(self):
        """ Return the tomogram associated to the 'SetOfCoordinates3D' or 'Other' tomograms. """
        if self.tomoSource.get() == SAME_AS_PICKING:
            return self._getSetOfCoordinates().getPrecedents()
        else:
            return self.inputTomograms.get()

    def _isInputASetOfSubtomograms(self):
        """ returns true if the input is a set of subtomograms"""
        return isinstance(self.inputCoordinates.get(), SetOfSubTomograms)

    def _tomosOther(self) -> bool:
        """ Return True if other tomograms are used for extract. """
        return self.tomoSource.get() == OTHER

    def _getMatchingTsIds(self) -> Tuple[typing.Set, typing.Set]:
        tomograms = self.getInputTomograms()
        tomoIds = tomograms.getTSIds()
        coords = self._getSetOfCoordinates()
        coordsTomoIds = coords.getTSIds()
        matches = set(tomoIds) & set(coordsTomoIds)
        notMatches = set(tomoIds) ^ set(coordsTomoIds)
        return matches, notMatches

    @staticmethod
    def _getCoordinateFromItem(item) -> Coordinate3D:
        """ Returns the coordinate 3d either because the item is the Coordinate or is a subtomogram"""
        if isinstance(item, Coordinate3D):
            return item
        else:
            return item.getCoordinate3D()

    @staticmethod
    def _getMatrixFromItem(item):
        """ Returns the matrix of the subtomograms otherwise the matrix of the coordinate"""
        if isinstance(item, Coordinate3D):
            return item.getMatrix()
        else:
            return item.getTransform().getMatrix()

    def readSetOfSubTomograms(self,
                              tomo: Tomogram,
                              outputSubTomogramsSet: SetOfSubTomograms,
                              inputSet: list,
                              scaleFactor: int):
        """
        Populates the set of subtomograms

        :param tomo: Tomogram
        :param outputSubTomogramsSet: output set of subtomograms
        :param inputSet: Subtomograms or 3D coordinates set
        :param scaleFactor: factor between the inputSet and the tomogram
        """
        tsId = tomo.getTsId()
        logger.info(cyanStr('Registering the subtomograms from tomogram %s' % tsId))
        # Numbered by EMAN with leading zeros: sorted, they are in the order of the boxes
        subtomoFileList = sorted(glob.glob(join(self._getUnstackedResultsDir(tsId), '*.mrc')))
        for subtomoFile, idx in self._matchBoxesWithItems(tsId, len(subtomoFileList)):
            # logger.info("Registering subtomogram %s - %s" % (counter, subtomoFile))
            subtomogram = SubTomogram()
            transform = Transform()
            subtomogram.setLocation(subtomoFileList[subtomoFile])
            currentItem = inputSet[idx]
            coord = self._getCoordinateFromItem(currentItem)

            #########################################################################################
            # EMAN work with the coordinates as integers, so we round them and add the decimal part
            # as shifts to the transformation matrix, so all the information is preserved
            origX = coord.getX(SCIPION)
            origY = coord.getY(SCIPION)
            origZ = coord.getZ(SCIPION)
            roundCoordX = round(origX)
            roundCoordY = round(origY)
            roundCoordZ = round(origZ)
            coord.setX(roundCoordX, SCIPION)
            coord.setY(roundCoordY, SCIPION)
            coord.setZ(roundCoordZ, SCIPION)
            subtomogram.setCoordinate3D(coord)
            trMatrix = copy.copy(self._getMatrixFromItem(currentItem))
            shifts = np.array([trMatrix[0, 3], trMatrix[1, 3], trMatrix[2, 3]])
            scaledShifts = scaleFactor * shifts
            trMatrix[0, 3] = scaledShifts[0] + roundCoordX - origX
            trMatrix[1, 3] = scaledShifts[1] + roundCoordY - origY
            trMatrix[2, 3] = scaledShifts[2] + roundCoordZ - origZ
            #########################################################################################

            # transform.setMatrix(scaleTrMatrixShifts(trMatrix, scaleFactor))
            transform.setMatrix(trMatrix)
            subtomogram.setTransform(transform, convention=TR_SCIPION)
            subtomogram.setVolName(tomo.getFileName())
            outputSubTomogramsSet.append(subtomogram)

    def _iterInputItems(self, tomo: Tomogram):
        """ The items to extract from tomo: the subtomograms of the input set, or the coordinates. """
        if self._isInputASetOfSubtomograms():
            return self.inputCoordinates.get().iterSubtomos(volume=tomo)
        return self._getSetOfCoordinates().iterCoordinates(volume=tomo)

    def _matchBoxesWithItems(self, tsId: str, nBoxes: int) -> typing.List[Tuple[int, int]]:
        """ [(position of the box in the stack, index of its item)]. EMAN boxes the coordinates file in order, but
        skips the boxes it finds empty: each box is matched with its line by the coordinates EMAN stored with it. """
        boxedFile = self._getBoxedCoordsFile(tsId)
        if not exists(boxedFile):  # Converted before they were kept
            logger.warning(yellowStr(f'tsId = {tsId} - the boxes are matched with the coordinates by position.'))
            return [(position, position) for position in range(nBoxes)]
        with open(boxedFile) as f:
            boxed = [tuple(int(round(v)) for v in coords) for coords in json.load(f)]
        with open(join(self._getUnstackedResultsDir(tsId), basename(self._getCoordsFile(tsId)))) as f:
            written = [tuple(int(round(float(v))) for v in line.split()[:3]) for line in f]
        matches, line = [], 0
        for position, coords in enumerate(boxed):
            while line < len(written) and written[line] != coords:
                line += 1
            if line == len(written):
                logger.warning(yellowStr(f'tsId = {tsId} - no coordinate found for the box {position}.'))
                break
            matches.append((position, line))
            line += 1
        return matches

    def _getBoxedCoordsFile(self, tsId: str) -> str:
        return join(self._getUnstackedResultsDir(tsId), f'{tsId}_boxed_coords.json')

    def getOutputSamplingRate(self) -> float:
        return self.getInputTomograms().getSamplingRate()

    def _getCoordsFile(self, tsId: str) -> str:
        return self._getExtraPath(f'{tsId}.coords')

    def _getOutHdfCoordsStack(self, tsId) -> str:
        return self._getExtraPath(f'{tsId}.hdf')

    def _createOutputSet(self) -> SetOfSubTomograms:
        outSubtomos = getattr(self, self._possibleOutputs.subtomograms.name, None)
        if outSubtomos:
            outSubtomos.enableAppend()
        else:
            outSubtomos = self._createSetOfSubTomograms(self._getOutputSuffix(SetOfSubTomograms))
            outSubtomos.setSamplingRate(self.getOutputSamplingRate())
            outSubtomos.setCoordinates3D(self._getSetOfCoordinates())
            acquisition = TomoAcquisition()
            firstTomo = self.getInputTomograms().getFirstItem()
            acquisition.copyInfo(firstTomo.getAcquisition())
            outSubtomos.setAcquisition(acquisition)
            outSubtomos.setStreamState(Set.STREAM_OPEN)
            self._defineOutputs(**{OutputExtraction.subtomograms.name: outSubtomos})
            self._defineSourceRelation(self._getSetOfCoordinates(), outSubtomos)
        return outSubtomos

    def _getUnstackedResultsDir(self, tsId: str) -> str:
        return self._getExtraPath(tsId)
