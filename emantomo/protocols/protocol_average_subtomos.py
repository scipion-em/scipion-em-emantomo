# coding=utf-8
# **************************************************************************
# *
# * Authors:     David Herreros  (dherreros@cnb.csic.es) [1]
# *              Scipion Team (scipion@cnb.csic.es) [1]
# *
# * [1] Centro Nacional de Biotecnología (CSIC), Madrid, Spain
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
import enum
import os
import shutil
from collections import Counter
from os.path import join, basename, abspath, exists, splitext
from pyworkflow.protocol import PointerParam, FloatParam, StringParam, BooleanParam, LEVEL_ADVANCED
from pyworkflow.utils import Message, makePath, replaceExt, createLink, removeBaseExt, getExt
from .protocol_base import ProtEmantomoBase
from ..constants import SPT_00_DIR, INPUT_PTCLS_LST, THREED_01, SYMMETRY_HELP_MSG, SUBTOMOGRAMS_DIR
from ..convert import writeSetOfSubTomograms, refinement2Json
from ..convert.lstConvert import EmanLstWriter
import emantomo
from tomo.objects import AverageSubTomogram
from ..objects import EmanParticle, EmanSetOfParticles


class OutputsAverageSubtomos(enum.Enum):
    averageSubTomos = AverageSubTomogram


class EmanProtSubTomoAverage(ProtEmantomoBase):
    """
    This protocol wraps *e2spt_average.py* EMAN2 program.
    Computes the average a selected subset of a SetOfSubtomograms in the predetermined orientation
    """

    _label = 'average subtomograms'
    _possibleOutputs = OutputsAverageSubtomos

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.projectPath = None
        self.volumeFileHdf = None
        self.halfEvenFileHdf = None
        self.halfOddFileHdf = None
        self.hdfSubtomosDir = None

    # --------------- DEFINE param functions ---------------
    def _defineParams(self, form):
        form.addSection(label=Message.LABEL_INPUT)
        form.addParam('inputSetOfSubTomogram', PointerParam,
                      pointerClass='SetOfSubTomograms',
                      important=True,
                      strict=True,
                      label='Input SubTomograms',
                      help='Select the set of subtomograms to perform the reconstruction.')
        form.addParam('symmetry', StringParam,
                      label='Symmetry',
                      default='c1',
                      allowsNull=False,
                      help=SYMMETRY_HELP_MSG)
        form.addParam('msWedge', FloatParam,
                      default=3,
                      label="Missing wedge threshold",
                      expertLevel=LEVEL_ADVANCED,
                      help="Threshold for identifying missing data in Fourier"
                           " space in terms of standard deviation of each Fourier"
                           " shell. Default 3.0. If set to 0.0, missing wedge correction"
                           " will be skipped")
        form.addParam('skipPostProc', BooleanParam,
                      default=True,
                      label='Skip post process steps (fsc, mask and filters)',
                      expertLevel=LEVEL_ADVANCED)
        form.addParam('keepHdfFile', BooleanParam,
                      default=False,
                      label='Keep hdf files?',
                      expertLevel=LEVEL_ADVANCED,
                      help='If set to Yes, the generated files will be saved in both HDF and MRC formats. They are '
                           'generated in HDF and then converted into MRC. The HDF files are deleted by default to '
                           'save storage.')
        self._addBinThreads(form)

    # --------------- INSERT steps functions ----------------

    def _insertAllSteps(self):
        self._initialize()
        self._insertFunctionStep(self.convertInputStep)
        self._insertFunctionStep(self.computeAverageStep)
        self._insertFunctionStep(self.converOutputStep)
        self._insertFunctionStep(self.createOutputStep)

    # --------------- STEPS functions -----------------------
    def _initialize(self):
        self.projectPath = self._getExtraPath(SPT_00_DIR)
        self.hdfSubtomosDir = self._getExtraPath(SUBTOMOGRAMS_DIR)
        makePath(*[self.hdfSubtomosDir, self.projectPath])

    def convertInputStep(self):
        inSubtomos = self.inputSetOfSubTomogram.get()
        if type(inSubtomos) is EmanSetOfParticles:
            # If True, the 3D particles HDF stacks will already exist because they have been extracted with EMAN pppt
            hdfStacks = inSubtomos.getUniqueValues(EmanParticle.STACK_3D_HDF)
            [createLink(abspath(hdfStack), self._getExtraPath(SUBTOMOGRAMS_DIR, basename(hdfStack))) for
             hdfStack in hdfStacks]
        else:
            writeSetOfSubTomograms(inSubtomos, self.hdfSubtomosDir)
        refinement2Json(self, inSubtomos)
        # Generate a virtual stack of particle represented by a .lst file, as expected by EMAN
        self._writeInputLst(inSubtomos)

    def computeAverageStep(self):
        symType = self.symmetry.get()
        if symType =='I' or symType =='i':
            symType = 'icos'
        if symType =='0':
            symType = 'oct'

        args = "--keep 1 --wedgesigma=%f --sym %s --threads %i " % (self.msWedge.get(),
                                                                    symType,
                                                                    self.binThreads.get())
        if self.skipPostProc.get():
            args += '--skippostp '
        program = emantomo.Plugin.getProgram('e2spt_average.py')
        self.runJob(program, args, cwd=self._getExtraPath())

    def converOutputStep(self):
        # Also fix the sampling rate as it might be set wrong (the value stored in the hdf header may be referred
        # to the original binning, and it will be also in the header of the resulting mrc file
        sRate = self.inputSetOfSubTomogram.get().getSamplingRate()
        program = emantomo.Plugin.getProgram('e2proc3d.py')
        filesToConvert = [self._getAverageFile(suffix) for suffix in ('', '_even', '_odd')]
        for hdfFile in filesToConvert:
            # A previous execution of this step may have converted it already
            if not exists(replaceExt(hdfFile, 'mrc')):
                args = "%s %s --apix %f" % (hdfFile, replaceExt(hdfFile, "mrc"), sRate)
                self.runJob(program, args)

        # Remove the hdf files and the hdf subtomograms generated in the convert input step, if requested, once
        # everything is converted
        if not self.keepHdfFile.get():
            for hdfFile in filesToConvert:
                if exists(hdfFile):
                    os.remove(hdfFile)
            shutil.rmtree(self.hdfSubtomosDir, ignore_errors=True)

    def createOutputStep(self):
        mrcExt = 'mrc'
        inSubtomos = self.inputSetOfSubTomogram.get()
        volume = AverageSubTomogram()
        volume.setFileName(replaceExt(self._getAverageFile(), mrcExt))
        volume.setHalfMaps([replaceExt(self._getAverageFile('_even'), mrcExt),
                            replaceExt(self._getAverageFile('_odd'), mrcExt)])
        volume.setSamplingRate(inSubtomos.getSamplingRate())
        volume.fixMRCVolume()

        self._defineOutputs(**{OutputsAverageSubtomos.averageSubTomos.name: volume})
        self._defineSourceRelation(inSubtomos, volume)

    # --------------- UTILS functions -------------------------
    def _getAverageFile(self, suffix=''):
        """ HDF file of the average generated by EMAN, or of its halves (suffix _even or _odd). """
        return self._getExtraPath(SPT_00_DIR, THREED_01 + suffix + '.hdf')

    def _writeInputLst(self, inSubtomos):
        """ Write the virtual stack EMAN averages: one line per particle of the set, pointing to its own stack and
        position, in the order of iterSubtomos, which is also the order refinement2Json numbers the alignments with.
        Only the particles of the set are listed, also when their stacks hold more (e.g. for subsets). """
        if isinstance(inSubtomos, EmanSetOfParticles):
            def location(subtomo):  # The 3d HDF stacks are linked as they are
                return subtomo.getIndex(), basename(subtomo.getStack3dHdf())
        elif getExt(inSubtomos.getFirstItem().getFileName()) == '.hdf':
            def location(subtomo):  # Linked by writeSetOfSubTomograms
                index = subtomo.getIndex()
                return (index - 1 if index else 0), removeBaseExt(subtomo.getFileName()).split('__ctf')[0] + '.hdf'
        else:
            # Written by writeSetOfSubTomograms one after another into the stack of their volume, in this order
            positions, counts = {}, Counter()
            for subtomo in inSubtomos.iterItems(orderBy=['_volId', 'id'], direction='ASC'):
                stack = splitext(basename(subtomo.getVolName()))[0] + '.hdf'
                positions[subtomo.getObjId()] = (counts[stack], stack)
                counts[stack] += 1

            def location(subtomo):
                return positions[subtomo.getObjId()]

        lines = []
        for subtomo in inSubtomos.iterSubtomos():
            index, stack = location(subtomo)
            lines.append(f'{index}\t{join(SUBTOMOGRAMS_DIR, stack)}')
        EmanLstWriter.lines2LstFile(lines, self._getExtraPath(SPT_00_DIR, INPUT_PTCLS_LST), extraPad=1 + 1 + 4)

    # --------------- INFO functions -------------------------
    def _summary(self):
        summary = []
        if not hasattr(self, 'averageSubTomos'):
            summary.append("Average not ready yet.")
        else:
            summary.append("Average has been reconstructed.")
        return summary
