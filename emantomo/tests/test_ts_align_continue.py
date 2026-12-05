# **************************************************************************
# *
# * EMAN tilt-series alignment and reconstruction: Continue processes again
# * the tilt series that failed, and leaves alone the ones published.
# *
# **************************************************************************

import os
import tempfile
import unittest
from unittest import mock

from emantomo.protocols import protocol_ts_align_and_tomo_rec as module
from emantomo.protocols.protocol_ts_align_and_tomo_rec import EmanProtTsAlignTomoRec, TS_STEPS


class _Value:
    def __init__(self, value):
        self._value = value

    def get(self):
        return self._value


class _Harness:
    _stepResultPath = EmanProtTsAlignTomoRec._stepResultPath
    _stepResultFile = EmanProtTsAlignTomoRec._stepResultFile
    _doneTsIds = EmanProtTsAlignTomoRec._doneTsIds
    _prepareFailedForRetry = EmanProtTsAlignTomoRec._prepareFailedForRetry

    def __init__(self, root, published):
        self._root = root
        self.mdDict = {'TS_01': None, 'TS_02': None}
        self.doAlignment = _Value(True)
        self.doRec = _Value(True)
        self._published = published
        self.deleteOutput = mock.Mock()

    def _getExtraPath(self, *paths):
        return os.path.join(self._root, 'extra', *paths)

    def _getPublishedTsIds(self, outputName):
        return set(self._published.get(outputName, ()))


class TestContinueProcessesAgainWhatFailed(unittest.TestCase):
    def test_OnlyTheStepsOfTheFailedTiltSeriesRunAgain(self):
        with tempfile.TemporaryDirectory() as tmp:
            # TS_01 is in both outputs; TS_02 only got its aligned tilt series
            prot = _Harness(tmp, {module.outputObjects.tiltSeries.name: ['TS_01', 'TS_02'],
                                  module.outputObjects.tomograms.name: ['TS_01']})
            markers = {}
            for tsId in prot.mdDict:
                for kind in TS_STEPS:
                    markers['%s_%s' % (kind, tsId)] = prot._stepResultFile('%s_%s' % (kind, tsId))
            markers['close'] = prot._stepResultFile('close')
            failedOutput = object()
            setattr(prot, module.OUTPUT_TS_FAILED_NAME, failedOutput)

            prot._prepareFailedForRetry()

            remaining = {name for name, path in markers.items() if os.path.exists(path)}

        self.assertEqual({'%s_TS_01' % kind for kind in TS_STEPS}, remaining,
                         "TS_02 is not in every output: its steps, and the closing one, run again.")
        prot.deleteOutput.assert_called_once_with(failedOutput)

    def test_AStepReturnsItsResultFile(self):
        calls = []

        @module._withStepResult('eman')
        def emanStep(self, tsId):
            calls.append(tsId)

        with tempfile.TemporaryDirectory() as tmp:
            prot = _Harness(tmp, {})
            result = emanStep(prot, 'TS_07')

            self.assertEqual(['TS_07'], calls)
            self.assertTrue(os.path.exists(result))
            self.assertTrue(result.endswith('eman_TS_07.TXT'))


if __name__ == '__main__':
    unittest.main()
