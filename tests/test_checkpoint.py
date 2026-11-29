import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from naqec.checkpoint import DecoderCheckpoints


class CheckpointTests(unittest.TestCase):
    def test_partial_and_complete_snapshot(self):
        with tempfile.TemporaryDirectory() as directory:
            context = dict(out=Path(directory)/'results.jsonl', i=0, label='paper',
                           code_name='[[3,1,1]]', nm=SimpleNamespace(p2=.01),
                           rounds=2, seed0=7, shots=0)
            parent = SimpleNamespace(f_code=SimpleNamespace(co_name='run_point_T'),
                                     f_locals=context, f_back=None)
            state = dict(stage=np.array([1, 0, 4], dtype=np.int8),
                         obs_pred=np.array([[1], [0], [0]], dtype=np.uint8),
                         true_obs=np.array([[1], [1], [1]], dtype=np.uint8),
                         syndromes=np.array([[0,1], [1,1], [1,0]], dtype=np.uint8),
                         shot_ids=np.array([0,1,2], dtype=np.uint64), diagnostics={})
            frame=SimpleNamespace(f_back=parent, f_locals=state)
            checkpoints=DecoderCheckpoints.__new__(DecoderCheckpoints)
            checkpoints.interval=30; checkpoints.last={}
            checkpoints.save(frame)
            path=next((Path(directory)/'checkpoints').glob('*.npz'))
            summary=json.loads(path.with_suffix('.json').read_text())
            self.assertEqual(summary['accepted'],2)
            self.assertEqual(summary['accepted_failures'],1)
            self.assertEqual(summary['pending_or_uncertified'],1)
            self.assertFalse(summary['batch_complete'])
            with np.load(path,allow_pickle=False) as saved:
                for k,v in [('stage','stage'),('obs_pred','obs_pred'),('obs','true_obs'),
                            ('det','syndromes'),('shot_index','shot_ids')]:
                    np.testing.assert_array_equal(saved[k],state[v])
            # Throttle partial writes, but always flush the final return.
            state['stage'][1]=2
            checkpoints.save(frame)
            self.assertEqual(json.loads(path.with_suffix('.json').read_text())['accepted'],2)
            checkpoints.save(frame,complete=True)
            summary=json.loads(path.with_suffix('.json').read_text())
            self.assertEqual(summary['accepted'],3)
            self.assertTrue(summary['batch_complete'])
            self.assertFalse(list(path.parent.glob('*.tmp')))


if __name__=='__main__':
    unittest.main()
