"""Atomic, observational checkpoints at safe boundaries in yarn's decoder.

Checkpoint arrays contain accepted predictions plus pending/uncertified shots.
They are not completed Monte Carlo batches and must not be pooled as results.
No decoder settings, random seeds, or stopping criteria are changed.
"""
from __future__ import annotations
import inspect
import json
import os
from pathlib import Path
import sys
import threading
import time
from collections import Counter
from datetime import datetime, timezone

import numpy as np


class DecoderCheckpoints:
    def __init__(self, interval=30):
        from telescoping_decoder import TelescopingDecoder
        self.code = TelescopingDecoder.decode.__code__
        source, first = inspect.getsourcelines(TelescopingDecoder.decode)
        anchors = ('for name, getter, code in', 'remaining = remaining[~acc]',
                   'for r in pool.imap_unordered', 'remaining = np.array(',
                   'n_license = sum(')
        self.safe_lines = {first+i for i, line in enumerate(source)
                           if line.strip().startswith(anchors)}
        self.force_lines = {first+i for i, line in enumerate(source)
                            if line.strip().startswith(('remaining = remaining[~acc]',
                                                        'remaining = np.array(', 'n_license = sum('))}
        if len(self.safe_lines) < 5:
            raise RuntimeError('Unsupported decoder source: safe checkpoint boundaries not found')
        self.interval = interval
        self.last = {}
        self.previous = None

    def save(self, frame, complete=False, force=False):
        f = frame.f_back
        while f and f.f_code.co_name != 'run_point_T':
            f = f.f_back
        if f is None:
            return
        context, state = f.f_locals, frame.f_locals
        if any(k not in state for k in ('stage', 'obs_pred', 'syndromes', 'true_obs', 'shot_ids')):
            return
        if state['true_obs'] is None:
            return
        i = context['i']
        tag = (f"{context['label']}_{context['code_name'].strip('[]').replace(',', '-')}_"
               f"p{context['nm'].p2}_r{context['rounds']}_s{context['seed0']}_c{i}")
        now = time.monotonic()
        if not (force or complete) and now-self.last.get(tag, -float('inf')) < self.interval:
            return
        directory = Path(context['out']).parent / 'checkpoints'
        directory.mkdir(parents=True, exist_ok=True)
        # Executed by the decoding thread at an iteration boundary: accepted
        # stage codes and predictions have both been assigned before this copy.
        stage = state['stage'].copy()
        pred = state['obs_pred'].copy()
        truth = state['true_obs']
        accepted = stage != 0
        accepted_failures = int(np.any(pred[accepted] != truth[accepted], axis=1).sum())
        path = directory / f'{tag}.npz'
        tmp = path.with_suffix('.npz.tmp')
        with tmp.open('wb') as fh:
            np.savez_compressed(fh, det=state['syndromes'], obs=truth,
                                shot_index=state['shot_ids'], stage=stage, obs_pred=pred,
                                batch_complete=np.array(complete))
            fh.flush()
            os.fsync(fh.fileno())
        tmp.replace(path)
        summary = dict(updated_utc=datetime.now(timezone.utc).isoformat(),
                       code=context['code_name'], label=context['label'], p=context['nm'].p2,
                       rounds=context['rounds'], seed0=context['seed0'], chunk_index=i,
                       batch_shots=len(stage), accepted=int(accepted.sum()),
                       accepted_failures=accepted_failures, pending_or_uncertified=int((~accepted).sum()),
                       batch_complete=complete, stage_counts=dict(Counter(map(int, stage))),
                       completed_shots_before_batch=context['shots'],
                       checkpoint_interval_s=self.interval,
                       diagnostics=state.get('diagnostics', {}))
        meta = path.with_suffix('.json')
        tmp_meta = meta.with_suffix('.json.tmp')
        with tmp_meta.open('w') as fh:
            json.dump(summary, fh, indent=2)
            fh.write('\n'); fh.flush(); os.fsync(fh.fileno())
        tmp_meta.replace(meta)
        self.last[tag] = now

    def trace(self, frame, event, arg):
        if frame.f_code is not self.code:
            return None
        if event == 'line' and frame.f_lineno in self.safe_lines:
            self.save(frame, force=frame.f_lineno in self.force_lines)
        elif event == 'return' and arg is not None:
            self.save(frame, complete=True)
        return self.trace

    def install(self, live=False):
        self.previous = sys.gettrace()
        if self.previous is not None:
            raise RuntimeError('Refusing to replace an existing Python trace hook')
        sys.settrace(self.trace)
        if live:
            frame = sys._current_frames()[threading.main_thread().ident]
            found = False
            while frame:
                if frame.f_code is self.code:
                    frame.f_trace = self.trace
                    # A blocked pool iterator is a safe boundary too.
                    if frame.f_lineno in self.safe_lines:
                        self.save(frame, force=True)
                    found = True
                frame = frame.f_back
            if not found:
                sys.settrace(self.previous)
                raise RuntimeError('No active yarn decode frame found')
        return self

    def close(self):
        sys.settrace(self.previous)


LIVE_CHECKPOINTS = None

def install_live():
    global LIVE_CHECKPOINTS
    LIVE_CHECKPOINTS = DecoderCheckpoints().install(live=True)
