"""Authentication of the s-phase checkpoint handed from tube.py to tube.py (resume) and to tube_t.py.
The checkpoint records (i) SHA-256 of the inputs it depends on (fold certificate, localexit.json, basins.json, tube.py)
and the run parameters (fold, SIGF, STEPC), (ii) a SHA-256 of its own numerical payload in a canonical form, and
(iii) whether it was written at a SWITCH (only such a checkpoint may start the time phase). A stale, foreign or edited
checkpoint is refused. (The payload hash detects edits and corruption, not a deliberate forgery that recomputes it.)"""
import hashlib, json
def file_sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()
def _canon(x):
    if hasattr(x, 'tolist'): x = x.tolist()
    if isinstance(x, (list, tuple)): return [_canon(t) for t in x]
    if isinstance(x, float): return repr(x)
    return x
def payload_sha(st):
    keys = ['k', 'nref', 'r', 'maxr', 'nodes', 'Zn', 'Dn', 'Tf']
    blob = json.dumps({key: _canon(st[key]) for key in keys}, sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest()
def inputs(paths, params):
    return dict(files={p.split('/')[-1]: file_sha(p) for p in paths}, params=params)
def seal(st, auth, switched):
    st = dict(st); st['auth'] = auth; st['switched'] = bool(switched); st['payload_sha'] = payload_sha(st); return st
def check(st, auth, need_switch=False, compare_params=True):
    assert 'payload_sha' in st and st['payload_sha'] == payload_sha(st), 'GUARD: checkpoint payload does not match its hash (edited or corrupted)'
    assert st['auth']['files'] == auth['files'], 'GUARD: checkpoint was written from different inputs (fold certificate, localexit, basins or tube.py)'
    if compare_params:
        assert st['auth']['params'] == auth['params'], 'GUARD: checkpoint was written with different parameters (fold, SIGF, STEPC)'
    if need_switch:
        assert st.get('switched') is True, 'GUARD: checkpoint was not written at a SWITCH to the time phase'


def dump(st, path):
    """write a checkpoint as JSON (floats keep their exact binary64 value through repr; arrays become lists)."""
    json.dump({k: _canon_out(v) for k, v in st.items()}, open(path + '.tmp', 'w'))
    import os; os.replace(path + '.tmp', path)


def _canon_out(x):
    if hasattr(x, 'tolist'): x = x.tolist()
    if isinstance(x, (list, tuple)): return [_canon_out(t) for t in x]
    return x


def load(path):
    """read a JSON checkpoint; Zn and Dn entries back to numpy arrays (payload hash is unchanged: _canon is list-based)."""
    import numpy as np
    st = json.load(open(path))
    for key in ('Zn', 'Dn'):
        if key in st: st[key] = [np.array(z, dtype=float) for z in st[key]]
    return st
