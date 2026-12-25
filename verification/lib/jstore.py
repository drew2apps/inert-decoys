"""JSON storage for polynomial dictionaries (exponent tuple -> integer) and simple containers, used instead of pickle.
Tuples used as dictionary keys are written as comma-separated strings; everything else is plain JSON."""
import json


def _enc(x):
    if isinstance(x, dict):
        if x and all(isinstance(k, tuple) for k in x):
            return {'__polydict__': [[list(k), str(v)] for k, v in x.items()]}
        return {str(k): _enc(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_enc(v) for v in x]
    if isinstance(x, int) and abs(x) > 2 ** 53:
        return {'__int__': str(x)}
    return x


def _dec(x):
    if isinstance(x, dict):
        if '__polydict__' in x:
            return {tuple(k): int(v) for k, v in x['__polydict__']}
        if '__int__' in x:
            return int(x['__int__'])
        return {k: _dec(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_dec(v) for v in x]
    return x


def dump(obj, path):
    with open(path, 'w') as f:
        json.dump(_enc(obj), f, separators=(',', ':'))


def load(path):
    with open(path) as f:
        return _dec(json.load(f))
