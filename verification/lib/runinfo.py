"""Small helpers shared by the checks: timing, peak memory, a uniform final line."""
import resource, time, json, sys
T0 = time.time()


def peak_mb():
    """peak resident memory of this process or of any finished child process it waited for (subprocess steps)"""
    return max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) / 1024


def log(*a):
    print('[%6.1fs %6.0fMB]' % (time.time() - T0, peak_mb()), *a, flush=True)


def finish(ok, **info):
    """print the machine-readable last line read by verify_all.py and exit 0/1."""
    info.update(seconds=round(time.time() - T0, 1), peak_mb=round(peak_mb()))
    print('RESULT ' + ('OK' if ok else 'FAIL') + ' ' + json.dumps(info, sort_keys=True), flush=True)
    sys.exit(0 if ok else 1)
