#!/usr/bin/env python3
"""Run the verification of the computer-assisted statements of the four papers (STATEMENTS.md) and print a pass/fail table.

  python3 -I verify_all.py --quick --mem-mb 1500   the quick set, with planted controls (about 45 minutes on a shared
                                                    2-core machine; with --mem-mb, at least 1500 is needed)
  python3 -I verify_all.py --full           everything, including the large chart computations (see --list for estimates)
  python3 -I verify_all.py --list           list the items with their time and memory estimates, run nothing
  python3 -I verify_all.py --only ID,ID     run only these items (and their controls)
  python3 -I verify_all.py --help           this text
Options: --no-controls (skip planted controls), --mem-mb N (address-space limit per item, in MB; default none; it caps
         virtual memory, so it must be at least 1500 for the quick set),
         --xbuild (also run the cross-check of builder 1 against builder 2 for every item that supports it).
Each item runs as its own process `python3 -I ...` and must end with a line 'RESULT OK ...' (exit 0).
Each planted control is the same check with one deliberate error and must end with 'RESULT FAIL' (exit 1).
Results are also written to out/results_<mode>.json.
"""
import sys, os, json, time, subprocess, resource
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from items import ITEMS


def run(cmd, mem_mb, timeout):
    def lim():
        if mem_mb:
            b = int(mem_mb) * 2 ** 20
            resource.setrlimit(resource.RLIMIT_AS, (b, b))
    t = time.time()
    import tempfile
    with tempfile.TemporaryFile(mode='w+') as fo:
        pr = subprocess.Popen([sys.executable, '-I'] + cmd, cwd=HERE, stdout=fo, stderr=subprocess.STDOUT, text=True,
                              preexec_fn=lim)
        rc, ru = None, None
        while rc is None:
            pid, status, ru = os.wait4(pr.pid, os.WNOHANG)
            if pid:
                rc = os.waitstatus_to_exitcode(status)
                pr.returncode = rc
                break
            if time.time() - t > timeout:
                pr.kill(); pid, status, ru = os.wait4(pr.pid, 0); rc = -9
                break
            time.sleep(0.2)
        fo.seek(0)
        out = fo.read()
    peak = round(ru.ru_maxrss / 1024) if ru else None
    dt = time.time() - t
    last = [l for l in out.splitlines() if l.startswith('RESULT ')]
    verdict = 'OK' if (last and last[-1].startswith('RESULT OK') and rc == 0) else (
        'FAIL' if (last and last[-1].startswith('RESULT FAIL')) else 'ERROR')
    info = {}
    if last:
        try:
            info = json.loads(last[-1].split(' ', 2)[2])
        except Exception:
            pass
    if peak is not None:
        info['peak_mb'] = max(peak, info.get('peak_mb') or 0)
    return verdict, dt, info, out, rc


KNOWN = {'--quick', '--full', '--list', '--only', '--no-controls', '--mem-mb', '--xbuild', '--help', '-h'}


def main():
    a = sys.argv[1:]
    if '--help' in a or '-h' in a:
        print(__doc__.strip())
        return 0
    bad = [x for i, x in enumerate(a) if x not in KNOWN and not (i > 0 and a[i - 1] in ('--only', '--mem-mb'))]
    if bad:
        print('unknown argument(s): %s   (python3 -I verify_all.py --help)' % ' '.join(bad), file=sys.stderr)
        return 2
    for opt in ('--only', '--mem-mb'):
        if opt in a and (a.index(opt) + 1 >= len(a) or a[a.index(opt) + 1].startswith('--')):
            print('%s needs a value' % opt, file=sys.stderr)
            return 2
    if '--only' in a:
        unknown = set(a[a.index('--only') + 1].split(',')) - {it['id'] for it in ITEMS}
        if unknown:
            print('unknown item id(s): %s   (see --list)' % ', '.join(sorted(unknown)), file=sys.stderr)
            return 2
    mode = 'full' if '--full' in a else 'quick'
    only = None
    if '--only' in a:
        only = set(a[a.index('--only') + 1].split(','))
    mem = int(a[a.index('--mem-mb') + 1]) if '--mem-mb' in a else None
    controls = '--no-controls' not in a
    sel = [it for it in ITEMS if (only is None and (it['mode'] == 'quick' or mode == 'full')) or (only and it['id'] in only)]
    if '--list' in a:
        print('%-10s %-6s %-9s %-9s %s' % ('id', 'mode', 'time', 'memory', 'statement'))
        for it in ITEMS:
            print('%-10s %-6s %-9s %-9s %s' % (it['id'], it['mode'], it['est_time'], it['est_mem'], it['statement']))
        return 0
    os.makedirs(os.path.join(HERE, 'out', 'logs'), exist_ok=True)
    rows, crow, allok = [], [], True
    T = time.time()
    for it in sel:
        cmds = [it['cmd']] + ([it['cmd'] + ['--xbuild']] if '--xbuild' in a and it.get('xbuild') else [])
        for cmd in cmds:
            v, dt, info, out, rc = run(cmd, mem, it.get('timeout', 7200))
            open(os.path.join(HERE, 'out', 'logs', it['id'] + '.log'), 'w').write(out)
            ok = v == 'OK'
            allok &= ok
            rows.append(dict(id=it['id'], statement=it['statement'], verdict='PASS' if ok else v, seconds=round(dt, 1),
                             peak_mb=info.get('peak_mb'), info=info))
            print('%-10s %-5s %8.1fs %7s MB  %s' % (it['id'], rows[-1]['verdict'], dt, info.get('peak_mb', '?'), it['statement']), flush=True)
        if controls:
            for c in it.get('controls', []):
                v, dt, info, out, rc = run(it['cmd'] + c['args'] if not c.get('cmd') else c['cmd'], mem, it.get('timeout', 7200))
                cid = it['id'] + ':' + c['name']
                open(os.path.join(HERE, 'out', 'logs', cid.replace(':', '__') + '.log'), 'w').write(out)
                det = v == 'FAIL'
                allok &= det
                crow.append(dict(id=cid, control=c['what'], verdict='detected' if det else 'NOT DETECTED (' + v + ')',
                                 seconds=round(dt, 1)))
                print('  control %-26s %-14s %6.1fs  %s' % (cid, crow[-1]['verdict'], dt, c['what']), flush=True)
    print()
    print('=' * 100)
    print('%-10s %-5s %9s %8s  %s' % ('item', 'result', 'time', 'peak MB', 'statement'))
    for r in rows:
        print('%-10s %-5s %8.1fs %8s  %s' % (r['id'], r['verdict'], r['seconds'], r['peak_mb'], r['statement']))
    if crow:
        print('-' * 100)
        print('planted controls (each must be detected, i.e. its check must FAIL):')
        for r in crow:
            print('  %-30s %-14s %6.1fs  %s' % (r['id'], r['verdict'], r['seconds'], r['control']))
    print('=' * 100)
    nd = sum(1 for r in crow if r['verdict'] == 'detected')
    print('%d of %d items passed; %d of %d controls detected; total %.1f min' % (
        sum(1 for r in rows if r['verdict'] == 'PASS'), len(rows), nd, len(crow), (time.time() - T) / 60))
    print('ALL OK' if allok else 'SOME CHECKS FAILED')
    json.dump(dict(mode=mode, items=rows, controls=crow, all_ok=allok), open(os.path.join(HERE, 'out', 'results_%s.json' % mode), 'w'), indent=1)
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
