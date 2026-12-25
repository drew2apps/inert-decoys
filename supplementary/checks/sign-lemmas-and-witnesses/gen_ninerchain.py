"""check `sign-lemmas-and-witnesses`: generate Lean files that kernel-check coeffF NINE_R 6 = a6NINER (study `sign-lemmas-and-witnesses` left this link to Python).
Chunks of the 84 species subsets; cumulative partial sums L_j are computed here by check `sign-lemmas-and-witnesses`'s principal-minor code
(check_poly), so a wrong literal is simply rejected by the kernel. Usage: gen_ninerchain.py CHUNK outdir"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_poly as R
CH = int(sys.argv[1]); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
def subsets(n, k):   # replicates HSign.subsets order
    if k == 0: return [[]]
    if n == 0: return []
    return subsets(n - 1, k) + [s + [n - 1] for s in subsets(n - 1, k - 1)]
masks = [sum(2 ** i for i in s) for s in subsets(9, 6)]
V, rx, J = R.network('NINE_R'); R.ONE = {tuple([0] * len(V)): 1}
contrib = []
for m in masks:
    S = [i for i in range(9) if m >> i & 1]
    contrib.append(R.det_poly([[J[i][j] for j in S] for i in S]))   # (-1)^6 det J[S,S]
chunks = [masks[i:i + CH] for i in range(0, len(masks), CH)]
def lit(p): return '[' + ',\n  '.join('([%s], %d)' % (', '.join(map(str, m)), c) for m, c in sorted(p.items())) + ']'
acc = {}; sizes = []
hdr = 'set_option maxRecDepth 100000\nset_option maxHeartbeats 0\nset_option Elab.async false\nnamespace HSign\n'
base = ['import NineLits', hdr, '/-! check `sign-lemmas-and-witnesses` (independent check) chain: coeffF NINE_R 6 = a6NINER in the kernel. -/',
        'def stepB (CN CY : List (List (Nat × Int))) (flux : List Poly) (nv hoff k : Nat) (RR : List (List Nat)) (acc : Poly) (S : Nat) : Poly :=',
        '  let sgn : Int := if k % 2 == 0 then 1 else -1',
        '  if popc S != k then acc else',
        '    RR.foldl (fun acc2 R =>',
        '      let dy := detC (R.map (fun r => CY.getD r [])) S',
        '      if dy == 0 then acc2 else',
        '      let dn := detC (R.map (fun r => CN.getD r [])) S',
        '      if dn == 0 then acc2 else',
        '      add acc2 (R.foldl (fun p r => mul p (flux.getD r []))',
        '        [((List.range nv).map (fun i => if i ≥ hoff && S.testBit (i - hoff) then 1 else 0), sgn * dn * dy)])) acc',
        'theorem coeffB_foldl (CN CY : List (List (Nat × Int))) (flux : List Poly) (nv hoff k : Nat) (SS : List Nat) (RR : List (List Nat)) :',
        '    coeffB CN CY flux nv hoff k SS RR = SS.foldl (stepB CN CY flux nv hoff k RR) [] := rfl',
        'abbrev stR : Poly → Nat → Poly := stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)']
for j, ch in enumerate(chunks):
    base.append('def chR%d : List Nat := [%s]' % (j, ', '.join(map(str, ch))))
base.append('theorem masksR : masks NINE_R.nsp 6 = ' + ' ++ '.join('chR%d' % j for j in range(len(chunks))) + ' := by decide +kernel')
prev = '[]'
for j, ch in enumerate(chunks):
    for m in ch: acc = R.P_add(acc, contrib[masks.index(m)])
    sizes.append(len(acc))
    base.append('def LR%d : Poly := %s' % (j, lit(acc)))
base.append('end HSign')
open(os.path.join(out, 'RChainBase.lean'), 'w').write('\n'.join(base) + '\n')
for j in range(len(chunks)):
    src = 'import RChainBase\n' + hdr + 'theorem chainR%d : chR%d.foldl stR %s = LR%d := by decide +kernel\nend HSign\n' % (j, j, '[]' if j == 0 else 'LR%d' % (j - 1), j)
    open(os.path.join(out, 'RChain%02d.lean' % j), 'w').write(src)
last = len(chunks) - 1
imports = '\n'.join('import RChain%02d' % j for j in range(len(chunks)))
ST = 'stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)'
haves = '\n'.join('  have h%d : List.foldl (%s) %s chR%d = LR%d := chainR%d' % (j, ST, '[]' if j == 0 else 'LR%d' % (j - 1), j, j, j) for j in range(len(chunks)))
main = imports + '\n' + hdr + """/-- check `sign-lemmas-and-witnesses`: the NINE_R literal used by study `sign-lemmas-and-witnesses`'s NineRSigns* is the kernel-computed Cauchy–Binet a6 of NINE_R -/
theorem a6NINER_eq : coeffF NINE_R 6 = a6NINER := by
  show coeffB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (masks NINE_R.nsp 6) (subsets NINE_R.rx.length 6) = a6NINER
  rw [coeffB_foldl, masksR]
%s
  simp only [List.foldl_append]
  rw [%s]
  decide +kernel
end HSign
""" % (haves, ', '.join('h%d' % j for j in range(len(chunks))))
open(os.path.join(out, 'RChainMain.lean'), 'w').write(main)
print('chunks', len(chunks), 'cumulative sizes', sizes, 'final equals a6NINER literal:',
      acc == R.lean_literal('../../results/sign-lemmas-and-witnesses/lean/NineLits.lean', 'a6NINER'))
