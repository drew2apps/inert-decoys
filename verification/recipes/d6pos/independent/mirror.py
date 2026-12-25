import json, sympy as sp
m=json.load(open('mine_DFC_M.json')); p=[sp.sympify(c) for c in m['p']]
s=sp.symbols('hM hMp hMpp hE hF hME hMpE hMppF hMpF a b'); d=dict(zip([str(x) for x in s],s))
sig={d['hM']:d['hMpp'],d['hMpp']:d['hM'],d['hE']:d['hF'],d['hF']:d['hE'],d['hME']:d['hMppF'],d['hMppF']:d['hME'],
     d['hMpE']:d['hMpF'],d['hMpF']:d['hMpE'],d['a']:d['b'],d['b']:d['a']}
print('p invariant under mirror:',all(sp.expand(c.subs(sig,simultaneous=True)-c)==0 for c in p))
