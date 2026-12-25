import sympy as sp, json, sys
mine=json.load(open('mine_DFC_M.json'))
th=json.load(open(sys.argv[1]))
print('vars',th['vars'])
for key in ['r','D','p']:
    ok=all(sp.expand(sp.sympify(a)-sp.sympify(b))==0 for a,b in zip(mine[key],th[key]))
    print(key,'agree',ok, len(mine[key]),len(th[key]))
D=[sp.sympify(c) for c in mine['D']]; r=[sp.sympify(c) for c in mine['r']]
print('D0',D[0],'D1',D[1]); print('r6',sp.factor(r[6])); print('D6',sp.factor(D[6]))
print('D5', D[5])
