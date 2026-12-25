# Reproduce verify steps from the JSON weights and run planted controls. Usage: python3 -I controls.py <rundir> <case>
import sys, json, time
sys.path.insert(0, sys.argv[1])
import numpy as np
import certify as CT, fastcert as FC, fastcert2 as FC2
case = sys.argv[2]
def first(js, eps, rscale=1.0, budget=900):
    d = json.load(open(sys.argv[1] + '/' + js)); Pa = CT.rates_arb(CT.PARAMS[js.split('_eps')[0]])
    rh = [r * rscale for r in d['rhat']]
    v = FC.verify_fast(Pa, d['W'], rh, eps, budget_s=budget)
    print(case, js, 'eps', eps, 'rscale', rscale, {k: v[k] for k in ('ok', 'boxes', 'worst_mu_bound', 'failed', 'seconds')}, flush=True)
def second(js, eps, rscale=1.0, budget=900):
    d = json.load(open(sys.argv[1] + '/' + js)); Pa = CT.rates_arb(CT.PARAMS[js.split('_o2')[0]])
    rh = [r * rscale for r in d['rhat2']]
    v = FC2.verify2(Pa, d['W'], rh, eps, budget_s=budget)
    print(case, js, 'eps', eps, 'rscale', rscale, {k: v[k] for k in ('ok', 'boxes', 'worst_mu_bound', 'failed', 'seconds')}, flush=True)
if case == 'f_repro': first('paper_eps7e-08.json', 7e-8)
if case == 'f_eps2x': first('paper_eps7e-08.json', 1.4e-7)
if case == 'f_eps1.1x': first('paper_eps7e-08.json', 7.7e-8)
if case == 'f_r3x': first('paper_eps7e-08.json', 7e-8, 3.0)
if case == 's_repro': second('paper_o2_eps3e-06.json', 3e-6)
if case == 's_eps2x': second('paper_o2_eps3e-06.json', 6e-6)
if case == 's_eps1.2x': second('paper_o2_eps3e-06.json', 3.6e-6)
if case == 's_fold_repro': second('fold_o2_eps3e-06.json', 3e-6)
