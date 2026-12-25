#!/bin/sh
# check `index-theorem` CI (one core, ~2 min). Run from this folder: sh ci.sh
set -e
P="python3 -I -B"
$P t_cex.py      > ci_cex.log;    grep -q "siphons \[\['S0', 'S1', 'S2'\]\]" ci_cex.log; grep -q "real solutions in class: 3" ci_cex.log
test "$(grep -c "'fires': False" ci_cex.log)" = 3
$P t_nsite.py    > ci_nsite.log;  grep -q "^E .*'fires': True.*'rest_nR': 0" ci_nsite.log; grep -q "^M1F .*'fires': True.*'rest_nR': 0" ci_nsite.log
$P t_mk.py M_MKP3 > ci_mk.log;   grep -q '"all_positive": true' ci_mk.log
$P t_Kcex.py     > ci_kcex.log;   grep -q "^S4 .*'nR': 3, 'p0r0_neg': False, 'fires': True" ci_kcex.log
$P t_N.py 11 60 10 > ci_N.log;    grep -q '"viol": 0' ci_N.log
$P t_census.py   > ci_census.log; grep -q '"pairs_fire": 35, "forced": 34, "good": 35' ci_census.log
$P t_RK.py       > ci_RK.log;     grep -q "'lemmaR_viol': 0" ci_RK.log; grep -q "ident_ok': 300, 'adj_ok': 300" ci_RK.log
echo CI OK
