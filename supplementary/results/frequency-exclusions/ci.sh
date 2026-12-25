#!/bin/bash
# earlier study `frequency-exclusions` CI: exact checks (flint + independent sympy), mirror symmetry; --lean adds the Lean builds.
set -e; cd "$(dirname "$0")"; t=$(date +%s)
python3 -I mirror.py
python3 -I clamp_certs.py
python3 -I check_certs.py
python3 -I verify_sympy.py cert_NINE_M_b5.json cert_NINE_ME_b5.json cert_NINE_E_b5.json cert_NINE_M_d5.json cert_NINE_M_Lam.json $(ls cert_NINE_M_G.json 2>/dev/null)
python3 -I verify_clamp_sympy.py NINE
[ "$1" = "--lean" ] && (cd lean && ./build.sh)
echo "CI OK ($(( $(date +%s) - t )) s)"
