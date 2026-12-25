#!/bin/bash
# check `sign-lemmas-and-witnesses`: kernel-check coeffF NINE_R 6 = a6NINER (chunks + main). Needs ../sign_lemmas/build (study `sign-lemmas-and-witnesses` lib rebuilt) and build/RChainBase.olean.
set -e; cd "$(dirname "$0")"; L=${LEAN:-lean}
[ -f build/RChainBase.olean ] || ./memrun.sh build/base.log env LEAN_PATH=../sign_lemmas/build:build $L -o build/RChainBase.olean RChainBase.lean
for f in RChain[0-9][0-9].lean; do m=${f%.lean}; [ -f build/$m.olean ] && continue
  r=$(./memrun.sh build/$m.log env LEAN_PATH=../sign_lemmas/build:build $L -o build/$m.olean $f); echo "$m $r"; grep -q "exit=0" build/$m.log || { cat build/$m.log; exit 1; }; done
r=$(./memrun.sh build/main.log env LEAN_PATH=../sign_lemmas/build:build $L -o build/RChainMain.olean RChainMain.lean); echo "main $r"; cat build/main.log
