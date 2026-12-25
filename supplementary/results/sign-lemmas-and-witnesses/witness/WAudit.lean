import Lean
import Wit_NINER_E
import Wit_NINER_F
import Wit_NINER_M
import Wit_NINER_Mp
import Wit_NINER_MpE
import Wit_NINER_MpF
import Wit_NINER_Mpp
import Wit_NINE_E
import Wit_NINE_F
import Wit_NINE_M
import Wit_NINE_Mp
import Wit_NINE_MpE
import Wit_NINE_MpF
import Wit_NINE_Mpp
open Lean Elab Command
elab "#audit_hwit" : command => do
  let env ← getEnv
  let mut n := 0
  for (nm, ci) in env.constants.toList do
    if (`HWit).isPrefixOf nm then
      if let .thmInfo _ := ci then
        let ax ← liftCoreM (Lean.collectAxioms nm)
        n := n + 1
        logInfo m!"{nm}: {ax.toList}"
  logInfo m!"theorems audited: {n}"
#audit_hwit
