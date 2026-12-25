import Lean
import NineSigns
import NineRSigns
open Lean Elab Command
/-- axiom audit over every theorem in namespace `HSign` (generated from the environment, not a hand-kept list) -/
elab "#audit_hsign" : command => do
  let env ← getEnv
  let mut n := 0
  for (nm, ci) in env.constants.toList do
    if (`HSign).isPrefixOf nm then
      if let .thmInfo _ := ci then
        let ax ← liftCoreM (Lean.collectAxioms nm)
        n := n + 1
        logInfo m!"{nm}: {ax.toList}"
  logInfo m!"theorems audited: {n}"
#audit_hsign
