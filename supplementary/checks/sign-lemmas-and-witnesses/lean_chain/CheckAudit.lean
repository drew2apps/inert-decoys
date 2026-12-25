import Lean
import CheckTie
open Lean Elab Command
elab "#r26audit" : command => do
  let env ← getEnv
  let mut n := 0
  for (nm, ci) in env.constants.toList do
    if (`HSign).isPrefixOf nm then
      if let .thmInfo _ := ci then
        let ax ← liftCoreM (Lean.collectAxioms nm)
        n := n + 1
        if !(ax.toList.all (fun a => a == ``propext)) then logInfo m!"NONSTANDARD {nm}: {ax.toList}"
        else logInfo m!"{nm}: {ax.toList}"
  logInfo m!"theorems audited: {n}"
#r26audit
