import Lean
import NineRCert
/--/
open Lean Elab Command in
#eval show CommandElabM Unit from do
  let env ← getEnv
  let mut names : Array Name := #[]
  for (n, ci) in env.constants.toList do
    if (`NineRCert).isPrefixOf n && !n.isInternal then
      if let .thmInfo _ := ci then names := names.push n
  names := names.qsort (fun a b => a.toString < b.toString)
  for n in names do
    let axs ← liftCoreM (collectAxioms n)
    IO.println s!"{n}: {axs.qsort (fun a b => a.toString < b.toString)}"
  IO.println s!"theorems: {names.size}"
