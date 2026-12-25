import RChain00
import RChain01
import RChain02
import RChain03
import RChain04
import RChain05
import RChain06
import RChain07
import RChain08
import RChain09
import RChain10
import RChain11
import RChain12
import RChain13
import RChain14
import RChain15
import RChain16
import RChain17
import RChain18
import RChain19
import RChain20
import RChain21
import RChain22
import RChain23
import RChain24
import RChain25
import RChain26
import RChain27
import RChain28
import RChain29
import RChain30
import RChain31
import RChain32
import RChain33
import RChain34
import RChain35
import RChain36
import RChain37
import RChain38
import RChain39
import RChain40
import RChain41
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option Elab.async false
namespace HSign
/-- check `sign-lemmas-and-witnesses`: the NINE_R literal used by study `sign-lemmas-and-witnesses`'s NineRSigns* is the kernel-computed Cauchy–Binet a6 of NINE_R -/
theorem a6NINER_eq : coeffF NINE_R 6 = a6NINER := by
  show coeffB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (masks NINE_R.nsp 6) (subsets NINE_R.rx.length 6) = a6NINER
  rw [coeffB_foldl, masksR]
  have h0 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) [] chR0 = LR0 := chainR0
  have h1 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR0 chR1 = LR1 := chainR1
  have h2 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR1 chR2 = LR2 := chainR2
  have h3 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR2 chR3 = LR3 := chainR3
  have h4 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR3 chR4 = LR4 := chainR4
  have h5 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR4 chR5 = LR5 := chainR5
  have h6 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR5 chR6 = LR6 := chainR6
  have h7 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR6 chR7 = LR7 := chainR7
  have h8 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR7 chR8 = LR8 := chainR8
  have h9 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR8 chR9 = LR9 := chainR9
  have h10 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR9 chR10 = LR10 := chainR10
  have h11 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR10 chR11 = LR11 := chainR11
  have h12 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR11 chR12 = LR12 := chainR12
  have h13 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR12 chR13 = LR13 := chainR13
  have h14 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR13 chR14 = LR14 := chainR14
  have h15 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR14 chR15 = LR15 := chainR15
  have h16 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR15 chR16 = LR16 := chainR16
  have h17 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR16 chR17 = LR17 := chainR17
  have h18 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR17 chR18 = LR18 := chainR18
  have h19 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR18 chR19 = LR19 := chainR19
  have h20 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR19 chR20 = LR20 := chainR20
  have h21 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR20 chR21 = LR21 := chainR21
  have h22 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR21 chR22 = LR22 := chainR22
  have h23 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR22 chR23 = LR23 := chainR23
  have h24 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR23 chR24 = LR24 := chainR24
  have h25 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR24 chR25 = LR25 := chainR25
  have h26 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR25 chR26 = LR26 := chainR26
  have h27 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR26 chR27 = LR27 := chainR27
  have h28 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR27 chR28 = LR28 := chainR28
  have h29 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR28 chR29 = LR29 := chainR29
  have h30 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR29 chR30 = LR30 := chainR30
  have h31 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR30 chR31 = LR31 := chainR31
  have h32 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR31 chR32 = LR32 := chainR32
  have h33 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR32 chR33 = LR33 := chainR33
  have h34 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR33 chR34 = LR34 := chainR34
  have h35 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR34 chR35 = LR35 := chainR35
  have h36 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR35 chR36 = LR36 := chainR36
  have h37 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR36 chR37 = LR37 := chainR37
  have h38 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR37 chR38 = LR38 := chainR38
  have h39 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR38 chR39 = LR39 := chainR39
  have h40 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR39 chR40 = LR40 := chainR40
  have h41 : List.foldl (stepB (colN NINE_R) (colY NINE_R) NINE_R.flux NINE_R.nv NINE_R.hoff 6 (subsets NINE_R.rx.length 6)) LR40 chR41 = LR41 := chainR41
  simp only [List.foldl_append]
  rw [h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14, h15, h16, h17, h18, h19, h20, h21, h22, h23, h24, h25, h26, h27, h28, h29, h30, h31, h32, h33, h34, h35, h36, h37, h38, h39, h40, h41]
  decide +kernel
end HSign
