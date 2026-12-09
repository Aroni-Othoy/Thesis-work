(* ::Package:: *)

(* ::WolframAlphaShort:: *)
(*sigma = PauliMatrix /@ {1, 2,3}*)


(* ::WolframAlphaShort:: *)
(*rUnit = {Sin[\[Theta]] Cos[\[Phi]], Sin[\[Theta]] Sin[\[Phi]], Cos[\[Theta]]};*)


(* ::WolframAlphaShort:: *)
(*rHat = rUnit/Norm[rUnit]*)


(* ::WolframAlphaShort:: *)
(*sigmaDotR = sigma . rHat;*)


(* ::WolframAlphaShort:: *)
(*operator = I * F[r] * (sigmaDotR)*)


(* ::WolframAlphaShort:: *)
(*U(r) = Exp[operator]*)


(* ::WolframAlphaShort:: *)
(*U(r) = Exp[i*(sigma.rHat)*F(r)]*)
