(* ::Package:: *)

SetDirectory["/Applications"]

coord = {r, \[Theta], \[Phi]};



metric = DiagonalMatrix[{1, r^2, r^2 Sin[\[Theta]]^2}]


metricsign = 1;
<<diffgeo.m


rhat = {Sin[\[Theta]] Cos[\[Phi]], Sin[\[Theta]] Sin[\[Phi]], Cos[\[Theta]]};
\[Sigma] = {PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};
U[r_, \[Theta]_, \[Phi]_] := MatrixExp[I(Dot[rhat, \[Sigma]]) F[r]]
Ud[r_, \[Theta]_, \[Phi]_] := Simplify[ConjugateTranspose[U[r, \[Theta], \[Phi]]], 
   Assumptions -> {F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]}];


FullSimplify[U[r, \[Theta], \[Phi]]] == FullSimplify[(Cos[F[r]] IdentityMatrix[2]) + I Sin[F[r]] (Dot[rhat, \[Sigma]])]


Tr[
  FullSimplify[
    Sum[inverse[[i, j]](partial[U[r, \[Theta], \[Phi]]][[i]]) . (partial[Ud[r, \[Theta], \[Phi]]][[j]]), 
\[NonBreakingSpace]\[NonBreakingSpace]\[NonBreakingSpace]\[NonBreakingSpace]\[NonBreakingSpace]\[NonBreakingSpace] {i, 1, 3}, {j, 1, 3}]]] // FullSimplify


crossproduct = Cross[\!\(
\*SubscriptBox[\(\[PartialD]\), \(\[Theta]\)]rhat\), \!\(
\*SubscriptBox[\(\[PartialD]\), \(\[Phi]\)]rhat\)];
(*\[Sigma][1, 2, 3] := {PauliMatrix[1], PauliMatrix[2], PauliMatrix[3]};*)
Fthetaphi = 2I*Dot[rhat, \[Sigma]]*Sin[\[Theta]]*SinF[r]^2



Fphir = -2I*Dot[rhat, \[Sigma]]*CosF[r]*SinF[r]*Sin[\[Theta]]*F'[r]


Frtheta = -2I*Dot[rhat, \[Sigma]]*CosF[r]*SinF[r]*F'[r]


(* ::Input:: *)
(**)


Together[2*1*(1/r^2)*Tr[Frtheta^2] + 2*1*(1/r^2 Sin[\[Theta]]^2)*Tr[Fphir^2] + 2*(1/r^4 Sin[\[Theta]]^2)*Tr[Fthetaphi^2]] // Together


(* ::Input:: *)
(**)
(**)
