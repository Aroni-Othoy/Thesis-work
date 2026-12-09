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
   Assumptions -> {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]}];


FullSimplify[U[r, \[Theta], \[Phi]]] == FullSimplify[(Cos[F[r]] IdentityMatrix[2]) + I Sin[F[r]] (Dot[rhat, \[Sigma]])]


Simplify[Dot[rhat, \[Sigma]] . Dot[rhat, \[Sigma]]]


dU = partial[U[r, \[Theta], \[Phi]]];
dUd = partial[Ud[r, \[Theta], \[Phi]]];

x = Sum[inverse[[i, j]]* Dot[dU[[i]], dUd[[j]]], {i, 1, 3}, {j, 1, 3}];

result = Tr[x] // FullSimplify



Tr[
  FullSimplify[
    Sum[inverse[[i, j]]*(partial[U[r, \[Theta], \[Phi]]][[i]]) . (partial[Ud[r, \[Theta], \[Phi]]][[j]]), 
       {i, 1, 3}, {j, 1, 3}]]] // FullSimplify

(*inverse[[i, j]]: inverse metric; it contracts the derivative indices*)


$Assumptions = {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]};

UrFast[r_, \[Theta]_, \[Phi]_] := I F'[r] Dot[rhat,\[Sigma]] MatrixExp[I(Dot[rhat, \[Sigma]]) F[r]]
Ur = D[U[r, \[Theta], \[Phi]], r] // FullSimplify

UFast[r_, \[Theta]_, \[Phi]_] := MatrixExp[I(Dot[rhat, \[Sigma]]) F[r]]
(*UFast[r_, \[Theta]_, \[Phi]_] := (Cos[F[r]] IdentityMatrix[2]) + \[ImaginaryI] Sin[F[r]] (Dot[rhat, \[Sigma]])*)
U\[Theta] = D[UFast[r, \[Theta], \[Phi]], \[Theta]] // FullSimplify
U\[Phi] = D[UFast[r, \[Theta], \[Phi]], \[Phi]] // FullSimplify

Clear[Ur, U\[Theta], U\[Phi]];
(*Ur, U\[Theta], U\[Phi] are matrix expressions*)
(*We can't turn these variables into functions*)
(*If we don't give this command, then Mathematica sees these expressions like this: (Plus[...])[r_, \[Theta]_, \[Phi]_] := ...*)
(*where, U\[Theta] == {{a+b, c+d}, {e+f, g+h}} Plus[...]= each entry in U\[Theta], Ur, U\[Phi]*)

Ur[r_, \[Theta]_, \[Phi]_] := D[U[r, \[Theta], \[Phi]], r];
U\[Theta][r_, \[Theta]_, \[Phi]_] := D[UFast[r, \[Theta], \[Phi]], \[Theta]];
U\[Phi][r_, \[Theta]_, \[Phi]_] := D[UFast[r, \[Theta], \[Phi]], \[Phi]];


$Assumptions = {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]};

UdrFast[r_, \[Theta]_, \[Phi]_] := -I F'[r] Dot[rhat,\[Sigma]] MatrixExp[- I(Dot[rhat, \[Sigma]]) F[r]]
Ud[r_, \[Theta]_, \[Phi]_] := ConjugateTranspose[U[r, \[Theta], \[Phi]]]
(*Udr = D[Ud[r, \[Theta], \[Phi]], r] // FullSimplify*)

UdFast[r_, \[Theta]_, \[Phi]_] := MatrixExp[- I(Dot[rhat, \[Sigma]]) F[r]]
(*UdFast[r_, \[Theta]_, \[Phi]_] := ConjugateTranspose[UFast[r, \[Theta], \[Phi]]]*)
Udr = D[UdFast[r, \[Theta], \[Phi]], r] // FullSimplify
Ud\[Theta] = D[UdFast[r, \[Theta], \[Phi]], \[Theta]] // FullSimplify
Ud\[Phi] = D[UdFast[r, \[Theta], \[Phi]], \[Phi]] // FullSimplify

Clear[Udr, Ud\[Theta], Ud\[Phi]];

Udr[r_, \[Theta]_, \[Phi]_] := UdrFast[r, \[Theta], \[Phi]];
Ud\[Theta][r_, \[Theta]_, \[Phi]_] := D[UdFast[r, \[Theta], \[Phi]], \[Theta]];
Ud\[Phi][r_, \[Theta]_, \[Phi]_] := D[UdFast[r, \[Theta], \[Phi]], \[Phi]];




(* ::Input:: *)
(**)


$Assumptions = {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]};

F\[Theta]\[Phi] = (Ud\[Phi][r, \[Theta], \[Phi]] . U\[Theta][r, \[Theta], \[Phi]]) - (Ud\[Theta][r, \[Theta], \[Phi]] . U\[Phi][r, \[Theta], \[Phi]]) // FullSimplify;
Tr[F\[Theta]\[Phi]];
F\[Theta]\[Phi]T = Tr[F\[Theta]\[Phi] . F\[Theta]\[Phi]] //FullSimplify
(*F\[Theta]\[Phi]Simplified[r_, \[Theta]_, \[Phi]_] := Module[{rh = rhat, \[Sigma]vec = \[Sigma]}, 2 I Sin[F[r]]^2 Sin[\[Theta]] (rh. \[Sigma]vec)]*)
(*rh = rhat, \[Sigma]vec = \[Sigma] = local variables; temporary *)
F\[Theta]\[Phi]Simplified[r_, \[Theta]_, \[Phi]_] := 2 I Sin[F[r]]^2 Sin[\[Theta]] (rhat . \[Sigma])

F\[Phi]r = (Udr[r, \[Theta], \[Phi]] . U\[Phi][r, \[Theta], \[Phi]]) - (Ud\[Phi][r, \[Theta], \[Phi]] . Ur[r, \[Theta], \[Phi]]) // FullSimplify;
F\[Phi]rT = Tr[F\[Phi]r . F\[Phi]r] // FullSimplify
F\[Phi]rSimplified[r_, \[Theta]_, \[Phi]_] := - 2 I Cos[F[r]] Sin[F[r]] Sin[\[Theta]] F'[r] (rhat . \[Sigma])

Fr\[Theta] = (Ud\[Theta][r, \[Theta], \[Phi]] . Ur[r, \[Theta], \[Phi]]) - (Udr[r, \[Theta], \[Phi]] . U\[Theta][r, \[Theta], \[Phi]]) // FullSimplify;
Fr\[Theta]T = Tr[Fr\[Theta] . Fr\[Theta]] // FullSimplify
Fr\[Theta]Simplified[r_, \[Theta]_, \[Phi]_] := - 2 I Cos[F[r]] Sin[F[r]] F'[r] (rhat . \[Sigma])


(* ::Input:: *)
(**)


$Assumptions = {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]};
(*{r, \[Theta], \[Phi]} -> {1, 2, 3}*)

expr1 = FullSimplify[2 * inverse[[1, 1]] * inverse[[3, 3]] * Tr[F\[Phi]rSimplified[r, \[Theta], \[Phi]] . F\[Phi]rSimplified[r, \[Theta], \[Phi]]], Assumptions->{r > 0}];
expr2 = FullSimplify[2 * inverse[[1, 1]] * inverse[[2, 2]] * Tr[Fr\[Theta]Simplified[r, \[Theta], \[Phi]] . Fr\[Theta]Simplified[r, \[Theta], \[Phi]]]];
expr3 = FullSimplify[2 * inverse[[2, 2]] * inverse[[3, 3]] * Tr[F\[Theta]\[Phi]Simplified[r, \[Theta], \[Phi]] . F\[Theta]\[Phi]Simplified[r, \[Theta], \[Phi]]]];

F\[Mu]\[Nu]F\[Mu]\[Nu]T = FullSimplify[expr1 + expr2 + expr3, Assumptions->r > 0]

result = F\[Mu]\[Nu]F\[Mu]\[Nu]T // TrigExpand // FullSimplify






Finalresult = Simplify[
  TrigReduce[
    -((16 Sin[F[r]]^4 (1 + 2 r^2 Cot[F[r]]^2 F'[r]^2))/r^4)
  ] /. Sin[F[r]]^2 Cos[F[r]]^2 -> (1/4) Sin[2 F[r]]^2
]



L = -((16 Sin[F[r]]^2 (Sin[F[r]]^2+2 r^2 Cos[F[r]]^2 Derivative[1][F][r]^2))/r^4);
(*L = (F(r), F'(r), r)
where, L is the Lagrangian equation of motion*)
expr1 = D[L, F[r]]

eom = D[D[L, F'[r]], r] - expr1 // FullSimplify;

expr = Factor[eom] // TrigReduce



eom == expr == 0


(* ::Input:: *)
(**)


(*Spin must be an integer or half-integer >= 0*)
SpinQ[J_] := IntegerQ[2 J] && J >= 0

(*Ladder operators J+ and J_ which are (2J + 1)x(2J + 1) matrices*)
Jplus[J_?SpinQ] := Jplus[J] = SparseArray[Band[{1, 2}] -> Table[Sqrt[J(J + 1) - m(m + 1)], {m, J - 1, -J, -1}], {2 J + 1,   2 J + 1}]
Jminus[J_?SpinQ] := Jminus[J] = Transpose[Jplus[J]]

(*j1 = (J+ + J_)/2, j2 = (J+ - J_)/2i, j3 = 1/2(J+J_ - J_J+)*)
j1[J_?SpinQ] := j1[J] = (Jplus[J] + Jminus[J])/2
j2[J_?SpinQ] := j2[J] = (Jplus[J] - Jminus[J])/(2I)
j3[J_?SpinQ] := j3[J] = SparseArray[Band[{1,1}] -> Range[J, -J, -1], {2 J + 1, 2 J + 1}]

(*Araanging the generators as vectors*)
Spin[J_?SpinQ] := {j1[J], j2[J], j3[J]};
SpinQ[1/2]

(*radial unit vector*)
rhat = {Sin[\[Theta]] Cos[\[Phi]], Sin[\[Theta]] Sin[\[Phi]], Cos[\[Theta]]};

(*For spin = 1/2*)
U[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := MatrixExp[I F[r] Sum[rhat[[i]] Spin[J][[i]], {i, 3}]];
Spin[J] = Spin[1/2];
FullSimplify[U[1/2, r, \[Theta], \[Phi]], Assumptions -> {F[r] \[Element] Reals}]
U[1/2, r_, \[Theta]_, \[Phi]_] := FullSimplify[U[1/2, r, \[Theta], \[Phi]], Assumptions -> {F[r] \[Element] Reals}];

Ud[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := Simplify[ComplexExpand[ConjugateTranspose[U[J, r, \[Theta], \[Phi]]]], 
   Assumptions -> {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]}];
Spin[J] := Spin[1/2]
FullSimplify[Ud[1/2, r, \[Theta], \[Phi]], Assumptions -> {F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]}]
Ud[1/2, r_, \[Theta]_, \[Phi]_] := FullSimplify[Ud[1/2, r, \[Theta], \[Phi]], Assumptions -> {F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]}]

dU = partial[U[1/2, r, \[Theta], \[Phi]]];
dUd = partial[Ud[1/2, r, \[Theta], \[Phi]]];

y= Sum[inverse[[i, j]]* Dot[dU[[i]], dUd[[j]]], {i, 1, 3}, {j, 1, 3}];

result = Tr[y] // TrigFactor // FullSimplify

result /. 2 - 2 Cos[F[r]] -> 4 Sin[F[r]/2]^2 // Simplify

Clear[y, result]

(*FullSimplify[U[1/2, r, \[Theta], \[Phi]], Assumptions -> {F[r] \[Element] Reals}]*)


(* ::Input:: *)
(**)


(* ::Input:: *)
(**)


(* ::Input:: *)
(**)


(* ::Input:: *)
(**)


(* ::Input:: *)
(**)


(* ::Input:: *)
(**)


(* ::Input:: *)
(**)


(* ::Input:: *)
(**)


(* ::Input:: *)
(**)


(* ::Input:: *)
(**)
