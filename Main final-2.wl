(* ::Package:: *)

SetDirectory["/Applications"]

(*Spherical coordinates:
r: radial coordinate
\[Theta], \[Phi]: polar and azimuthal angles respectively*)
coord = {r, \[Theta], \[Phi]}; 

(*Flat Euclidean metric in spherical coordinates: ds^2 = dr^2 + r^2 d\[Theta]^2 + r^2 sin^2(\[Theta]) d\[Phi]^2
The metric is defined for energy functional in spherical coordinates*)
metric = DiagonalMatrix[{1, r^2, r^2 Sin[\[Theta]]^2}]

(*Euclidean signature*)
metricsign = 1;

(*Load differential geometry package that includes curvature, Christoffel symbol*)
<<diffgeo.m

(*Unit radial vector in spherical coordinates*)
rhat = {Sin[\[Theta]] Cos[\[Phi]], Sin[\[Theta]] Sin[\[Phi]], Cos[\[Theta]]}; 

(*Spin must be an integer or half-integer >= 0*)
SpinQ[J_] := IntegerQ[2 J] && J >= 0

(*Ladder operators J+ and J_ which are (2J + 1)x(2J + 1) matrices*)
Jplus[J_?SpinQ] := Jplus[J] = SparseArray[Band[{1, 2}] -> Table[Sqrt[J(J + 1) - m(m + 1)], {m, J - 1, -J, -1}], {2 J + 1,   2 J + 1}]
Jminus[J_?SpinQ] := Jminus[J] = Transpose[Jplus[J]]

(*j1 = (J+ + J_)/2, j2 = (J+ - J_)/2i, j3 = 1/2(J+J_ - J_J+)*)
j1[J_?SpinQ] := j1[J] = (Jplus[J] + Jminus[J])/2
j2[J_?SpinQ] := j2[J] = (Jplus[J] - Jminus[J])/(2I)
j3[J_?SpinQ] := j3[J] = SparseArray[Band[{1,1}] -> Range[J, -J, -1], {2 J + 1, 2 J + 1}]

(*Arranging the generators as vectors*)
Spin[J_?SpinQ] := {j1[J], j2[J], j3[J]};
SpinQ[1/2]




Clear["Global`*"];


(*For spin = 1/2*)
(*rhat.j = rhat1*j1 + rhat2*j2 + rhat3*j3*)
U[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := MatrixExp[I F[r] Sum[rhat[[i]] Spin[J][[i]], {i, 3}]];
Spin[1/2] = 1/2 * {
   {{0, 1}, {1, 0}},    (* x-direction *)
   {{0, -I}, {I, 0}},   (* y-direction *)
   {{1, 0}, {0, -1}}    (* z-direction *)
};

(*produces the (2x2) SU(2) matrix*)
FullSimplify[U[1/2, r, \[Theta], \[Phi]], Assumptions -> {F[r] \[Element] Reals}]


Ud[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := Simplify[ComplexExpand[ConjugateTranspose[U[J, r, \[Theta], \[Phi]]]], 
   Assumptions -> {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]}];
   
FullSimplify[Ud[1/2, r, \[Theta], \[Phi]], Assumptions -> {F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]}]

dU = partial[U[1/2, r, \[Theta], \[Phi]]];
dUd = partial[Ud[1/2, r, \[Theta], \[Phi]]];

y= Sum[inverse[[i, j]]* Dot[dU[[i]], dUd[[j]]], {i, 1, 3}, {j, 1, 3}];

result = Tr[y] // FullSimplify

result /. 2 - 2 Cos[F[r]] -> 4 Sin[F[r]/2]^2 // Simplify



$Assumptions = {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]};

(*Since rhat depends on \[Theta], \[Phi] and not r, we have:*)
UrFast[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := I F'[r] Sum[rhat[[i]] Spin[J][[i]], {i, 3}] MatrixExp[I F[r] Sum[rhat[[i]] Spin[J][[i]], {i, 3}]]

(*Symbolic derivative for comparison*)
Ur = D[U[1/2, r, \[Theta], \[Phi]], r] // FullSimplify

(*UFast: avoids repeated simplifications of MatrixExp*)
UFast[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := MatrixExp[I F[r] Sum[rhat[[i]] Spin[J][[i]], {i, 3}]]
U\[Theta] = D[UFast[1/2, r, \[Theta], \[Phi]], \[Theta]] // FullSimplify
U\[Phi] = D[UFast[1/2, r, \[Theta], \[Phi]], \[Phi]] // FullSimplify

(*Ur, U\[Theta], U\[Phi] are components of \[PartialD]_i U*)

(*We can't turn these variables into functions.
If we don't give this command, then Mathematica sees these expressions like this: (Plus[...])[r_, \[Theta]_, \[Phi]_] := ...
where, U\[Theta] == {{a+b, c+d}, {e+f, g+h}} Plus[...]= each entry in U\[Theta], Ur, U\[Phi]*)
Clear[Ur, U\[Theta], U\[Phi]];


Ur[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := D[U[1/2, r, \[Theta], \[Phi]], r];
U\[Theta][J_?SpinQ, r_, \[Theta]_, \[Phi]_] := D[UFast[1/2, r, \[Theta], \[Phi]], \[Theta]];
U\[Phi][J_?SpinQ, r_, \[Theta]_, \[Phi]_] := D[UFast[1/2, r, \[Theta], \[Phi]], \[Phi]];


$Assumptions = {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]};

Ud[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := ConjugateTranspose[U[1/2, r, \[Theta], \[Phi]]]
(*Explicit exponential form of Udagggar: *)
UdFast[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := MatrixExp[- I F[r] Sum[rhat[[i]] Spin[J][[i]], {i, 3}]]

(*Radial derivative*)
UdrFast[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := -I F'[r] Sum[rhat[[i]] Spin[J][[i]], {i, 3}] MatrixExp[- I F[r] Sum[rhat[[i]] Spin[J][[i]], {i, 3}]]
Udr = D[UdFast[1/2, r, \[Theta], \[Phi]], r] // FullSimplify

(*Angular derivatives
Here, F[r] is constant since rhat depends on \[Theta] and \[Phi]*)
Ud\[Theta] = D[UdFast[1/2, r, \[Theta], \[Phi]], \[Theta]] // FullSimplify
Ud\[Phi] = D[UdFast[1/2, r, \[Theta], \[Phi]], \[Phi]] // FullSimplify

Clear[Udr, Ud\[Theta], Ud\[Phi]];

Udr[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := UdrFast[1/2, r, \[Theta], \[Phi]];
Ud\[Theta][J_?SpinQ, r_, \[Theta]_, \[Phi]_] := D[UdFast[1/2, r, \[Theta], \[Phi]], \[Theta]];
Ud\[Phi][J_?SpinQ, r_, \[Theta]_, \[Phi]_] := D[UdFast[1/2, r, \[Theta], \[Phi]], \[Phi]];



(* 1. Define rhat and Spin[1/2] first *)
rhat[\[Theta]_, \[Phi]_] := {Sin[\[Theta]] Cos[\[Phi]], Sin[\[Theta]] Sin[\[Phi]], Cos[\[Theta]]};
Spin[1/2] = Table[PauliMatrix[i]/2, {i, 3}];

(* 2. Use = (NOT :=) so MatrixExp evaluates into a 2x2 matrix immediately *)
U[1/2, r_, \[Theta]_, \[Phi]_] = MatrixExp[I F[r] (rhat[\[Theta], \[Phi]] . Spin[1/2])] // FullSimplify;
Ud[1/2, r_, \[Theta]_, \[Phi]_] = MatrixExp[-I F[r] (rhat[\[Theta], \[Phi]] . Spin[1/2])] // FullSimplify;

(* 3. Now differentiate (also with = so derivatives evaluate immediately) *)
Ur[1/2, r_, \[Theta]_, \[Phi]_] = D[U[1/2, r, \[Theta], \[Phi]], r];
Udr[1/2, r_, \[Theta]_, \[Phi]_] = D[Ud[1/2, r, \[Theta], \[Phi]], r];

U\[Theta][1/2, r_, \[Theta]_, \[Phi]_] = D[U[1/2, r, \[Theta], \[Phi]], \[Theta]];
Ud\[Theta][1/2, r_, \[Theta]_, \[Phi]_] = D[Ud[1/2, r, \[Theta], \[Phi]], \[Theta]];

U\[Phi][1/2, r_, \[Theta]_, \[Phi]_] = D[U[1/2, r, \[Theta], \[Phi]], \[Phi]];
Ud\[Phi][1/2, r_, \[Theta]_, \[Phi]_] = D[Ud[1/2, r, \[Theta], \[Phi]], \[Phi]];




$Assumptions = {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]};

F\[Theta]\[Phi] = (Ud\[Phi][1/2, r, \[Theta], \[Phi]] . U\[Theta][1/2, r, \[Theta], \[Phi]]) - (Ud\[Theta][1/2, r, \[Theta], \[Phi]] . U\[Phi][1/2, r, \[Theta], \[Phi]]) // FullSimplify;
Tr[F\[Theta]\[Phi]];
F\[Theta]\[Phi]T = Tr[F\[Theta]\[Phi] . F\[Theta]\[Phi]] //FullSimplify
F\[Theta]\[Phi]Simplified[1/2, r_, \[Theta]_, \[Phi]_] := 2 I Sin[F[r]/2]^2 Sin[\[Theta]] (Sum[rhat[[i]] Spin[J][[i]], {i, 3}])

F\[Phi]r = (Udr[1/2, r, \[Theta], \[Phi]] . U\[Phi][1/2, r, \[Theta], \[Phi]]) - (Ud\[Phi][1/2, r, \[Theta], \[Phi]] . Ur[1/2, r, \[Theta], \[Phi]]) // FullSimplify;
F\[Phi]rT = Tr[F\[Phi]r . F\[Phi]r] // FullSimplify
F\[Phi]rSimplified[1/2, r_, \[Theta]_, \[Phi]_] := - 2 I Cos[F[r]] Sin[F[r]/2] Sin[\[Theta]] F'[r] (Sum[rhat[[i]] Spin[J][[i]], {i, 3}])

Fr\[Theta] = (Ud\[Theta][1/2, r, \[Theta], \[Phi]] . Ur[1/2, r, \[Theta], \[Phi]]) - (Udr[1/2, r, \[Theta], \[Phi]] . U\[Theta][1/2, r, \[Theta], \[Phi]]) // FullSimplify;
Fr\[Theta]T = Tr[Fr\[Theta] . Fr\[Theta]] // FullSimplify
Fr\[Theta]Simplified[1/2, r_, \[Theta]_, \[Phi]_] := - 2 I Cos[F[r]] Sin[F[r]/2] F'[r] (Sum[rhat[[i]] Spin[J][[i]], {i, 3}])


$Assumptions = {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]};
(*{r, \[Theta], \[Phi]} -> {1, 2, 3}*)

inverse = DiagonalMatrix[{1, 1/r^2, 1/(r^2 Sin[\[Theta]]^2)}];

(* Define the 3 simplified field strength tensors from your corrected U and Ud *)
F\[Phi]rSimplified[1/2, r_, \[Theta]_, \[Phi]_] = FullSimplify[-Ud\[Phi][1/2, r, \[Theta], \[Phi]] . Ur[1/2, r, \[Theta], \[Phi]] + Udr[1/2, r, \[Theta], \[Phi]] . U\[Phi][1/2, r, \[Theta], \[Phi]]];
Fr\[Theta]Simplified[1/2, r_, \[Theta]_, \[Phi]_] = FullSimplify[-Udr[1/2, r, \[Theta], \[Phi]] . U\[Theta][1/2, r, \[Theta], \[Phi]] + Ud\[Theta][1/2, r, \[Theta], \[Phi]] . Ur[1/2, r, \[Theta], \[Phi]]];
F\[Theta]\[Phi]Simplified[1/2, r_, \[Theta]_, \[Phi]_] = FullSimplify[-Ud\[Theta][1/2, r, \[Theta], \[Phi]] . U\[Phi][1/2, r, \[Theta], \[Phi]] + Ud\[Phi][1/2, r, \[Theta], \[Phi]] . U\[Theta][1/2, r, \[Theta], \[Phi]]];

(* Contract with inverse metric *)
expr1 = FullSimplify[2 * inverse[[1, 1]] * inverse[[3, 3]] * Tr[F\[Phi]rSimplified[1/2, r, \[Theta], \[Phi]] . F\[Phi]rSimplified[1/2, r, \[Theta], \[Phi]]]];
expr2 = FullSimplify[2 * inverse[[1, 1]] * inverse[[2, 2]] * Tr[Fr\[Theta]Simplified[1/2, r, \[Theta], \[Phi]] . Fr\[Theta]Simplified[1/2, r, \[Theta], \[Phi]]]];
expr3 = FullSimplify[2 * inverse[[2, 2]] * inverse[[3, 3]] * Tr[F\[Theta]\[Phi]Simplified[1/2, r, \[Theta], \[Phi]] . F\[Theta]\[Phi]Simplified[1/2, r, \[Theta], \[Phi]]]];

(* Sum and normalize by -1/2, keeping Sin[F[r]/2] intact *)
F\[Mu]\[Nu]F\[Mu]\[Nu]T = FullSimplify[expr1 + expr2 + expr3];

Lexact = FullSimplify[
  (-F\[Mu]\[Nu]F\[Mu]\[Nu]T / 2) /. Cos[F[r]] -> 1 - 2 Sin[F[r]/2]^2,
  ComplexityFunction -> (LeafCount[#] + 10 Count[#, _Cos, Infinity] &)
]






out = (8 Sin[F[r]/2]^4)/r^4 + (4 Sin[F[r]/2]^2 Derivative[1][F][r]^2)/r^2;

Lexact = (4 Sin[F[r]/2]^2)/r^2 * Expand[out / ((4 Sin[F[r]/2]^2)/r^2)]




lhs = (4 Sin[F[r]/2]^2 ((2 Sin[F[r]/2]^2)/r^2+Derivative[1][F][r]^2))/r^2;
rhs = (4 Sin[F[r]/2]^2)/r^2 * (F'[r]^2 + (2 Sin[F[r]/2]^2)/r^2);

FullSimplify[lhs == rhs]
(* Output: True *)





nJ = Sum[
   rhat[[i]] Spin[1/2][[i]],
   {i, 3}
   ];

FullSimplify[Tr[nJ . nJ]]


inverse // MatrixForm


expected =
 -4 Sin[F[r]]^2/r^4 *
  (Sin[F[r]]^2 +
    2 r^2 Cos[F[r]]^2 F'[r]^2);

FullSimplify[result - expected]


{expr1, expr2, expr3} // FullSimplify


FullSimplify[
 Tr[Fr\[Theta] . Fr\[Theta]] -
 Tr[Fr\[Theta]Simplified[1/2, r, \[Theta], \[Phi]] .
   Fr\[Theta]Simplified[1/2, r, \[Theta], \[Phi]]]
]


Needs["VariationalMethods`"]

integrand = -((4 Sin[F[r]]^2 (Sin[F[r]]^2+2 r^2 Cos[F[r]]^2 Derivative[1][F][r]^2))/r^4);


ode = EulerEquations[integrand, F[r], r] // FullSimplify


dU = partial[U[1/2, r, \[Theta], \[Phi]]]; 

Ud[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := Simplify[
   ComplexExpand[ConjugateTranspose[U[J, r, \[Theta], \[Phi]]]], 
   Assumptions -> {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]}
]; 

udMat = FullSimplify[
   Ud[1/2, r, \[Theta], \[Phi]], 
   Assumptions -> {F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]}
];

(* Remove [[i]] from udMat if it is a single matrix, or define it as a 3-element list if it varies with i *)
z = Sum[inverse[[i, j]] * (udMat . dU[[j]]), {i, 1, 3}, {j, 1, 3}]; 

result = Tr[z . z] // FullSimplify

(* Define the 3 components of L_i = U^\dagger \partial_i U *)
L = Table[udMat . dU[[i]], {i, 1, 3}];

(* Contract indices properly using the inverse metric g^{ij} *)
result = Sum[inverse[[i, j]] * Tr[L[[i]] . L[[j]]], {i, 1, 3}, {j, 1, 3}] // FullSimplify

L2 = (-r^2 * result /. Cos[F[r]] :> 1 - 2 Sin[F[r]/2]^2) // Expand







Needs["VariationalMethods`"]

(* 1. Define the full Lagrangian (Kinetic L2 + Your Skyrme L4) *)
(*L2 = r^2 F'[r]^2 + 2 Sin[F[r]]^2;*)

(*L2 = r^2 * (1/2 F'[r]^2 + (4 Sin[F[r]/2]^2)/r^2);
L4 = (16 Sin[F[r]]^2 (Sin[F[r]]^2 + 2 r^2 Cos[F[r]]^2 F'[r]^2))/r^4 * r^2;
totalLagrangian = L2 + L4;*)

L2 = r^2 * (1/2 F'[r]^2 + (4 Sin[F[r]/2]^2)/r^2);
L4 = r^2 * ((4 Sin[F[r]/2]^2)/r^2 * (F'[r]^2 + (2 Sin[F[r]/2]^2)/r^2));


el2 = EulerEquations[L2, F[r], r][[1]];
el4 = EulerEquations[L4, F[r], r][[1]];
fullODE = (el2 + el4 == 0) // FullSimplify;


(* 2. Derive the full Euler-Lagrange ODE *)
(*fullODE = EulerEquations[totalLagrangian, F[r], r] // FullSimplify;
Print["Full Skyrme ODE: ", fullODE];*)

(* 3. Solve numerically with physical boundary conditions F(0)=2*Pi, F(Inf)=0 *)
rMin = 10^-3;
rMax = 30.0;

sol = NDSolve[
  {fullODE, F[rMin] == 2 Pi - 10^-3, F[rMax] == 0},
  F,
  {r, rMin, rMax}
];

(* 4. Plot the stable Skyrmion profile and compute total energy *)
Plot[Evaluate[F[r] /. sol], {r, rMin, 10}, AxesLabel -> {"r", "F(r)"}, PlotRange -> All]



(* ::Input:: *)
(**)
