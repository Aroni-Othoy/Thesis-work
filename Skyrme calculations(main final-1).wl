(* ::Package:: *)

(* ::Input:: *)
(**)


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




Clear["Global `*"];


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



$Assumptions = {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]};

F\[Theta]\[Phi] = (Ud\[Phi][1/2, r, \[Theta], \[Phi]] . U\[Theta][1/2, r, \[Theta], \[Phi]]) - (Ud\[Theta][1/2, r, \[Theta], \[Phi]] . U\[Phi][1/2, r, \[Theta], \[Phi]]) // FullSimplify;
Tr[F\[Theta]\[Phi]];
F\[Theta]\[Phi]T = Tr[F\[Theta]\[Phi] . F\[Theta]\[Phi]] //FullSimplify
F\[Theta]\[Phi]Simplified[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := 2 I Sin[F[r]]^2 Sin[\[Theta]] (Sum[rhat[[i]] Spin[J][[i]], {i, 3}])

F\[Phi]r = (Udr[1/2, r, \[Theta], \[Phi]] . U\[Phi][1/2, r, \[Theta], \[Phi]]) - (Ud\[Phi][1/2, r, \[Theta], \[Phi]] . Ur[1/2, r, \[Theta], \[Phi]]) // FullSimplify;
F\[Phi]rT = Tr[F\[Phi]r . F\[Phi]r] // FullSimplify
F\[Phi]rSimplified[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := - 2 I Cos[F[r]] Sin[F[r]] Sin[\[Theta]] F'[r] (Sum[rhat[[i]] Spin[J][[i]], {i, 3}])

Fr\[Theta] = (Ud\[Theta][1/2, r, \[Theta], \[Phi]] . Ur[1/2, r, \[Theta], \[Phi]]) - (Udr[1/2, r, \[Theta], \[Phi]] . U\[Theta][1/2, r, \[Theta], \[Phi]]) // FullSimplify;
Fr\[Theta]T = Tr[Fr\[Theta] . Fr\[Theta]] // FullSimplify
Fr\[Theta]Simplified[J_?SpinQ, r_, \[Theta]_, \[Phi]_] := - 2 I Cos[F[r]] Sin[F[r]] F'[r] (Sum[rhat[[i]] Spin[J][[i]], {i, 3}])


$Assumptions = {r \[Element] Reals, F[r] \[Element] Reals, 0 <= \[Theta] <= \[Pi], 0 <= \[Phi] <= 2 \[Pi]};
(*{r, \[Theta], \[Phi]} -> {1, 2, 3}*)

expr1 = FullSimplify[2 * inverse[[1, 1]] * inverse[[3, 3]] * Tr[F\[Phi]rSimplified[1/2, r, \[Theta], \[Phi]] . F\[Phi]rSimplified[1/2, r, \[Theta], \[Phi]]], Assumptions->{r > 0}];
expr2 = FullSimplify[2 * inverse[[1, 1]] * inverse[[2, 2]] * Tr[Fr\[Theta]Simplified[1/2, r, \[Theta], \[Phi]] . Fr\[Theta]Simplified[1/2, r, \[Theta], \[Phi]]]];
expr3 = FullSimplify[2 * inverse[[2, 2]] * inverse[[3, 3]] * Tr[F\[Theta]\[Phi]Simplified[1/2, r, \[Theta], \[Phi]] . F\[Theta]\[Phi]Simplified[1/2, r, \[Theta], \[Phi]]]];

{expr1, expr2, expr3} // FullSimplify

F\[Mu]\[Nu]F\[Mu]\[Nu]T = FullSimplify[expr1 + expr2 + expr3, Assumptions->r > 0];



result = F\[Mu]\[Nu]F\[Mu]\[Nu]T // TrigExpand // FullSimplify


resultsimplified = Simplify[
  TrigReduce[
    -((16 Sin[F[r]]^4 (1 + 2 r^2 Cot[F[r]]^2 F'[r]^2))/r^4)
  ] /. Sin[F[r]]^2 Cos[F[r]]^2 -> (1/4) Sin[2 F[r]]^2
]


expr = -((4 Sin[F[r]]^2 (Sin[F[r]]^2 + 2 r^2 Cos[F[r]]^2 F'[r]^2))/r^4);

(* Force trigonometric reduction using standard identities *)
CorrectedExpr = FullSimplify[expr, Trig -> True] /. Cos[F[r]]^2 -> 1 - Sin[F[r]]^2 // Expand



(*Introduce the Lagrangian, L = (F(r), F'(r), r) for the equation of motion:*)

energydensity = -((16 Sin[F[r]]^2 (Sin[F[r]]^2+2 r^2 Cos[F[r]]^2 Derivative[1][F][r]^2))/r^4);
(*Since F only depends on r, the theta and phi angle are absorbed by a factor of 4 * pi*)
4 * \[Pi] * (Integrate[r^2 * energydensity, {r, 0, \[Infinity]}]) // FullSimplify


Needs["VariationalMethods`"]

integrand = -((16 Sin[F[r]]^4)/r^2) - 8 Sin[2 F[r]]^2 F'[r]^2;


ode = EulerEquations[integrand, F[r], r] // FullSimplify



ClearAll[F, r, L, EL, ode];

L = -16 Sin[F[r]]^2/r^4 *
    (Sin[F[r]]^2 +
     2 r^2 Cos[F[r]]^2 F'[r]^2);

EL = FullSimplify[
   D[L, F[r]] -
   (1/r^2) D[r^2 D[L, F'[r]], r],
   Assumptions -> r > 0
]

ode = FullSimplify[r^4 EL/32 == 0]


Quit[] (* Resets the Mathematica kernel to clear protected symbols *)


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

integrand1 =(2 (-1+Cos[F[r]]))/r^2-1/2 Derivative[1][F][r]^2;


ode1 = EulerEquations[integrand1, F[r], r] // FullSimplify




(* 1. Define the matrix commutator using Dot (.) *)
comm[A_, B_] := A . B - B . A;

(* 2. Contract all four indices with the inverse metric *)
traceL4 = Sum[
   inverse[[i, k]] * inverse[[j, l]] * Tr[comm[L[[i]], L[[j]]] . comm[L[[k]], L[[l]]]],
   {i, 1, 3}, {j, 1, 3}, {k, 1, 3}, {l, 1, 3}
] // FullSimplify;

(* 3. Convert to the radial energy density L4 in half-angle form *)
L4 = (-(1/2) * r^2 * traceL4 /. {
   Cos[F[r]] :> 1 - 2 Sin[F[r]/2]^2,
   Cos[2 F[r]] :> 1 - 8 Sin[F[r]/2]^2 + 8 Sin[F[r]/2]^4
}) // FullSimplify




(* Define commutator *)
comm[A_, B_] := A . B - B . A;

(* Define F_{\mu\nu} = [L_\mu, L_\nu] using L = {L_r, L_\theta, L_\phi} *)
Fr\[Theta]Simplified[r_, \[Theta]_, \[Phi]_] := FullSimplify[comm[L[[1]], L[[2]]]];
F\[Phi]rSimplified[r_, \[Theta]_, \[Phi]_] := FullSimplify[comm[L[[3]], L[[1]]]];
F\[Theta]\[Phi]Simplified[r_, \[Theta]_, \[Phi]_] := FullSimplify[comm[L[[2]], L[[3]]]];

(* Your exact contraction code *)
expr1 = FullSimplify[2 * inverse[[1, 1]] * inverse[[3, 3]] * Tr[F\[Phi]rSimplified[r, \[Theta], \[Phi]] . F\[Phi]rSimplified[r, \[Theta], \[Phi]]], Assumptions -> {r > 0}];
expr2 = FullSimplify[2 * inverse[[1, 1]] * inverse[[2, 2]] * Tr[Fr\[Theta]Simplified[r, \[Theta], \[Phi]] . Fr\[Theta]Simplified[r, \[Theta], \[Phi]]], Assumptions -> {r > 0}];
expr3 = FullSimplify[2 * inverse[[2, 2]] * inverse[[3, 3]] * Tr[F\[Theta]\[Phi]Simplified[r, \[Theta], \[Phi]] . F\[Theta]\[Phi]Simplified[r, \[Theta], \[Phi]]], Assumptions -> {r > 0}];

F\[Mu]\[Nu]F\[Mu]\[Nu]T = FullSimplify[expr1 + expr2 + expr3, Assumptions -> r > 0];

(* Convert raw trace to radial energy density L4 in half-angle form *)
L4 = (-(1/2) * r^2 * F\[Mu]\[Nu]F\[Mu]\[Nu]T /. {
   Cos[F[r]] :> 1 - 2 Sin[F[r]/2]^2,
   Cos[2 F[r]] :> 1 - 8 Sin[F[r]/2]^2 + 8 Sin[F[r]/2]^4
}) // FullSimplify



(* ::Text:: *)
(**)


Needs["VariationalMethods`"]

(* 1. Define the full Lagrangian (Kinetic L2 + Your Skyrme L4) *)
(*L2 = r^2 F'[r]^2 + 2 Sin[F[r]]^2;*)

(*L2 = r^2 * (1/2 F'[r]^2 + (4 Sin[F[r]/2]^2)/r^2);
L4 = (16 Sin[F[r]]^2 (Sin[F[r]]^2 + 2 r^2 Cos[F[r]]^2 F'[r]^2))/r^4 * r^2;
totalLagrangian = L2 + L4;*)

L2 = r^2 * (1/2 F'[r]^2 + (4 Sin[F[r]/2]^2)/r^2);
L4 = r^2 * (4 Sin[F[r]/2]^2 (1-Cos[F[r]]+r^2 Derivative[1][F][r]^2))/r^2;


el2 = EulerEquations[L2, F[r], r][[1]];
el4 = EulerEquations[L4, F[r], r][[1]];
fullODE = (el2 + el4 == 0) // FullSimplify;


(* 2. Derive the full Euler-Lagrange ODE *)
(*fullODE = EulerEquations[totalLagrangian, F[r], r] // FullSimplify;
Print["Full Skyrme ODE: ", fullODE];*)

(* 3. Solve numerically with physical boundary conditions F(0)=Pi, F(Inf)=0 *)
rMin = 10^-3;
rMax = 30.0;

sol = NDSolve[
  {fullODE, F[rMin] == 2 Pi - 10^-3, F[rMax] == 0},
  F,
  {r, rMin, rMax}
];

(* 4. Plot the stable Skyrmion profile and compute total energy *)
Plot[Evaluate[F[r] /. sol], {r, rMin, 10}, AxesLabel -> {"r", "F(r)"}, PlotRange -> All]
totalEnergy = 4 * Pi * NIntegrate[Evaluate[(L2 + L4) /. sol], {r, rMin, rMax}]



Needs["VariationalMethods`"]
ClearAll[F, r, L2, L4, totalLagrangian, fullODE, sol];

(* 1. Define L2 and the corrected L4 (without the extra Cos[F[r]]^2) *)
L2 = r^2 F'[r]^2 + 2 Sin[F[r]]^2;
L4 = (16 Sin[F[r]]^2 (Sin[F[r]]^2 + 2 r^2 F'[r]^2))/r^4 * r^2;
totalLagrangian = -(L2 + L4);

(* 2. Derive the smooth Euler-Lagrange ODE *)
fullODE = EulerEquations[totalLagrangian, F[r], r] // FullSimplify;
Print["Smooth Skyrme ODE: ", fullODE];

(* 3. Solve numerically *)
rMin = 10^-5;
rMax = 20.0;

sol = NDSolveValue[
  {fullODE, F[rMin] == Pi - 10^-5, F[rMax] == 0},
  F,
  {r, rMin, rMax}
];

(* 4. Plot the smooth, wave-free Skyrmion profile *)
Plot[sol[r], {r, rMin, 10}, 
 AxesLabel -> {"r", "F(r)"}, 
 PlotLabel -> "Smooth Skyrmion Profile F(r)",
 PlotRange -> All]



ClearAll[F, r, shootLeft, shootRight, solLeft, solRight,optAlpha, optBeta];

(* 1. Define the full Lagrangian (Kinetic L2 + Your Skyrme L4) *)
L2 = r^2 F'[r]^2 + 2 Sin[F[r]]^2;
L4 = (16 Sin[F[r]]^2 (Sin[F[r]]^2 + 2 r^2 Cos[F[r]]^2 F'[r]^2))/r^4 * r^2;
totalLagrangian = -(L2 + L4);

(* 2. Derive the full Euler-Lagrange ODE *)
fullODE = EulerEquations[totalLagrangian, F[r], r] // FullSimplify;

(*Define the domain parameters and the matching midpoint*)
rmin = 10^(-3);(*from the left forward to the mid point*)
rmax = 10.0;(*from the right backward to the midpoint*)
rmid = 1.5;(*the point at which the left and right trajectories meet*)


(*Function to shoot from the left (i.e. from the origin)*)
shootLeft[\[Alpha]_?NumericQ] :=  
NDSolveValue[{fullODE,
F[rmin] == \[Pi] - (\[Alpha] * rmin), 
F'[rmin] == -\[Alpha]}, 
{F[rmid], F'[rmid]}, {r, rmin, rmid}, 
PrecisionGoal -> 4, AccuracyGoal -> 4, MaxSteps -> 5000
];

(*Function to shoot from the right (i.e. from infinity)*)
shootRight[\[Beta]_?NumericQ] :=
NDSolveValue[{fullODE,  
F[rmax] == \[Beta]/rmax^2, 
F'[rmax] == -2 * \[Beta]/rmax^3}, 
{F[rmid], F'[rmid]}, {r, rmid, rmax}, 
PrecisionGoal -> 4, AccuracyGoal -> 4, MaxSteps -> 5000];

(*Use FindRoot to match both values and slope at mid point:*)
matchingRoots = FindRoot[shootLeft[\[Alpha]] - shootRight[\[Beta]] == {0, 0},
{{alpha, 0.7, 0.75}, {beta, 8.0, 9.0}},
   Method -> "Secant",  
   AccuracyGoal -> 2, 
   PrecisionGoal -> 2,
   MaxIterations -> 20
];

optAlpha = \[Alpha] /. matchingRoots;
optBeta = \[Beta] /. matchingRoots;

solLeft = First[NDSolve[{fullODE == 0, F[rmin] == \[Pi] - optAlpha * rmin, F'[rmin] == -optAlpha}, F, {r, rmin, rmid}
   ]];
   
solRight = First[NDSolve[{fullODE == 0, F[rmax] == optBeta/rmax^2, F'[rmax] == -2 * optBeta/rmax^3}, F, {r, rmid, rmax}
   ]];


(*Now, plot the combined trajectory*)
Plot[
   Evaluate[
   Piecewise[{
   {F[r] /. solLeft, r <= rmid}, 
   {F[r] /. solRight, r > rmid}
   }]
   ],
   {r, 0, 10}, 
   PlotRange->All,
   PlotPoints->200,
   MaxRecursion->6,  
   AxesLabel->{"r", "F(r)"}, 
   PlotLabel->"Non-linear ODE", 
   PlotStyle->{Thickness[0.006], Purple},
   GridLines->Automatic]



(* =============================================== *)
(*       SKYRME MODEL: TWO-SIDED SHOOTING           *)
(*       FIXED-STEP IMPLICIT INTEGRATION            *)
(* =============================================== *)

ClearAll[
  F, r, alpha, beta,
  shootLeft, shootRight,
  solLeft, solRight,
  optAlpha, optBeta, matchingRoots,
  matchResidual
  ];

(* 1. Define the equation of motion *)

eom = F''[r] ==
   (1 - Cos[2 F[r]] (1 + 2 r^2 F'[r]^2))/
   (r^2 Sin[2 F[r]]);


(* 2. Define domain and matching parameters *)

rmin = 10^-3;
rmax = 10;
rmid = 0.5;

(* Fixed integration step *)
step = 1/1000;


(* 3. Left shooting: integration from the origin *)

shootLeft[alpha_?NumericQ] :=
 NDSolveValue[
  {
   eom,

   F[rmin] == Pi - alpha rmin,
   F'[rmin] == -alpha
   },

  {F[rmid], F'[rmid]},

  {r, rmin, rmid},

  StartingStepSize -> step,
  MaxStepFraction -> Infinity,
  MaxSteps -> Infinity,

  Method -> {
    "FixedStep",
    Method -> "LinearlyImplicitEuler"
    }
  ];


(* 4. Right shooting: integration backward from infinity *)

shootRight[beta_?NumericQ] :=
 NDSolveValue[
  {
   eom,

   F[rmax] == beta/rmax^2,
   F'[rmax] == -2 beta/rmax^3
   },

  {F[rmid], F'[rmid]},

  {r, rmax, rmid},

  StartingStepSize -> step,
  MaxStepFraction -> Infinity,
  MaxSteps -> Infinity,

  Method -> {
    "FixedStep",
    Method -> "LinearlyImplicitEuler"
    }
  ];



matchingRoots = FindRoot[shootLeft[\[Alpha]] - shootRight[\[Beta]] == {0, 0},
{{\[Alpha], 1.0}, {\[Beta], 1.0}},  
   AccuracyGoal -> 3, 
   PrecisionGoal -> 3,
   MaxIterations -> 30
];


(* 7. Extract optimal parameters *)

optAlpha = alpha /. matchingRoots;
optBeta = beta /. matchingRoots;

Print["Optimal alpha = ", optAlpha];
Print["Optimal beta = ", optBeta];


(* 8. Reconstruct the left solution *)

solLeft = NDSolveValue[
   {
    eom,

    F[rmin] == Pi - optAlpha rmin,
    F'[rmin] == -optAlpha
    },

   F,

   {r, rmin, rmid},

   StartingStepSize -> step,
   MaxStepFraction -> Infinity,
   MaxSteps -> Infinity,

   Method -> {
     "FixedStep",
     Method -> "LinearlyImplicitEuler"
     }
   ];


(* 9. Reconstruct the right solution *)

solRight = NDSolveValue[
   {
    eom,

    F[rmax] == optBeta/rmax^2,
    F'[rmax] == -2 optBeta/rmax^3
    },

   F,

   {r, rmax, rmid},

   StartingStepSize -> step,
   MaxStepFraction -> Infinity,
   MaxSteps -> Infinity,

   Method -> {
     "FixedStep",
     Method -> "LinearlyImplicitEuler"
     }
   ];


(* 10. Define the combined profile *)

profile[r_] := Piecewise[{
    {Pi - optAlpha r, r < rmin},
    {solLeft[r], rmin <= r <= rmid},
    {solRight[r], rmid < r <= rmax}
    }];


(* 11. Plot the Skyrmion profile *)

Plot[
 Evaluate[profile[r]],

 {r, 0, 4},

 PlotRange -> {{0, 4}, {0, Pi}},

 Frame -> True,

 FrameLabel -> {
   Style["r (fm)", 16],
   Style["F(r)", 16]
   },

 FrameTicks -> {
   {
    {{0, "0"}, {1, "1"}, {2, "2"}, {3, "3"},
     {Pi, "\[Pi]"}},
    None
    },
   {Automatic, None}
   },

 PlotStyle -> {
   Black,
   Thickness[0.004]
   },

 PlotPoints -> 200,
 MaxRecursion -> 6,

 AspectRatio -> 0.75,

 GridLines -> None,

 ImageSize -> 650
]




