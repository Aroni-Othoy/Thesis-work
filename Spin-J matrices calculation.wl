SpinQ[J_] := IntegerQ[2 J] && J >= 0
SpinQ[1/2]
Jplus[0] = {{0}} //SparseArray;
Jplus[1/2] = {{0, 1}, {0, 0}} //SparseArray;
Jplus[J_?SpinQ] := Jplus[J] = SparseArray[Band[{1, 2}] -> Table[Sqrt[J(J + 1) - m(m + 1)], {m, J - 1, -J, -1}], {2 J + 1,   2 J + 1}] 
Jplus[1/2] //Normal
Jplus[1] //Normal

Jminus[0] = SparseArray[{{0}}]
Jminus[J_?SpinQ] := Jminus[J] = SparseArray[Band[{1, 2}] -> Table[Sqrt[J(J + 1) - m(m - 1)], {m, -J + 1, J, 1}], {2 J + 1, 
2 J + 1}]
(*OR*)
Jminus[J_?SpinQ] := Jminus[J] = Transpose[Jplus[J]]
Jminus[1/2] //Normal
Jminus[1] //Normal

(*Pauli matrices*)
j1[J_?SpinQ] := j1[J] = (Jplus[J] + Jminus[J])/2
j1[1/2] = (Jplus[1/2] + Jminus[1/2])/2 //Normal
j2[J_?SpinQ] := j2[J] = (Jplus[J] - Jminus[J])/(2I)
j2[1/2] = (Jplus[1/2] - Jminus[1/2])/(2I) //Normal
j3[J_?SpinQ] := j3[J] = SparseArray[Band[{1,1}] -> Range[J, -J, -1], {2 J + 1, 2 J + 1}]
j3[1/2] //Normal