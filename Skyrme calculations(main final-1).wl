(* Content-type: application/vnd.wolfram.mathematica *)

(*** Wolfram Notebook File ***)
(* http://www.wolfram.com/nb *)

(* CreatedBy='Mathematica 13.3' *)

(*CacheID: 234*)
(* Internal cache information:
NotebookFileLineBreakTest
NotebookFileLineBreakTest
NotebookDataPosition[       158,          7]
NotebookDataLength[     82615,       2371]
NotebookOptionsPosition[     78830,       2305]
NotebookOutlinePosition[     79225,       2321]
CellTagsIndexPosition[     79182,       2318]
WindowFrame->Normal*)

(* Beginning of Notebook Content *)
Notebook[{

Cell[CellGroupData[{
Cell[BoxData[{
 RowBox[{
  RowBox[{"SetDirectory", "[", "\"\</Applications\>\"", "]"}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"Spherical", " ", 
     RowBox[{"coordinates", ":", "\n", "r", ":", " ", 
      RowBox[{"radial", " ", "coordinate", "\n", "\[Theta]"}]}]}], ",", " ", 
    RowBox[{"\[Phi]", ":", " ", 
     RowBox[{
     "polar", " ", "and", " ", "azimuthal", " ", "angles", " ", 
      "respectively"}]}]}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"coord", " ", "=", " ", 
    RowBox[{"{", 
     RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "}"}]}], ";"}], 
  " ", "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{
    "Flat", " ", "Euclidean", " ", "metric", " ", "in", " ", "spherical", " ", 
     RowBox[{"coordinates", ":", " ", 
      RowBox[{"ds", "^", "2"}]}]}], " ", "=", " ", 
    RowBox[{
     RowBox[{"dr", "^", "2"}], " ", "+", " ", 
     RowBox[{
      RowBox[{"r", "^", "2"}], " ", 
      RowBox[{"d\[Theta]", "^", "2"}]}], " ", "+", " ", 
     RowBox[{
      RowBox[{"r", "^", "2"}], " ", 
      RowBox[{"sin", "^", "2"}], 
      RowBox[{"(", "\[Theta]", ")"}], " ", 
      RowBox[{"d\[Phi]", "^", "2"}], "\n", "The", " ", "metric", " ", "is", 
      " ", "defined", " ", "for", " ", "energy", " ", "functional", " ", "in",
       " ", "spherical", " ", "coordinates"}]}]}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{"metric", " ", "=", " ", 
   RowBox[{"DiagonalMatrix", "[", 
    RowBox[{"{", 
     RowBox[{"1", ",", " ", 
      RowBox[{"r", "^", "2"}], ",", " ", 
      RowBox[{
       RowBox[{"r", "^", "2"}], " ", 
       RowBox[{
        RowBox[{"Sin", "[", "\[Theta]", "]"}], "^", "2"}]}]}], "}"}], "]"}]}],
   "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{"Euclidean", " ", "signature"}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"metricsign", " ", "=", " ", "1"}], ";"}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{
    "Load", " ", "differential", " ", "geometry", " ", "package", " ", "that",
      " ", "includes", " ", "curvature"}], ",", " ", 
    RowBox[{"Christoffel", " ", "symbol"}]}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{"<<", "diffgeo.m"}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
   "Unit", " ", "radial", " ", "vector", " ", "in", " ", "spherical", " ", 
    "coordinates"}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"rhat", " ", "=", " ", 
    RowBox[{"{", 
     RowBox[{
      RowBox[{
       RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
       RowBox[{"Cos", "[", "\[Phi]", "]"}]}], ",", " ", 
      RowBox[{
       RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
       RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ",", " ", 
      RowBox[{"Cos", "[", "\[Theta]", "]"}]}], "}"}]}], ";"}], " ", "\n", 
  "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{
     RowBox[{
     "Spin", " ", "must", " ", "be", " ", "an", " ", "integer", " ", "or", 
      " ", "half"}], "-", "integer"}], " ", ">=", " ", "0"}], "*)"}]}], "\n", 

 RowBox[{
  RowBox[{
   RowBox[{"SpinQ", "[", "J_", "]"}], " ", ":=", " ", 
   RowBox[{
    RowBox[{"IntegerQ", "[", 
     RowBox[{"2", " ", "J"}], "]"}], " ", "&&", " ", 
    RowBox[{"J", " ", ">=", " ", "0"}]}]}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"Ladder", " ", "operators", " ", "J"}], "+", " ", 
    RowBox[{"and", " ", "J_", " ", "which", " ", "are", " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{"2", "J"}], " ", "+", " ", "1"}], ")"}], "x", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{"2", "J"}], " ", "+", " ", "1"}], ")"}], " ", "matrices"}]}], 
   "*)"}]}], "\n", 
 RowBox[{
  RowBox[{"Jplus", "[", 
   RowBox[{"J_", "?", "SpinQ"}], "]"}], " ", ":=", " ", 
  RowBox[{
   RowBox[{"Jplus", "[", "J", "]"}], " ", "=", " ", 
   RowBox[{"SparseArray", "[", 
    RowBox[{
     RowBox[{
      RowBox[{"Band", "[", 
       RowBox[{"{", 
        RowBox[{"1", ",", " ", "2"}], "}"}], "]"}], " ", "->", " ", 
      RowBox[{"Table", "[", 
       RowBox[{
        RowBox[{"Sqrt", "[", 
         RowBox[{
          RowBox[{"J", 
           RowBox[{"(", 
            RowBox[{"J", " ", "+", " ", "1"}], ")"}]}], " ", "-", " ", 
          RowBox[{"m", 
           RowBox[{"(", 
            RowBox[{"m", " ", "+", " ", "1"}], ")"}]}]}], "]"}], ",", " ", 
        RowBox[{"{", 
         RowBox[{"m", ",", " ", 
          RowBox[{"J", " ", "-", " ", "1"}], ",", " ", 
          RowBox[{"-", "J"}], ",", " ", 
          RowBox[{"-", "1"}]}], "}"}]}], "]"}]}], ",", " ", 
     RowBox[{"{", 
      RowBox[{
       RowBox[{
        RowBox[{"2", " ", "J"}], " ", "+", " ", "1"}], ",", "   ", 
       RowBox[{
        RowBox[{"2", " ", "J"}], " ", "+", " ", "1"}]}], "}"}]}], 
    "]"}]}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Jminus", "[", 
    RowBox[{"J_", "?", "SpinQ"}], "]"}], " ", ":=", " ", 
   RowBox[{
    RowBox[{"Jminus", "[", "J", "]"}], " ", "=", " ", 
    RowBox[{"Transpose", "[", 
     RowBox[{"Jplus", "[", "J", "]"}], "]"}]}]}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"j1", " ", "=", " ", 
     RowBox[{
      RowBox[{"(", 
       RowBox[{"J", "+", " ", 
        RowBox[{"+", " ", "J_"}]}], ")"}], "/", "2"}]}], ",", " ", 
    RowBox[{"j2", " ", "=", " ", 
     RowBox[{
      RowBox[{
       RowBox[{"(", 
        RowBox[{"J", "+", " ", 
         RowBox[{"-", " ", "J_"}]}], ")"}], "/", "2"}], "i"}]}], ",", " ", 
    RowBox[{"j3", " ", "=", " ", 
     RowBox[{
      RowBox[{"1", "/", "2"}], 
      RowBox[{"(", 
       RowBox[{"J", "+", "J_", " ", "-", " ", "J_J", "+"}], ")"}]}]}]}], 
   "*)"}]}], "\n", 
 RowBox[{
  RowBox[{"j1", "[", 
   RowBox[{"J_", "?", "SpinQ"}], "]"}], " ", ":=", " ", 
  RowBox[{
   RowBox[{"j1", "[", "J", "]"}], " ", "=", " ", 
   RowBox[{
    RowBox[{"(", 
     RowBox[{
      RowBox[{"Jplus", "[", "J", "]"}], " ", "+", " ", 
      RowBox[{"Jminus", "[", "J", "]"}]}], ")"}], "/", "2"}]}]}], "\n", 
 RowBox[{
  RowBox[{"j2", "[", 
   RowBox[{"J_", "?", "SpinQ"}], "]"}], " ", ":=", " ", 
  RowBox[{
   RowBox[{"j2", "[", "J", "]"}], " ", "=", " ", 
   RowBox[{
    RowBox[{"(", 
     RowBox[{
      RowBox[{"Jplus", "[", "J", "]"}], " ", "-", " ", 
      RowBox[{"Jminus", "[", "J", "]"}]}], ")"}], "/", 
    RowBox[{"(", 
     RowBox[{"2", "I"}], ")"}]}]}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"j3", "[", 
    RowBox[{"J_", "?", "SpinQ"}], "]"}], " ", ":=", " ", 
   RowBox[{
    RowBox[{"j3", "[", "J", "]"}], " ", "=", " ", 
    RowBox[{"SparseArray", "[", 
     RowBox[{
      RowBox[{
       RowBox[{"Band", "[", 
        RowBox[{"{", 
         RowBox[{"1", ",", "1"}], "}"}], "]"}], " ", "->", " ", 
       RowBox[{"Range", "[", 
        RowBox[{"J", ",", " ", 
         RowBox[{"-", "J"}], ",", " ", 
         RowBox[{"-", "1"}]}], "]"}]}], ",", " ", 
      RowBox[{"{", 
       RowBox[{
        RowBox[{
         RowBox[{"2", " ", "J"}], " ", "+", " ", "1"}], ",", " ", 
        RowBox[{
         RowBox[{"2", " ", "J"}], " ", "+", " ", "1"}]}], "}"}]}], "]"}]}]}], 
  "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
   "Arranging", " ", "the", " ", "generators", " ", "as", " ", "vectors"}], 
   "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Spin", "[", 
    RowBox[{"J_", "?", "SpinQ"}], "]"}], " ", ":=", " ", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{"j1", "[", "J", "]"}], ",", " ", 
     RowBox[{"j2", "[", "J", "]"}], ",", " ", 
     RowBox[{"j3", "[", "J", "]"}]}], "}"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{"SpinQ", "[", 
   RowBox[{"1", "/", "2"}], "]"}], "\n"}], "\n"}], "Code",
 CellChangeTimes->{
  3.990081483884542*^9, {3.990081522733262*^9, 3.990081524137917*^9}, {
   3.990081641911784*^9, 3.9900816917130423`*^9}, {3.990081762048896*^9, 
   3.9900817658827477`*^9}, {3.9900818705835333`*^9, 3.990081900532258*^9}},
 CellLabel->
  "In[2450]:=",ExpressionUUID->"5fc89e37-e611-4a8f-a0ce-a5d348f2a6d6"],

Cell[BoxData["\<\"/Applications\"\>"], "Output",
 CellChangeTimes->{
  3.990081485917006*^9, 3.990081527300344*^9, 3.990081661395568*^9, 
   3.990081768695944*^9, {3.990081884737541*^9, 3.990081901164823*^9}},
 CellLabel->
  "Out[2450]=",ExpressionUUID->"9e05fc95-d042-4213-a728-50228782aead"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{"1", ",", "0", ",", "0"}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{"0", ",", 
     SuperscriptBox["r", "2"], ",", "0"}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{"0", ",", "0", ",", 
     RowBox[{
      SuperscriptBox["r", "2"], " ", 
      SuperscriptBox[
       RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"]}]}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{
  3.990081485917006*^9, 3.990081527300344*^9, 3.990081661395568*^9, 
   3.990081768695944*^9, {3.990081884737541*^9, 3.990081901167015*^9}},
 CellLabel->
  "Out[2452]=",ExpressionUUID->"a19569f7-540a-43bf-a68d-477d93478065"],

Cell[BoxData["True"], "Output",
 CellChangeTimes->{
  3.990081485917006*^9, 3.990081527300344*^9, 3.990081661395568*^9, 
   3.990081768695944*^9, {3.990081884737541*^9, 3.990081901168963*^9}},
 CellLabel->
  "Out[2463]=",ExpressionUUID->"b7cce313-5424-440d-b59c-f16515467d60"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[{
 RowBox[{
  RowBox[{
   RowBox[{"Clear", "[", "\"\<Global `*\>\"", "]"}], ";"}], "\n", "\n", "\n", 
  
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"For", " ", "spin"}], " ", "=", " ", 
    RowBox[{"1", "/", "2"}]}], "*)"}], "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"rhat", ".", "j"}], " ", "=", " ", 
    RowBox[{
     RowBox[{"rhat1", "*", "j1"}], " ", "+", " ", 
     RowBox[{"rhat2", "*", "j2"}], " ", "+", " ", 
     RowBox[{"rhat3", "*", "j3"}]}]}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"U", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"MatrixExp", "[", 
    RowBox[{"\[ImaginaryI]", " ", 
     RowBox[{"F", "[", "r", "]"}], " ", 
     RowBox[{"Sum", "[", 
      RowBox[{
       RowBox[{
        RowBox[{"rhat", "[", 
         RowBox[{"[", "i", "]"}], "]"}], " ", 
        RowBox[{
         RowBox[{"Spin", "[", "J", "]"}], "[", 
         RowBox[{"[", "i", "]"}], "]"}]}], ",", " ", 
       RowBox[{"{", 
        RowBox[{"i", ",", " ", "3"}], "}"}]}], "]"}]}], "]"}]}], ";"}], "\n", 

 RowBox[{
  RowBox[{
   RowBox[{
    RowBox[{"Spin", "[", 
     RowBox[{"1", "/", "2"}], "]"}], " ", "=", " ", 
    RowBox[{
     RowBox[{"1", "/", "2"}], " ", "*", " ", 
     RowBox[{"{", "\n", "   ", 
      RowBox[{
       RowBox[{"{", 
        RowBox[{
         RowBox[{"{", 
          RowBox[{"0", ",", " ", "1"}], "}"}], ",", " ", 
         RowBox[{"{", 
          RowBox[{"1", ",", " ", "0"}], "}"}]}], "}"}], ",", "    ", 
       RowBox[{"(*", " ", 
        RowBox[{"x", "-", "direction"}], " ", "*)"}], "\n", "   ", 
       RowBox[{"{", 
        RowBox[{
         RowBox[{"{", 
          RowBox[{"0", ",", " ", 
           RowBox[{"-", "I"}]}], "}"}], ",", " ", 
         RowBox[{"{", 
          RowBox[{"I", ",", " ", "0"}], "}"}]}], "}"}], ",", "   ", 
       RowBox[{"(*", " ", 
        RowBox[{"y", "-", "direction"}], " ", "*)"}], "\n", "   ", 
       RowBox[{"{", 
        RowBox[{
         RowBox[{"{", 
          RowBox[{"1", ",", " ", "0"}], "}"}], ",", " ", 
         RowBox[{"{", 
          RowBox[{"0", ",", " ", 
           RowBox[{"-", "1"}]}], "}"}]}], "}"}]}], "    ", 
      RowBox[{"(*", " ", 
       RowBox[{"z", "-", "direction"}], " ", "*)"}], "\n", "}"}]}]}], ";"}], 
  "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{"produces", " ", "the", " ", 
    RowBox[{"(", 
     RowBox[{"2", "x2"}], ")"}], " ", "SU", 
    RowBox[{"(", "2", ")"}], " ", "matrix"}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{"FullSimplify", "[", 
   RowBox[{
    RowBox[{"U", "[", 
     RowBox[{
      RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ", 
      "\[Phi]"}], "]"}], ",", " ", 
    RowBox[{"Assumptions", " ", "->", " ", 
     RowBox[{"{", 
      RowBox[{
       RowBox[{"F", "[", "r", "]"}], " ", "\[Element]", " ", "Reals"}], 
      "}"}]}]}], "]"}], "\n", "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{
    RowBox[{"Ud", "[", 
     RowBox[{
      RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", 
      ",", " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
    RowBox[{"Simplify", "[", 
     RowBox[{
      RowBox[{"ComplexExpand", "[", 
       RowBox[{"ConjugateTranspose", "[", 
        RowBox[{"U", "[", 
         RowBox[{
         "J", ",", " ", "r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], 
         "]"}], "]"}], "]"}], ",", " ", "\n", "   ", 
      RowBox[{"Assumptions", " ", "->", " ", 
       RowBox[{"{", 
        RowBox[{
         RowBox[{"r", " ", "\[Element]", " ", "Reals"}], ",", " ", 
         RowBox[{
          RowBox[{"F", "[", "r", "]"}], " ", "\[Element]", " ", "Reals"}], 
         ",", " ", 
         RowBox[{"0", " ", "<=", " ", "\[Theta]", " ", "<=", " ", "\[Pi]"}], 
         ",", " ", 
         RowBox[{"0", " ", "<=", " ", "\[Phi]", " ", "<=", " ", 
          RowBox[{"2", " ", "\[Pi]"}]}]}], "}"}]}]}], "]"}]}], ";"}], "\n", 
  "   "}], "\n", 
 RowBox[{
  RowBox[{"FullSimplify", "[", 
   RowBox[{
    RowBox[{"Ud", "[", 
     RowBox[{
      RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ", 
      "\[Phi]"}], "]"}], ",", " ", 
    RowBox[{"Assumptions", " ", "->", " ", 
     RowBox[{"{", 
      RowBox[{
       RowBox[{
        RowBox[{"F", "[", "r", "]"}], " ", "\[Element]", " ", "Reals"}], ",", 
       " ", 
       RowBox[{"0", " ", "<=", " ", "\[Theta]", " ", "<=", " ", "\[Pi]"}], 
       ",", " ", 
       RowBox[{"0", " ", "<=", " ", "\[Phi]", " ", "<=", " ", 
        RowBox[{"2", " ", "\[Pi]"}]}]}], "}"}]}]}], "]"}], "\n"}], "\n", 
 RowBox[{
  RowBox[{"dU", " ", "=", " ", 
   RowBox[{"partial", "[", 
    RowBox[{"U", "[", 
     RowBox[{
      RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ", 
      "\[Phi]"}], "]"}], "]"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"dUd", " ", "=", " ", 
    RowBox[{"partial", "[", 
     RowBox[{"Ud", "[", 
      RowBox[{
       RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ",
        "\[Phi]"}], "]"}], "]"}]}], ";"}], "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"y", "=", " ", 
    RowBox[{"Sum", "[", 
     RowBox[{
      RowBox[{
       RowBox[{"inverse", "[", 
        RowBox[{"[", 
         RowBox[{"i", ",", " ", "j"}], "]"}], "]"}], "*", " ", 
       RowBox[{"Dot", "[", 
        RowBox[{
         RowBox[{"dU", "[", 
          RowBox[{"[", "i", "]"}], "]"}], ",", " ", 
         RowBox[{"dUd", "[", 
          RowBox[{"[", "j", "]"}], "]"}]}], "]"}]}], ",", " ", 
      RowBox[{"{", 
       RowBox[{"i", ",", " ", "1", ",", " ", "3"}], "}"}], ",", " ", 
      RowBox[{"{", 
       RowBox[{"j", ",", " ", "1", ",", " ", "3"}], "}"}]}], "]"}]}], ";"}], 
  "\n"}], "\n", 
 RowBox[{
  RowBox[{"result", " ", "=", " ", 
   RowBox[{
    RowBox[{"Tr", "[", "y", "]"}], " ", "//", " ", "FullSimplify"}]}], 
  "\n"}], "\n", 
 RowBox[{
  RowBox[{"result", " ", "/.", " ", 
   RowBox[{
    RowBox[{"2", " ", "-", " ", 
     RowBox[{"2", " ", 
      RowBox[{"Cos", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}]}]}], " ", "->", " ", 
    RowBox[{"4", " ", 
     RowBox[{
      RowBox[{"Sin", "[", 
       RowBox[{
        RowBox[{"F", "[", "r", "]"}], "/", "2"}], "]"}], "^", "2"}]}]}]}], 
  " ", "//", " ", "Simplify"}], "\n"}], "Code",
 CellChangeTimes->{
  3.9900819321784067`*^9, {3.990082347015142*^9, 3.9900823889643517`*^9}, 
   3.990082440591016*^9, 3.990082659977859*^9, {3.990082765904209*^9, 
   3.990082821418363*^9}, {3.9900828833325653`*^9, 3.990082900277603*^9}, {
   3.990082940148655*^9, 3.990082950287697*^9}, {3.9900830219341297`*^9, 
   3.990083079486478*^9}, {3.99008314146528*^9, 3.990083236393652*^9}, {
   3.990083302093438*^9, 3.990083337042034*^9}},
 CellLabel->
  "In[2579]:=",ExpressionUUID->"555c1727-108a-420c-b0aa-7cc77b198566"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"Cos", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}], "+", 
      RowBox[{"\[ImaginaryI]", " ", 
       RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
       RowBox[{"Sin", "[", 
        FractionBox[
         RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], ",", 
     RowBox[{
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{"\[ImaginaryI]", " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "+", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{"\[ImaginaryI]", " ", 
      SuperscriptBox["\[ExponentialE]", 
       RowBox[{"\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], ",", 
     RowBox[{
      RowBox[{"Cos", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}], "-", 
      RowBox[{"\[ImaginaryI]", " ", 
       RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
       RowBox[{"Sin", "[", 
        FractionBox[
         RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}]}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{
  3.9900819335269737`*^9, {3.990082381600234*^9, 3.9900823915765877`*^9}, 
   3.9900826609896917`*^9, {3.990082775502303*^9, 3.99008282415959*^9}, {
   3.990082897998975*^9, 3.9900829018945513`*^9}, {3.990082945281021*^9, 
   3.9900829518407593`*^9}, {3.990083065508678*^9, 3.990083080464171*^9}, 
   3.9900831979979773`*^9, 3.990083238143955*^9, {3.990083307154484*^9, 
   3.99008333785845*^9}},
 CellLabel->
  "Out[2582]=",ExpressionUUID->"c575bbf6-17ec-4f65-bf40-a40250040e98"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"Cos", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}], "-", 
      RowBox[{"\[ImaginaryI]", " ", 
       RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
       RowBox[{"Sin", "[", 
        FractionBox[
         RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], ",", 
     RowBox[{
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "-", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "+", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], ",", 
     RowBox[{
      RowBox[{"Cos", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}], "+", 
      RowBox[{"\[ImaginaryI]", " ", 
       RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
       RowBox[{"Sin", "[", 
        FractionBox[
         RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}]}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{
  3.9900819335269737`*^9, {3.990082381600234*^9, 3.9900823915765877`*^9}, 
   3.9900826609896917`*^9, {3.990082775502303*^9, 3.99008282415959*^9}, {
   3.990082897998975*^9, 3.9900829018945513`*^9}, {3.990082945281021*^9, 
   3.9900829518407593`*^9}, {3.990083065508678*^9, 3.990083080464171*^9}, 
   3.9900831979979773`*^9, 3.990083238143955*^9, {3.990083307154484*^9, 
   3.990083337876073*^9}},
 CellLabel->
  "Out[2584]=",ExpressionUUID->"cadd30d1-8353-4f71-a0f9-43353ee8df78"],

Cell[BoxData[
 RowBox[{
  FractionBox[
   RowBox[{"2", "-", 
    RowBox[{"2", " ", 
     RowBox[{"Cos", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}]}]}], 
   SuperscriptBox["r", "2"]], "+", 
  RowBox[{
   FractionBox["1", "2"], " ", 
   SuperscriptBox[
    RowBox[{
     SuperscriptBox["F", "\[Prime]",
      MultilineFunction->None], "[", "r", "]"}], "2"]}]}]], "Output",
 CellChangeTimes->{
  3.9900819335269737`*^9, {3.990082381600234*^9, 3.9900823915765877`*^9}, 
   3.9900826609896917`*^9, {3.990082775502303*^9, 3.99008282415959*^9}, {
   3.990082897998975*^9, 3.9900829018945513`*^9}, {3.990082945281021*^9, 
   3.9900829518407593`*^9}, {3.990083065508678*^9, 3.990083080464171*^9}, 
   3.9900831979979773`*^9, 3.990083238143955*^9, {3.990083307154484*^9, 
   3.990083337891069*^9}},
 CellLabel->
  "Out[2588]=",ExpressionUUID->"7335d75d-13cc-4b71-8620-49dab1591728"],

Cell[BoxData[
 RowBox[{
  FractionBox[
   RowBox[{"4", " ", 
    SuperscriptBox[
     RowBox[{"Sin", "[", 
      FractionBox[
       RowBox[{"F", "[", "r", "]"}], "2"], "]"}], "2"]}], 
   SuperscriptBox["r", "2"]], "+", 
  RowBox[{
   FractionBox["1", "2"], " ", 
   SuperscriptBox[
    RowBox[{
     SuperscriptBox["F", "\[Prime]",
      MultilineFunction->None], "[", "r", "]"}], "2"]}]}]], "Output",
 CellChangeTimes->{
  3.9900819335269737`*^9, {3.990082381600234*^9, 3.9900823915765877`*^9}, 
   3.9900826609896917`*^9, {3.990082775502303*^9, 3.99008282415959*^9}, {
   3.990082897998975*^9, 3.9900829018945513`*^9}, {3.990082945281021*^9, 
   3.9900829518407593`*^9}, {3.990083065508678*^9, 3.990083080464171*^9}, 
   3.9900831979979773`*^9, 3.990083238143955*^9, {3.990083307154484*^9, 
   3.990083337893359*^9}},
 CellLabel->
  "Out[2589]=",ExpressionUUID->"7e560d4c-3c49-49a8-b8b9-9ebe8e5fab4f"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[{
 RowBox[{
  RowBox[{
   RowBox[{"$Assumptions", " ", "=", " ", 
    RowBox[{"{", 
     RowBox[{
      RowBox[{"r", " ", "\[Element]", " ", "Reals"}], ",", " ", 
      RowBox[{
       RowBox[{"F", "[", "r", "]"}], " ", "\[Element]", " ", "Reals"}], ",", 
      " ", 
      RowBox[{"0", " ", "<=", " ", "\[Theta]", " ", "<=", " ", "\[Pi]"}], ",",
       " ", 
      RowBox[{"0", " ", "<=", " ", "\[Phi]", " ", "<=", " ", 
       RowBox[{"2", " ", "\[Pi]"}]}]}], "}"}]}], ";"}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{
    "Since", " ", "rhat", " ", "depends", " ", "on", " ", "\[Theta]"}], ",", 
    " ", 
    RowBox[{"\[Phi]", " ", "and", " ", "not", " ", "r"}], ",", " ", 
    RowBox[{"we", " ", 
     RowBox[{"have", ":"}]}]}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"UrFast", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"\[ImaginaryI]", " ", 
    RowBox[{
     RowBox[{"F", "'"}], "[", "r", "]"}], " ", 
    RowBox[{"Sum", "[", 
     RowBox[{
      RowBox[{
       RowBox[{"rhat", "[", 
        RowBox[{"[", "i", "]"}], "]"}], " ", 
       RowBox[{
        RowBox[{"Spin", "[", "J", "]"}], "[", 
        RowBox[{"[", "i", "]"}], "]"}]}], ",", " ", 
      RowBox[{"{", 
       RowBox[{"i", ",", " ", "3"}], "}"}]}], "]"}], " ", 
    RowBox[{"MatrixExp", "[", 
     RowBox[{"\[ImaginaryI]", " ", 
      RowBox[{"F", "[", "r", "]"}], " ", 
      RowBox[{"Sum", "[", 
       RowBox[{
        RowBox[{
         RowBox[{"rhat", "[", 
          RowBox[{"[", "i", "]"}], "]"}], " ", 
         RowBox[{
          RowBox[{"Spin", "[", "J", "]"}], "[", 
          RowBox[{"[", "i", "]"}], "]"}]}], ",", " ", 
        RowBox[{"{", 
         RowBox[{"i", ",", " ", "3"}], "}"}]}], "]"}]}], "]"}]}]}], "\n", 
  "\n", 
  RowBox[{"(*", 
   RowBox[{"Symbolic", " ", "derivative", " ", "for", " ", "comparison"}], 
   "*)"}]}], "\n", 
 RowBox[{
  RowBox[{"Ur", " ", "=", " ", 
   RowBox[{
    RowBox[{"D", "[", 
     RowBox[{
      RowBox[{"U", "[", 
       RowBox[{
        RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
        " ", "\[Phi]"}], "]"}], ",", " ", "r"}], "]"}], " ", "//", " ", 
    "FullSimplify"}]}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{"UFast", ":", " ", 
    RowBox[{
    "avoids", " ", "repeated", " ", "simplifications", " ", "of", " ", 
     "MatrixExp"}]}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{"UFast", "[", 
   RowBox[{
    RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",", 
    " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
  RowBox[{"MatrixExp", "[", 
   RowBox[{"\[ImaginaryI]", " ", 
    RowBox[{"F", "[", "r", "]"}], " ", 
    RowBox[{"Sum", "[", 
     RowBox[{
      RowBox[{
       RowBox[{"rhat", "[", 
        RowBox[{"[", "i", "]"}], "]"}], " ", 
       RowBox[{
        RowBox[{"Spin", "[", "J", "]"}], "[", 
        RowBox[{"[", "i", "]"}], "]"}]}], ",", " ", 
      RowBox[{"{", 
       RowBox[{"i", ",", " ", "3"}], "}"}]}], "]"}]}], "]"}]}], "\n", 
 RowBox[{"U\[Theta]", " ", "=", " ", 
  RowBox[{
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UFast", "[", 
      RowBox[{
       RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ",
        "\[Phi]"}], "]"}], ",", " ", "\[Theta]"}], "]"}], " ", "//", " ", 
   "FullSimplify"}]}], "\n", 
 RowBox[{
  RowBox[{"U\[Phi]", " ", "=", " ", 
   RowBox[{
    RowBox[{"D", "[", 
     RowBox[{
      RowBox[{"UFast", "[", 
       RowBox[{
        RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
        " ", "\[Phi]"}], "]"}], ",", " ", "\[Phi]"}], "]"}], " ", "//", " ", 
    "FullSimplify"}]}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{"Ur", ",", " ", "U\[Theta]", ",", " ", 
    RowBox[{"U\[Phi]", " ", "are", " ", "components", " ", "of", " ", 
     RowBox[{"\[PartialD]", "_i"}], " ", "U"}]}], "*)"}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"We", " ", 
     RowBox[{"can", "'"}], "t", " ", "turn", " ", "these", " ", "variables", 
     " ", "into", " ", 
     RowBox[{"functions", ".", "\n", "If"}], " ", "we", " ", 
     RowBox[{"don", "'"}], "t", " ", "give", " ", "this", " ", "command"}], 
    ",", " ", 
    RowBox[{
     RowBox[{
     "then", " ", "Mathematica", " ", "sees", " ", "these", " ", 
      "expressions", " ", "like", " ", 
      RowBox[{"this", ":", " ", 
       RowBox[{
        RowBox[{"(", 
         RowBox[{"Plus", "[", "...", "]"}], ")"}], "[", 
        RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}]}]}],
      " ", ":=", " ", 
     RowBox[{"...", "\n", 
      RowBox[{"where", ",", " ", 
       RowBox[{
        RowBox[{"U\[Theta]", " ", "==", " ", 
         RowBox[{
          RowBox[{"{", 
           RowBox[{
            RowBox[{"{", 
             RowBox[{
              RowBox[{"a", "+", "b"}], ",", " ", 
              RowBox[{"c", "+", "d"}]}], "}"}], ",", " ", 
            RowBox[{"{", 
             RowBox[{
              RowBox[{"e", "+", "f"}], ",", " ", 
              RowBox[{"g", "+", "h"}]}], "}"}]}], "}"}], " ", 
          RowBox[{"Plus", "[", "...", "]"}]}]}], "=", " ", 
        RowBox[{"each", " ", "entry", " ", "in", " ", "U\[Theta]"}]}], ",", 
       " ", "Ur", ",", " ", "U\[Phi]"}]}]}]}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Clear", "[", 
    RowBox[{"Ur", ",", " ", "U\[Theta]", ",", " ", "U\[Phi]"}], "]"}], ";"}], 
  "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Ur", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"U", "[", 
      RowBox[{
       RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ",
        "\[Phi]"}], "]"}], ",", " ", "r"}], "]"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"U\[Theta]", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UFast", "[", 
      RowBox[{
       RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ",
        "\[Phi]"}], "]"}], ",", " ", "\[Theta]"}], "]"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"U\[Phi]", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UFast", "[", 
      RowBox[{
       RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ",
        "\[Phi]"}], "]"}], ",", " ", "\[Phi]"}], "]"}]}], 
  ";"}], "\n"}], "Code",
 CellChangeTimes->{{3.990083506690345*^9, 3.9900835075113277`*^9}, {
  3.990087331072048*^9, 3.990087392765059*^9}, {3.99008743827054*^9, 
  3.9900875469088593`*^9}, {3.990087578071105*^9, 3.99008757953546*^9}, {
  3.9900876352868023`*^9, 3.990087706259166*^9}, {3.990087752825385*^9, 
  3.990087813436633*^9}, {3.99008787968664*^9, 3.9900880229806423`*^9}},
 CellLabel->
  "In[2599]:=",ExpressionUUID->"f4f9eb2d-ddc9-4810-991c-a3976e85df0c"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      FractionBox["1", "2"], " ", "\[ImaginaryI]", " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
         RowBox[{"Cos", "[", 
          FractionBox[
           RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], "+", 
        RowBox[{"\[ImaginaryI]", " ", 
         RowBox[{"Sin", "[", 
          FractionBox[
           RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}], ",", 
     RowBox[{
      FractionBox["1", "2"], " ", 
      RowBox[{"Cos", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{"\[ImaginaryI]", " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "+", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      FractionBox["1", "2"], " ", "\[ImaginaryI]", " ", 
      SuperscriptBox["\[ExponentialE]", 
       RowBox[{"\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
      RowBox[{"Cos", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}], ",", 
     RowBox[{
      FractionBox["1", "2"], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
         RowBox[{"Cos", "[", 
          FractionBox[
           RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], "-", 
        RowBox[{"Sin", "[", 
         FractionBox[
          RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}]}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{3.9900875981423817`*^9, 3.990087720668909*^9, 
  3.990088033587186*^9},
 CellLabel->
  "Out[2601]=",ExpressionUUID->"5a6ce7e9-81d6-4882-b83d-3afdada5b2f3"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"-", "\[ImaginaryI]"}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], ",", 
     RowBox[{
      RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{"\[ImaginaryI]", " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "+", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{"\[ImaginaryI]", " ", 
      SuperscriptBox["\[ExponentialE]", 
       RowBox[{"\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
      RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], ",", 
     RowBox[{"\[ImaginaryI]", " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{3.9900875981423817`*^9, 3.990087720668909*^9, 
  3.9900880336016293`*^9},
 CellLabel->
  "Out[2603]=",ExpressionUUID->"dae3b23a-d32d-47b3-8ba7-030a51fef0e4"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{"0", ",", 
     RowBox[{
      SuperscriptBox["\[ExponentialE]", 
       RowBox[{
        RowBox[{"-", "\[ImaginaryI]"}], " ", "\[Phi]"}]], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"-", 
       SuperscriptBox["\[ExponentialE]", 
        RowBox[{"\[ImaginaryI]", " ", "\[Phi]"}]]}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], ",", "0"}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{3.9900875981423817`*^9, 3.990087720668909*^9, 
  3.9900880336039047`*^9},
 CellLabel->
  "Out[2604]=",ExpressionUUID->"b9a95a44-3016-43d9-8d6f-8629b17ae9fe"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[{
 RowBox[{
  RowBox[{
   RowBox[{"$Assumptions", " ", "=", " ", 
    RowBox[{"{", 
     RowBox[{
      RowBox[{"r", " ", "\[Element]", " ", "Reals"}], ",", " ", 
      RowBox[{
       RowBox[{"F", "[", "r", "]"}], " ", "\[Element]", " ", "Reals"}], ",", 
      " ", 
      RowBox[{"0", " ", "<=", " ", "\[Theta]", " ", "<=", " ", "\[Pi]"}], ",",
       " ", 
      RowBox[{"0", " ", "<=", " ", "\[Phi]", " ", "<=", " ", 
       RowBox[{"2", " ", "\[Pi]"}]}]}], "}"}]}], ";"}], "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Ud", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"ConjugateTranspose", "[", 
    RowBox[{"U", "[", 
     RowBox[{
      RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ", 
      "\[Phi]"}], "]"}], "]"}]}], "\n", 
  RowBox[{"(*", 
   RowBox[{"Explicit", " ", "exponential", " ", "form", " ", "of", " ", 
    RowBox[{"Udagggar", ":"}]}], " ", "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"UdFast", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"MatrixExp", "[", 
    RowBox[{
     RowBox[{"-", " ", "\[ImaginaryI]"}], " ", 
     RowBox[{"F", "[", "r", "]"}], " ", 
     RowBox[{"Sum", "[", 
      RowBox[{
       RowBox[{
        RowBox[{"rhat", "[", 
         RowBox[{"[", "i", "]"}], "]"}], " ", 
        RowBox[{
         RowBox[{"Spin", "[", "J", "]"}], "[", 
         RowBox[{"[", "i", "]"}], "]"}]}], ",", " ", 
       RowBox[{"{", 
        RowBox[{"i", ",", " ", "3"}], "}"}]}], "]"}]}], "]"}]}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{"Radial", " ", "derivative"}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{"UdrFast", "[", 
   RowBox[{
    RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",", 
    " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
  RowBox[{
   RowBox[{"-", "\[ImaginaryI]"}], " ", 
   RowBox[{
    RowBox[{"F", "'"}], "[", "r", "]"}], " ", 
   RowBox[{"Sum", "[", 
    RowBox[{
     RowBox[{
      RowBox[{"rhat", "[", 
       RowBox[{"[", "i", "]"}], "]"}], " ", 
      RowBox[{
       RowBox[{"Spin", "[", "J", "]"}], "[", 
       RowBox[{"[", "i", "]"}], "]"}]}], ",", " ", 
     RowBox[{"{", 
      RowBox[{"i", ",", " ", "3"}], "}"}]}], "]"}], " ", 
   RowBox[{"MatrixExp", "[", 
    RowBox[{
     RowBox[{"-", " ", "\[ImaginaryI]"}], " ", 
     RowBox[{"F", "[", "r", "]"}], " ", 
     RowBox[{"Sum", "[", 
      RowBox[{
       RowBox[{
        RowBox[{"rhat", "[", 
         RowBox[{"[", "i", "]"}], "]"}], " ", 
        RowBox[{
         RowBox[{"Spin", "[", "J", "]"}], "[", 
         RowBox[{"[", "i", "]"}], "]"}]}], ",", " ", 
       RowBox[{"{", 
        RowBox[{"i", ",", " ", "3"}], "}"}]}], "]"}]}], "]"}]}]}], "\n", 
 RowBox[{
  RowBox[{"Udr", " ", "=", " ", 
   RowBox[{
    RowBox[{"D", "[", 
     RowBox[{
      RowBox[{"UdFast", "[", 
       RowBox[{
        RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
        " ", "\[Phi]"}], "]"}], ",", " ", "r"}], "]"}], " ", "//", " ", 
    "FullSimplify"}]}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"Angular", " ", "derivatives", "\n", "Here"}], ",", " ", 
    RowBox[{
     RowBox[{"F", "[", "r", "]"}], " ", "is", " ", "constant", " ", "since", 
     " ", "rhat", " ", "depends", " ", "on", " ", "\[Theta]", " ", "and", " ",
      "\[Phi]"}]}], "*)"}]}], "\n", 
 RowBox[{"Ud\[Theta]", " ", "=", " ", 
  RowBox[{
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UdFast", "[", 
      RowBox[{
       RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ",
        "\[Phi]"}], "]"}], ",", " ", "\[Theta]"}], "]"}], " ", "//", " ", 
   "FullSimplify"}]}], "\n", 
 RowBox[{
  RowBox[{"Ud\[Phi]", " ", "=", " ", 
   RowBox[{
    RowBox[{"D", "[", 
     RowBox[{
      RowBox[{"UdFast", "[", 
       RowBox[{
        RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
        " ", "\[Phi]"}], "]"}], ",", " ", "\[Phi]"}], "]"}], " ", "//", " ", 
    "FullSimplify"}]}], "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Clear", "[", 
    RowBox[{"Udr", ",", " ", "Ud\[Theta]", ",", " ", "Ud\[Phi]"}], "]"}], 
   ";"}], "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Udr", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"UdrFast", "[", 
    RowBox[{
     RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ", 
     "\[Phi]"}], "]"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Ud\[Theta]", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UdFast", "[", 
      RowBox[{
       RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ",
        "\[Phi]"}], "]"}], ",", " ", "\[Theta]"}], "]"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Ud\[Phi]", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UdFast", "[", 
      RowBox[{
       RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", " ",
        "\[Phi]"}], "]"}], ",", " ", "\[Phi]"}], "]"}]}], 
  ";"}], "\n"}], "Code",
 CellChangeTimes->{{3.990088064291894*^9, 3.9900882217185583`*^9}, {
  3.990088265526726*^9, 3.990088266276641*^9}, {3.990088301813963*^9, 
  3.990088349948728*^9}, {3.990088410496149*^9, 3.99008846920043*^9}},
 CellLabel->
  "In[2621]:=",ExpressionUUID->"9c3c3ff9-5834-4e45-9e8b-267528eb65a6"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      FractionBox["1", "2"], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
         RowBox[{"Cos", "[", 
          FractionBox[
           RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], "-", 
        RowBox[{"Sin", "[", 
         FractionBox[
          RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}], ",", 
     RowBox[{
      RowBox[{"-", 
       FractionBox["1", "2"]}], " ", "\[ImaginaryI]", " ", 
      SuperscriptBox["\[ExponentialE]", 
       RowBox[{
        RowBox[{"-", "\[ImaginaryI]"}], " ", "\[Phi]"}]], " ", 
      RowBox[{"Cos", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      FractionBox["1", "2"], " ", 
      RowBox[{"Cos", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "+", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}], ",", 
     RowBox[{
      FractionBox["1", "2"], " ", "\[ImaginaryI]", " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
         RowBox[{"Cos", "[", 
          FractionBox[
           RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], "+", 
        RowBox[{"\[ImaginaryI]", " ", 
         RowBox[{"Sin", "[", 
          FractionBox[
           RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}]}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{3.9900883203432007`*^9, 3.990088351719327*^9, 
  3.9900884711305227`*^9},
 CellLabel->
  "Out[2625]=",ExpressionUUID->"965d42e0-6b4d-4eb8-b3e3-faad03c792cf"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{
     RowBox[{"\[ImaginaryI]", " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], ",", 
     RowBox[{
      RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "-", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "+", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], ",", 
     RowBox[{
      RowBox[{"-", "\[ImaginaryI]"}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{3.9900883203432007`*^9, 3.990088351719327*^9, 
  3.990088471156328*^9},
 CellLabel->
  "Out[2626]=",ExpressionUUID->"badea9dc-2ca5-4c7b-a5fb-687d99313c93"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{"0", ",", 
     RowBox[{
      RowBox[{"-", 
       SuperscriptBox["\[ExponentialE]", 
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", "\[Phi]"}]]}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      SuperscriptBox["\[ExponentialE]", 
       RowBox[{"\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       FractionBox[
        RowBox[{"F", "[", "r", "]"}], "2"], "]"}]}], ",", "0"}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{3.9900883203432007`*^9, 3.990088351719327*^9, 
  3.990088471161188*^9},
 CellLabel->
  "Out[2627]=",ExpressionUUID->"c78c597d-30c2-46f4-b6c0-6e2e30ac54c7"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[{
 RowBox[{
  RowBox[{
   RowBox[{"$Assumptions", " ", "=", " ", 
    RowBox[{"{", 
     RowBox[{
      RowBox[{"r", " ", "\[Element]", " ", "Reals"}], ",", " ", 
      RowBox[{
       RowBox[{"F", "[", "r", "]"}], " ", "\[Element]", " ", "Reals"}], ",", 
      " ", 
      RowBox[{"0", " ", "<=", " ", "\[Theta]", " ", "<=", " ", "\[Pi]"}], ",",
       " ", 
      RowBox[{"0", " ", "<=", " ", "\[Phi]", " ", "<=", " ", 
       RowBox[{"2", " ", "\[Pi]"}]}]}], "}"}]}], ";"}], "\n"}], "\n", 
 RowBox[{
  RowBox[{"F\[Theta]\[Phi]", " ", "=", " ", 
   RowBox[{
    RowBox[{
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Ud\[Phi]", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}], ".", " ", 
       RowBox[{"U\[Theta]", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}]}], ")"}], " ", "-", " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Ud\[Theta]", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}], ".", " ", 
       RowBox[{"U\[Phi]", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}]}], ")"}]}], " ", "//", " ", 
    "FullSimplify"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{"Tr", "[", "F\[Theta]\[Phi]", "]"}], ";"}], "\n", 
 RowBox[{"F\[Theta]\[Phi]T", " ", "=", " ", 
  RowBox[{
   RowBox[{"Tr", "[", 
    RowBox[{"F\[Theta]\[Phi]", ".", "F\[Theta]\[Phi]"}], "]"}], " ", "//", 
   "FullSimplify"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"F\[Theta]\[Phi]Simplified", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{"2", " ", "I", " ", 
    RowBox[{
     RowBox[{"Sin", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}], " ", 
    RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
    RowBox[{"(", 
     RowBox[{"Sum", "[", 
      RowBox[{
       RowBox[{
        RowBox[{"rhat", "[", 
         RowBox[{"[", "i", "]"}], "]"}], " ", 
        RowBox[{
         RowBox[{"Spin", "[", "J", "]"}], "[", 
         RowBox[{"[", "i", "]"}], "]"}]}], ",", " ", 
       RowBox[{"{", 
        RowBox[{"i", ",", " ", "3"}], "}"}]}], "]"}], ")"}]}]}], "\n"}], "\n", 
 RowBox[{
  RowBox[{"F\[Phi]r", " ", "=", " ", 
   RowBox[{
    RowBox[{
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Udr", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}], ".", " ", 
       RowBox[{"U\[Phi]", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}]}], ")"}], " ", "-", " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Ud\[Phi]", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}], ".", " ", 
       RowBox[{"Ur", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}]}], ")"}]}], " ", "//", " ", 
    "FullSimplify"}]}], ";"}], "\n", 
 RowBox[{"F\[Phi]rT", " ", "=", " ", 
  RowBox[{
   RowBox[{"Tr", "[", 
    RowBox[{"F\[Phi]r", ".", " ", "F\[Phi]r"}], "]"}], " ", "//", " ", 
   "FullSimplify"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"F\[Phi]rSimplified", "[", 
    RowBox[{
     RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",",
      " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
   RowBox[{
    RowBox[{"-", " ", "2"}], " ", "I", " ", 
    RowBox[{"Cos", "[", 
     RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
    RowBox[{"Sin", "[", 
     RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
    RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
    RowBox[{
     RowBox[{"F", "'"}], "[", "r", "]"}], " ", 
    RowBox[{"(", 
     RowBox[{"Sum", "[", 
      RowBox[{
       RowBox[{
        RowBox[{"rhat", "[", 
         RowBox[{"[", "i", "]"}], "]"}], " ", 
        RowBox[{
         RowBox[{"Spin", "[", "J", "]"}], "[", 
         RowBox[{"[", "i", "]"}], "]"}]}], ",", " ", 
       RowBox[{"{", 
        RowBox[{"i", ",", " ", "3"}], "}"}]}], "]"}], ")"}]}]}], "\n"}], "\n", 
 RowBox[{
  RowBox[{"Fr\[Theta]", " ", "=", " ", 
   RowBox[{
    RowBox[{
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Ud\[Theta]", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}], ".", " ", 
       RowBox[{"Ur", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}]}], ")"}], " ", "-", " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Udr", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}], ".", " ", 
       RowBox[{"U\[Theta]", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}]}], ")"}]}], " ", "//", " ", 
    "FullSimplify"}]}], ";"}], "\n", 
 RowBox[{"Fr\[Theta]T", " ", "=", " ", 
  RowBox[{
   RowBox[{"Tr", "[", 
    RowBox[{"Fr\[Theta]", ".", " ", "Fr\[Theta]"}], "]"}], " ", "//", " ", 
   "FullSimplify"}]}], "\n", 
 RowBox[{
  RowBox[{"Fr\[Theta]Simplified", "[", 
   RowBox[{
    RowBox[{"J_", "?", "SpinQ"}], ",", " ", "r_", ",", " ", "\[Theta]_", ",", 
    " ", "\[Phi]_"}], "]"}], " ", ":=", " ", 
  RowBox[{
   RowBox[{"-", " ", "2"}], " ", "I", " ", 
   RowBox[{"Cos", "[", 
    RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
   RowBox[{"Sin", "[", 
    RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
   RowBox[{
    RowBox[{"F", "'"}], "[", "r", "]"}], " ", 
   RowBox[{"(", 
    RowBox[{"Sum", "[", 
     RowBox[{
      RowBox[{
       RowBox[{"rhat", "[", 
        RowBox[{"[", "i", "]"}], "]"}], " ", 
       RowBox[{
        RowBox[{"Spin", "[", "J", "]"}], "[", 
        RowBox[{"[", "i", "]"}], "]"}]}], ",", " ", 
      RowBox[{"{", 
       RowBox[{"i", ",", " ", "3"}], "}"}]}], "]"}], ")"}]}]}]}], "Code",
 CellChangeTimes->{{3.990088493705595*^9, 3.9900885229989843`*^9}, {
  3.990088583152337*^9, 3.990088680950028*^9}, {3.990088761470811*^9, 
  3.9900888503752937`*^9}, {3.990089085219645*^9, 3.990089129624106*^9}, {
  3.990089219247264*^9, 3.99008923363983*^9}, {3.9900893256075974`*^9, 
  3.990089330655271*^9}},
 CellLabel->
  "In[2687]:=",ExpressionUUID->"37ef5cb7-4fde-479d-be10-689423eac690"],

Cell[BoxData[
 RowBox[{
  RowBox[{"-", "8"}], " ", 
  SuperscriptBox[
   RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"], " ", 
  SuperscriptBox[
   RowBox[{"Sin", "[", 
    FractionBox[
     RowBox[{"F", "[", "r", "]"}], "2"], "]"}], "4"]}]], "Output",
 CellChangeTimes->{3.990088557485928*^9, 3.990088685868108*^9, 
  3.990088863586227*^9, 3.990089136378179*^9, 3.9900892360368032`*^9, 
  3.9900894242819*^9, 3.990089607509869*^9},
 CellLabel->
  "Out[2690]=",ExpressionUUID->"b329b807-e4b7-42ec-94fa-59cbe1457a25"],

Cell[BoxData[
 RowBox[{
  FractionBox["1", "64"], " ", 
  SuperscriptBox["\[ExponentialE]", 
   RowBox[{
    RowBox[{"-", "2"}], " ", "\[ImaginaryI]", " ", 
    RowBox[{"F", "[", "r", "]"}]}]], " ", 
  SuperscriptBox[
   RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"], " ", 
  RowBox[{"(", 
   RowBox[{
    RowBox[{"2", " ", 
     SuperscriptBox[
      RowBox[{"(", 
       RowBox[{
        RowBox[{"-", "1"}], "+", 
        SuperscriptBox["\[ExponentialE]", 
         RowBox[{"2", " ", "\[ImaginaryI]", " ", 
          RowBox[{"F", "[", "r", "]"}]}]]}], ")"}], "2"], " ", 
     SuperscriptBox[
      RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"]}], "-", 
    RowBox[{"4", " ", 
     SuperscriptBox[
      RowBox[{"(", 
       RowBox[{
        RowBox[{"-", "1"}], "+", 
        SuperscriptBox["\[ExponentialE]", 
         RowBox[{"\[ImaginaryI]", " ", 
          RowBox[{"F", "[", "r", "]"}]}]]}], ")"}], "3"], " ", 
     RowBox[{"(", 
      RowBox[{"1", "+", 
       SuperscriptBox["\[ExponentialE]", 
        RowBox[{"\[ImaginaryI]", " ", 
         RowBox[{"F", "[", "r", "]"}]}]]}], ")"}], " ", 
     RowBox[{"Cos", "[", "\[Phi]", "]"}], " ", 
     SuperscriptBox[
      RowBox[{"Sin", "[", "\[Theta]", "]"}], "3"]}], "+", 
    RowBox[{
     SuperscriptBox["\[ExponentialE]", 
      RowBox[{
       RowBox[{"-", "2"}], " ", "\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
     RowBox[{"(", 
      RowBox[{"1", "+", 
       SuperscriptBox["\[ExponentialE]", 
        RowBox[{"4", " ", "\[ImaginaryI]", " ", "\[Phi]"}]]}], ")"}], " ", 
     SuperscriptBox[
      RowBox[{"(", 
       RowBox[{
        RowBox[{"-", "1"}], "+", 
        SuperscriptBox["\[ExponentialE]", 
         RowBox[{"\[ImaginaryI]", " ", 
          RowBox[{"F", "[", "r", "]"}]}]]}], ")"}], "4"], " ", 
     SuperscriptBox[
      RowBox[{"Sin", "[", "\[Theta]", "]"}], "4"]}], "-", 
    RowBox[{
     FractionBox["1", "4"], " ", 
     SuperscriptBox[
      RowBox[{"(", 
       RowBox[{
        RowBox[{"-", "1"}], "+", 
        SuperscriptBox["\[ExponentialE]", 
         RowBox[{"\[ImaginaryI]", " ", 
          RowBox[{"F", "[", "r", "]"}]}]]}], ")"}], "2"], " ", 
     RowBox[{"(", 
      RowBox[{"3", "-", 
       RowBox[{"4", " ", 
        RowBox[{"Cos", "[", 
         RowBox[{"2", " ", "\[Theta]"}], "]"}]}], "+", 
       RowBox[{"Cos", "[", 
        RowBox[{"4", " ", "\[Theta]"}], "]"}], "-", 
       RowBox[{"2", " ", 
        SuperscriptBox["\[ExponentialE]", 
         RowBox[{"\[ImaginaryI]", " ", 
          RowBox[{"F", "[", "r", "]"}]}]], " ", 
        RowBox[{"(", 
         RowBox[{"35", "+", 
          RowBox[{"28", " ", 
           RowBox[{"Cos", "[", 
            RowBox[{"2", " ", "\[Theta]"}], "]"}]}], "+", 
          RowBox[{"Cos", "[", 
           RowBox[{"4", " ", "\[Theta]"}], "]"}]}], ")"}]}], "+", 
       RowBox[{"8", " ", 
        SuperscriptBox["\[ExponentialE]", 
         RowBox[{"2", " ", "\[ImaginaryI]", " ", 
          RowBox[{"F", "[", "r", "]"}]}]], " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", "\[Theta]", "]"}], "4"]}]}], ")"}]}]}], ")"}], 
  " ", 
  SuperscriptBox[
   RowBox[{
    SuperscriptBox["F", "\[Prime]",
     MultilineFunction->None], "[", "r", "]"}], "2"]}]], "Output",
 CellChangeTimes->{3.990088557485928*^9, 3.990088685868108*^9, 
  3.990088863586227*^9, 3.990089136378179*^9, 3.9900892360368032`*^9, 
  3.9900894242819*^9, 3.990089659288022*^9},
 CellLabel->
  "Out[2693]=",ExpressionUUID->"ab84eab9-7c39-4d4c-bfa8-0fdc09b856c1"],

Cell[BoxData[
 RowBox[{
  FractionBox["1", "256"], " ", 
  SuperscriptBox["\[ExponentialE]", 
   RowBox[{
    RowBox[{"-", "2"}], " ", "\[ImaginaryI]", " ", 
    RowBox[{"F", "[", "r", "]"}]}]], " ", 
  SuperscriptBox[
   RowBox[{"(", 
    RowBox[{
     RowBox[{"-", "1"}], "+", 
     SuperscriptBox["\[ExponentialE]", 
      RowBox[{"\[ImaginaryI]", " ", 
       RowBox[{"F", "[", "r", "]"}]}]]}], ")"}], "2"], " ", 
  RowBox[{"(", 
   RowBox[{
    RowBox[{
     RowBox[{"-", "18"}], " ", 
     SuperscriptBox[
      RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"]}], "+", 
    RowBox[{
     SuperscriptBox["\[ExponentialE]", 
      RowBox[{
       RowBox[{"-", "2"}], " ", "\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{
        RowBox[{"-", "8"}], " ", 
        SuperscriptBox["\[ExponentialE]", 
         RowBox[{"3", " ", "\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
        RowBox[{"(", 
         RowBox[{
          RowBox[{"-", "1"}], "+", 
          SuperscriptBox["\[ExponentialE]", 
           RowBox[{"2", " ", "\[ImaginaryI]", " ", 
            RowBox[{"F", "[", "r", "]"}]}]]}], ")"}], " ", 
        RowBox[{"(", 
         RowBox[{"2", "+", 
          RowBox[{"Cos", "[", 
           RowBox[{"2", " ", "\[Theta]"}], "]"}]}], ")"}], " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", "\[Theta]", "]"}], "3"]}], "-", 
       RowBox[{"4", " ", 
        SuperscriptBox[
         RowBox[{"(", 
          RowBox[{
           RowBox[{"-", "1"}], "+", 
           SuperscriptBox["\[ExponentialE]", 
            RowBox[{"\[ImaginaryI]", " ", 
             RowBox[{"F", "[", "r", "]"}]}]]}], ")"}], "2"], " ", 
        SuperscriptBox[
         RowBox[{"Cos", "[", "\[Theta]", "]"}], "2"], " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", "\[Theta]", "]"}], "4"]}], "-", 
       RowBox[{"4", " ", 
        SuperscriptBox["\[ExponentialE]", 
         RowBox[{"4", " ", "\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
        SuperscriptBox[
         RowBox[{"(", 
          RowBox[{
           RowBox[{"-", "1"}], "+", 
           SuperscriptBox["\[ExponentialE]", 
            RowBox[{"\[ImaginaryI]", " ", 
             RowBox[{"F", "[", "r", "]"}]}]]}], ")"}], "2"], " ", 
        SuperscriptBox[
         RowBox[{"Cos", "[", "\[Theta]", "]"}], "2"], " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", "\[Theta]", "]"}], "4"]}], "+", 
       RowBox[{
        FractionBox["1", "2"], " ", 
        SuperscriptBox["\[ExponentialE]", 
         RowBox[{"\[ImaginaryI]", " ", 
          RowBox[{"(", 
           RowBox[{
            RowBox[{"2", " ", "\[Phi]"}], "+", 
            RowBox[{"F", "[", "r", "]"}]}], ")"}]}]], " ", 
        RowBox[{"(", 
         RowBox[{"138", "+", 
          RowBox[{"111", " ", 
           RowBox[{"Cos", "[", 
            RowBox[{"2", " ", "\[Theta]"}], "]"}]}], "+", 
          RowBox[{"6", " ", 
           RowBox[{"Cos", "[", 
            RowBox[{"4", " ", "\[Theta]"}], "]"}]}], "+", 
          RowBox[{"Cos", "[", 
           RowBox[{"6", " ", "\[Theta]"}], "]"}], "+", 
          RowBox[{"4", " ", 
           RowBox[{"(", 
            RowBox[{"8", "-", 
             RowBox[{"8", " ", 
              RowBox[{"Cos", "[", 
               RowBox[{"2", " ", "\[Theta]"}], "]"}]}], "+", 
             RowBox[{"Cos", "[", 
              RowBox[{"4", " ", "\[Theta]"}], "]"}]}], ")"}], " ", 
           RowBox[{"Cos", "[", 
            RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
           SuperscriptBox[
            RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"]}], "-", 
          RowBox[{"36", " ", "\[ImaginaryI]", " ", 
           SuperscriptBox[
            RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"], " ", 
           RowBox[{"Sin", "[", 
            RowBox[{"F", "[", "r", "]"}], "]"}]}]}], ")"}]}], "+", 
       RowBox[{"16", " ", 
        RowBox[{"(", 
         RowBox[{"2", "+", 
          RowBox[{"Cos", "[", 
           RowBox[{"2", " ", "\[Theta]"}], "]"}]}], ")"}], " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", "\[Theta]", "]"}], "3"], " ", 
        RowBox[{"Sin", "[", 
         RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
        RowBox[{"(", 
         RowBox[{
          RowBox[{
           RowBox[{"-", "\[ImaginaryI]"}], " ", 
           RowBox[{"Cos", "[", 
            RowBox[{"\[Phi]", "+", 
             RowBox[{"F", "[", "r", "]"}]}], "]"}]}], "+", 
          RowBox[{"Sin", "[", 
           RowBox[{"\[Phi]", "+", 
            RowBox[{"F", "[", "r", "]"}]}], "]"}]}], ")"}]}]}], ")"}]}]}], 
   ")"}], " ", 
  SuperscriptBox[
   RowBox[{
    SuperscriptBox["F", "\[Prime]",
     MultilineFunction->None], "[", "r", "]"}], "2"]}]], "Output",
 CellChangeTimes->{3.990088557485928*^9, 3.990088685868108*^9, 
  3.990088863586227*^9, 3.990089136378179*^9, 3.9900892360368032`*^9, 
  3.9900894242819*^9, 3.99008978967759*^9},
 CellLabel->
  "Out[2696]=",ExpressionUUID->"22cbab8b-2529-46b8-9bc0-94898af877b2"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[{
 RowBox[{
  RowBox[{
   RowBox[{"$Assumptions", " ", "=", " ", 
    RowBox[{"{", 
     RowBox[{
      RowBox[{"r", " ", "\[Element]", " ", "Reals"}], ",", " ", 
      RowBox[{
       RowBox[{"F", "[", "r", "]"}], " ", "\[Element]", " ", "Reals"}], ",", 
      " ", 
      RowBox[{"0", " ", "<=", " ", "\[Theta]", " ", "<=", " ", "\[Pi]"}], ",",
       " ", 
      RowBox[{"0", " ", "<=", " ", "\[Phi]", " ", "<=", " ", 
       RowBox[{"2", " ", "\[Pi]"}]}]}], "}"}]}], ";"}], "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"{", 
     RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "}"}], " ", "->",
     " ", 
    RowBox[{"{", 
     RowBox[{"1", ",", " ", "2", ",", " ", "3"}], "}"}]}], "*)"}], 
  "\n"}], "\n", 
 RowBox[{
  RowBox[{"expr1", " ", "=", " ", 
   RowBox[{"FullSimplify", "[", 
    RowBox[{
     RowBox[{"2", " ", "*", " ", 
      RowBox[{"inverse", "[", 
       RowBox[{"[", 
        RowBox[{"1", ",", " ", "1"}], "]"}], "]"}], " ", "*", " ", 
      RowBox[{"inverse", "[", 
       RowBox[{"[", 
        RowBox[{"3", ",", " ", "3"}], "]"}], "]"}], " ", "*", " ", 
      RowBox[{"Tr", "[", 
       RowBox[{
        RowBox[{"F\[Phi]rSimplified", "[", 
         RowBox[{
          RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
          " ", "\[Phi]"}], "]"}], ".", " ", 
        RowBox[{"F\[Phi]rSimplified", "[", 
         RowBox[{
          RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
          " ", "\[Phi]"}], "]"}]}], "]"}]}], ",", " ", 
     RowBox[{"Assumptions", "->", 
      RowBox[{"{", 
       RowBox[{"r", " ", ">", " ", "0"}], "}"}]}]}], "]"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{"expr2", " ", "=", " ", 
   RowBox[{"FullSimplify", "[", 
    RowBox[{"2", " ", "*", " ", 
     RowBox[{"inverse", "[", 
      RowBox[{"[", 
       RowBox[{"1", ",", " ", "1"}], "]"}], "]"}], " ", "*", " ", 
     RowBox[{"inverse", "[", 
      RowBox[{"[", 
       RowBox[{"2", ",", " ", "2"}], "]"}], "]"}], " ", "*", " ", 
     RowBox[{"Tr", "[", 
      RowBox[{
       RowBox[{"Fr\[Theta]Simplified", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}], ".", " ", 
       RowBox[{"Fr\[Theta]Simplified", "[", 
        RowBox[{
         RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
         " ", "\[Phi]"}], "]"}]}], "]"}]}], "]"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"expr3", " ", "=", " ", 
    RowBox[{"FullSimplify", "[", 
     RowBox[{"2", " ", "*", " ", 
      RowBox[{"inverse", "[", 
       RowBox[{"[", 
        RowBox[{"2", ",", " ", "2"}], "]"}], "]"}], " ", "*", " ", 
      RowBox[{"inverse", "[", 
       RowBox[{"[", 
        RowBox[{"3", ",", " ", "3"}], "]"}], "]"}], " ", "*", " ", 
      RowBox[{"Tr", "[", 
       RowBox[{
        RowBox[{"F\[Theta]\[Phi]Simplified", "[", 
         RowBox[{
          RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
          " ", "\[Phi]"}], "]"}], ".", " ", 
        RowBox[{"F\[Theta]\[Phi]Simplified", "[", 
         RowBox[{
          RowBox[{"1", "/", "2"}], ",", " ", "r", ",", " ", "\[Theta]", ",", 
          " ", "\[Phi]"}], "]"}]}], "]"}]}], "]"}]}], ";"}], "\n"}], "\n", 
 RowBox[{
  RowBox[{"F\[Mu]\[Nu]F\[Mu]\[Nu]T", " ", "=", " ", 
   RowBox[{"FullSimplify", "[", 
    RowBox[{
     RowBox[{"expr1", " ", "+", " ", "expr2", " ", "+", " ", "expr3"}], ",", 
     " ", 
     RowBox[{"Assumptions", "->", 
      RowBox[{"r", " ", ">", " ", "0"}]}]}], "]"}]}], "\n"}], "\n", 
 RowBox[{"result", " ", "=", " ", 
  RowBox[{
   RowBox[{"F\[Mu]\[Nu]F\[Mu]\[Nu]T", " ", "//", " ", "TrigExpand"}], " ", "//",
    " ", "FullSimplify"}]}], "\n"}], "Code",
 CellChangeTimes->{{3.990089807085774*^9, 3.990089869256579*^9}, {
  3.990090121320372*^9, 3.9900901316804037`*^9}},
 CellLabel->
  "In[2712]:=",ExpressionUUID->"7db69b95-51d8-4fe9-a194-ae7d830aecab"],

Cell[BoxData[
 RowBox[{"-", 
  FractionBox[
   RowBox[{"2", " ", 
    RowBox[{"(", 
     RowBox[{
      RowBox[{"2", " ", 
       SuperscriptBox[
        RowBox[{"Sin", "[", 
         RowBox[{"F", "[", "r", "]"}], "]"}], "4"]}], "+", 
      RowBox[{
       SuperscriptBox["r", "2"], " ", 
       SuperscriptBox[
        RowBox[{"Sin", "[", 
         RowBox[{"2", " ", 
          RowBox[{"F", "[", "r", "]"}]}], "]"}], "2"], " ", 
       SuperscriptBox[
        RowBox[{
         SuperscriptBox["F", "\[Prime]",
          MultilineFunction->None], "[", "r", "]"}], "2"]}]}], ")"}]}], 
   SuperscriptBox["r", "4"]]}]], "Output",
 CellChangeTimes->{
  3.990090059368208*^9, {3.990090124118877*^9, 3.990090132775107*^9}},
 CellLabel->
  "Out[2716]=",ExpressionUUID->"b3f9f341-fdf6-43f3-8fd1-68027ca29267"],

Cell[BoxData[
 RowBox[{"-", 
  FractionBox[
   RowBox[{"4", " ", 
    SuperscriptBox[
     RowBox[{"Sin", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}], "4"], " ", 
    RowBox[{"(", 
     RowBox[{"1", "+", 
      RowBox[{"2", " ", 
       SuperscriptBox["r", "2"], " ", 
       SuperscriptBox[
        RowBox[{"Cot", "[", 
         RowBox[{"F", "[", "r", "]"}], "]"}], "2"], " ", 
       SuperscriptBox[
        RowBox[{
         SuperscriptBox["F", "\[Prime]",
          MultilineFunction->None], "[", "r", "]"}], "2"]}]}], ")"}]}], 
   SuperscriptBox["r", "4"]]}]], "Output",
 CellChangeTimes->{
  3.990090059368208*^9, {3.990090124118877*^9, 3.990090132847151*^9}},
 CellLabel->
  "Out[2717]=",ExpressionUUID->"94332564-c7d5-4b29-afde-9017f332d0bc"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[
 RowBox[{"resultsimplified", " ", "=", " ", 
  RowBox[{"Simplify", "[", "\n", "  ", 
   RowBox[{
    RowBox[{"TrigReduce", "[", "\n", "    ", 
     RowBox[{"-", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{"(", 
         RowBox[{"16", " ", 
          RowBox[{
           RowBox[{"Sin", "[", 
            RowBox[{"F", "[", "r", "]"}], "]"}], "^", "4"}], " ", 
          RowBox[{"(", 
           RowBox[{"1", " ", "+", " ", 
            RowBox[{"2", " ", 
             RowBox[{"r", "^", "2"}], " ", 
             RowBox[{
              RowBox[{"Cot", "[", 
               RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}], " ", 
             RowBox[{
              RowBox[{
               RowBox[{"F", "'"}], "[", "r", "]"}], "^", "2"}]}]}], ")"}]}], 
         ")"}], "/", 
        RowBox[{"r", "^", "4"}]}], ")"}]}], "\n", "  ", "]"}], " ", "/.", " ", 
    RowBox[{
     RowBox[{
      RowBox[{
       RowBox[{"Sin", "[", 
        RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}], " ", 
      RowBox[{
       RowBox[{"Cos", "[", 
        RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}]}], " ", "->", " ", 
     RowBox[{
      RowBox[{"(", 
       RowBox[{"1", "/", "4"}], ")"}], " ", 
      RowBox[{
       RowBox[{"Sin", "[", 
        RowBox[{"2", " ", 
         RowBox[{"F", "[", "r", "]"}]}], "]"}], "^", "2"}]}]}]}], "\n", 
   "]"}]}]], "Code",
 CellChangeTimes->{3.990090090541662*^9},
 CellLabel->
  "In[2704]:=",ExpressionUUID->"8ad4369b-a22a-46b8-a504-a774bf8878f2"],

Cell[BoxData[
 RowBox[{"-", 
  FractionBox[
   RowBox[{"16", " ", 
    SuperscriptBox[
     RowBox[{"Sin", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}], "2"], " ", 
    RowBox[{"(", 
     RowBox[{
      SuperscriptBox[
       RowBox[{"Sin", "[", 
        RowBox[{"F", "[", "r", "]"}], "]"}], "2"], "+", 
      RowBox[{"2", " ", 
       SuperscriptBox["r", "2"], " ", 
       SuperscriptBox[
        RowBox[{"Cos", "[", 
         RowBox[{"F", "[", "r", "]"}], "]"}], "2"], " ", 
       SuperscriptBox[
        RowBox[{
         SuperscriptBox["F", "\[Prime]",
          MultilineFunction->None], "[", "r", "]"}], "2"]}]}], ")"}]}], 
   SuperscriptBox["r", "4"]]}]], "Output",
 CellChangeTimes->{3.9900900915966263`*^9},
 CellLabel->
  "Out[2704]=",ExpressionUUID->"25571915-8d48-43c7-ab37-e967773fafcf"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[{
 RowBox[{
  RowBox[{
   RowBox[{"expr", " ", "=", " ", 
    RowBox[{"-", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{"(", 
        RowBox[{"16", " ", 
         RowBox[{
          RowBox[{"Sin", "[", 
           RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}], " ", 
         RowBox[{"(", 
          RowBox[{
           RowBox[{
            RowBox[{"Sin", "[", 
             RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}], " ", "+", " ", 
           RowBox[{"2", " ", 
            RowBox[{"r", "^", "2"}], " ", 
            RowBox[{
             RowBox[{"Cos", "[", 
              RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}], " ", 
            RowBox[{
             RowBox[{
              RowBox[{"F", "'"}], "[", "r", "]"}], "^", "2"}]}]}], ")"}]}], 
        ")"}], "/", 
       RowBox[{"r", "^", "4"}]}], ")"}]}]}], ";"}], "\n", "\n", 
  RowBox[{"(*", " ", 
   RowBox[{
   "Force", " ", "trigonometric", " ", "reduction", " ", "using", " ", 
    "standard", " ", "identities"}], " ", "*)"}]}], "\n", 
 RowBox[{"CorrectedExpr", " ", "=", " ", 
  RowBox[{
   RowBox[{
    RowBox[{"FullSimplify", "[", 
     RowBox[{"expr", ",", " ", 
      RowBox[{"Trig", " ", "->", " ", "True"}]}], "]"}], " ", "/.", " ", 
    RowBox[{
     RowBox[{
      RowBox[{"Cos", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}], " ", "->", " ", 
     RowBox[{"1", " ", "-", " ", 
      RowBox[{
       RowBox[{"Sin", "[", 
        RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}]}]}]}], " ", "//", " ",
    "Expand"}]}], "\n"}], "Code",
 CellChangeTimes->{3.990090547996483*^9},
 CellLabel->
  "In[2718]:=",ExpressionUUID->"49c8e48b-c9f5-4838-a39b-7a1479c83af8"],

Cell[BoxData[
 RowBox[{
  RowBox[{"-", 
   FractionBox[
    RowBox[{"16", " ", 
     SuperscriptBox[
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}], "4"]}], 
    SuperscriptBox["r", "4"]]}], "-", 
  FractionBox[
   RowBox[{"32", " ", 
    SuperscriptBox[
     RowBox[{"Cos", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}], "2"], " ", 
    SuperscriptBox[
     RowBox[{"Sin", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}], "2"], " ", 
    SuperscriptBox[
     RowBox[{
      SuperscriptBox["F", "\[Prime]",
       MultilineFunction->None], "[", "r", "]"}], "2"]}], 
   SuperscriptBox["r", "2"]]}]], "Output",
 CellChangeTimes->{3.990090549585808*^9},
 CellLabel->
  "Out[2719]=",ExpressionUUID->"e3265891-4a22-4c73-859d-5d753b51b397"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[
 RowBox[{
  RowBox[{"Integrate", "[", 
   RowBox[{
    RowBox[{"CorrectedExpr", " ", "*", " ", 
     RowBox[{"r", "^", "2"}], " ", "*", " ", 
     RowBox[{"Sin", "[", "\[Theta]", "]"}]}], ",", " ", 
    RowBox[{"{", 
     RowBox[{"r", ",", " ", "0", ",", " ", "\[Infinity]"}], "}"}], ",", " ", 
    RowBox[{"{", 
     RowBox[{"\[Theta]", ",", " ", "0", ",", " ", "\[Pi]"}], "}"}], ",", " ", 
    
    RowBox[{"{", 
     RowBox[{"\[Phi]", ",", " ", "0", ",", " ", 
      RowBox[{"2", " ", "\[Pi]"}]}], "}"}]}], "]"}], " ", "//", " ", 
  "FullSimplify"}]], "Code",
 CellChangeTimes->{{3.990090633636084*^9, 3.990090639864223*^9}},
 CellLabel->
  "In[2720]:=",ExpressionUUID->"898a8d1d-1b97-43c7-8ef1-3b442b607c52"],

Cell[BoxData[
 RowBox[{
  SubsuperscriptBox["\[Integral]", "0", "\[Infinity]"], 
  RowBox[{
   RowBox[{"(", 
    RowBox[{
     RowBox[{"-", 
      FractionBox[
       RowBox[{"64", " ", "\[Pi]", " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", 
          RowBox[{"F", "[", "r", "]"}], "]"}], "4"]}], 
       SuperscriptBox["r", "2"]]}], "-", 
     RowBox[{"32", " ", "\[Pi]", " ", 
      SuperscriptBox[
       RowBox[{"Sin", "[", 
        RowBox[{"2", " ", 
         RowBox[{"F", "[", "r", "]"}]}], "]"}], "2"], " ", 
      SuperscriptBox[
       RowBox[{
        SuperscriptBox["F", "\[Prime]",
         MultilineFunction->None], "[", "r", "]"}], "2"]}]}], ")"}], 
   RowBox[{"\[DifferentialD]", "r"}]}]}]], "Output",
 CellChangeTimes->{3.990090644239846*^9},
 CellLabel->
  "Out[2720]=",ExpressionUUID->"55eecd31-2553-4004-b4e4-614c9877e6b2"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[
 RowBox[{
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"L", " ", "=", " ", 
     RowBox[{
      RowBox[{"(", 
       RowBox[{
        RowBox[{"F", 
         RowBox[{"(", "r", ")"}]}], ",", " ", 
        RowBox[{
         RowBox[{"F", "'"}], 
         RowBox[{"(", "r", ")"}]}], ",", " ", "r"}], ")"}], "\n", "where"}]}],
     ",", " ", 
    RowBox[{
    "L", " ", "is", " ", "the", " ", "Lagrangian", " ", "equation", " ", "of",
      " ", "motion"}]}], "*)"}], "\n", "\n", 
  RowBox[{
   RowBox[{
    RowBox[{"L", " ", "=", " ", 
     RowBox[{"-", 
      FractionBox[
       RowBox[{"16", " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", 
          RowBox[{"F", "[", "r", "]"}], "]"}], "2"], " ", 
        RowBox[{"(", 
         RowBox[{
          SuperscriptBox[
           RowBox[{"Sin", "[", 
            RowBox[{"F", "[", "r", "]"}], "]"}], "2"], "+", 
          RowBox[{"2", " ", 
           SuperscriptBox["r", "2"], " ", 
           SuperscriptBox[
            RowBox[{"Cos", "[", 
             RowBox[{"F", "[", "r", "]"}], "]"}], "2"], " ", 
           SuperscriptBox[
            RowBox[{
             SuperscriptBox["F", "\[Prime]"], "[", "r", "]"}], "2"]}]}], 
         ")"}]}], 
       SuperscriptBox["r", "4"]]}]}], ";"}], "\n", 
   RowBox[{"(*", 
    RowBox[{"vary", " ", 
     RowBox[{"F", "[", "r", "]"}]}], "*)"}], "\n", 
   RowBox[{
    RowBox[{"expr1", " ", "=", " ", 
     RowBox[{"D", "[", 
      RowBox[{"L", ",", " ", 
       RowBox[{"F", "[", "r", "]"}]}], "]"}]}], ";"}], "\n", "\n", 
   RowBox[{"(*", 
    RowBox[{
     RowBox[{"Euler", "-", 
      RowBox[{"Lagrange", " ", 
       RowBox[{"e", ".", "o", ".", "m"}]}]}], " ", "=", " ", 
     RowBox[{
      RowBox[{
       RowBox[{"d", "/", "dr"}], 
       RowBox[{"(", 
        RowBox[{"partial", " ", 
         RowBox[{"L", "/", "partial"}], " ", 
         RowBox[{"F", "'"}]}], ")"}]}], " ", "-", " ", 
      RowBox[{"(", 
       RowBox[{"partial", " ", 
        RowBox[{"L", "/", " ", "partial"}], " ", "F"}], ")"}]}]}], "*)"}], 
   "\n", 
   RowBox[{
    RowBox[{"eom", " ", "=", " ", 
     RowBox[{
      RowBox[{
       RowBox[{"D", "[", 
        RowBox[{
         RowBox[{"D", "[", 
          RowBox[{"L", ",", " ", 
           RowBox[{
            RowBox[{"F", "'"}], "[", "r", "]"}]}], "]"}], ",", " ", "r"}], 
        "]"}], " ", "-", " ", "expr1"}], " ", "//", " ", "FullSimplify"}]}], 
    ";"}], "\n", "\n", 
   RowBox[{"(*", 
    RowBox[{"simplify", " ", "the", " ", "expression"}], "*)"}], "\n", 
   RowBox[{"expr", " ", "=", " ", 
    RowBox[{
     RowBox[{"Factor", "[", "eom", "]"}], " ", "//", " ", "TrigReduce"}]}], 
   "\n", "\n", 
   RowBox[{"(*", 
    RowBox[{
    "set", " ", "the", " ", "equation", " ", "of", " ", "motion", " ", "to", 
     " ", "zero"}], "*)"}], "\n", 
   RowBox[{"expr", " ", "==", " ", "0"}]}]}]], "Code",
 CellChangeTimes->{3.990090814047818*^9},
 CellLabel->
  "In[2721]:=",ExpressionUUID->"188477aa-67be-403f-9026-1b6a851fadc9"],

Cell[BoxData[
 RowBox[{"-", 
  RowBox[{
   FractionBox["1", 
    SuperscriptBox["r", "4"]], 
   RowBox[{"8", " ", 
    RowBox[{"(", 
     RowBox[{
      RowBox[{
       RowBox[{"-", "2"}], " ", 
       RowBox[{"Sin", "[", 
        RowBox[{"2", " ", 
         RowBox[{"F", "[", "r", "]"}]}], "]"}]}], "+", 
      RowBox[{"Sin", "[", 
       RowBox[{"4", " ", 
        RowBox[{"F", "[", "r", "]"}]}], "]"}], "-", 
      RowBox[{"2", " ", "r", " ", 
       RowBox[{
        SuperscriptBox["F", "\[Prime]",
         MultilineFunction->None], "[", "r", "]"}]}], "+", 
      RowBox[{"2", " ", "r", " ", 
       RowBox[{"Cos", "[", 
        RowBox[{"4", " ", 
         RowBox[{"F", "[", "r", "]"}]}], "]"}], " ", 
       RowBox[{
        SuperscriptBox["F", "\[Prime]",
         MultilineFunction->None], "[", "r", "]"}]}], "+", 
      RowBox[{"2", " ", 
       SuperscriptBox["r", "2"], " ", 
       RowBox[{"Sin", "[", 
        RowBox[{"4", " ", 
         RowBox[{"F", "[", "r", "]"}]}], "]"}], " ", 
       SuperscriptBox[
        RowBox[{
         SuperscriptBox["F", "\[Prime]",
          MultilineFunction->None], "[", "r", "]"}], "2"]}], "+", 
      RowBox[{
       SuperscriptBox["r", "2"], " ", 
       RowBox[{
        SuperscriptBox["F", "\[Prime]\[Prime]",
         MultilineFunction->None], "[", "r", "]"}]}], "-", 
      RowBox[{
       SuperscriptBox["r", "2"], " ", 
       RowBox[{"Cos", "[", 
        RowBox[{"4", " ", 
         RowBox[{"F", "[", "r", "]"}]}], "]"}], " ", 
       RowBox[{
        SuperscriptBox["F", "\[Prime]\[Prime]",
         MultilineFunction->None], "[", "r", "]"}]}]}], ")"}]}]}]}]], "Output",\

 CellChangeTimes->{3.99009081619306*^9},
 CellLabel->
  "Out[2724]=",ExpressionUUID->"a9f332ff-256f-4359-a30b-94ee681f29a3"],

Cell[BoxData[
 RowBox[{
  RowBox[{"-", 
   RowBox[{
    FractionBox["1", 
     SuperscriptBox["r", "4"]], 
    RowBox[{"8", " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{
        RowBox[{"-", "2"}], " ", 
        RowBox[{"Sin", "[", 
         RowBox[{"2", " ", 
          RowBox[{"F", "[", "r", "]"}]}], "]"}]}], "+", 
       RowBox[{"Sin", "[", 
        RowBox[{"4", " ", 
         RowBox[{"F", "[", "r", "]"}]}], "]"}], "-", 
       RowBox[{"2", " ", "r", " ", 
        RowBox[{
         SuperscriptBox["F", "\[Prime]",
          MultilineFunction->None], "[", "r", "]"}]}], "+", 
       RowBox[{"2", " ", "r", " ", 
        RowBox[{"Cos", "[", 
         RowBox[{"4", " ", 
          RowBox[{"F", "[", "r", "]"}]}], "]"}], " ", 
        RowBox[{
         SuperscriptBox["F", "\[Prime]",
          MultilineFunction->None], "[", "r", "]"}]}], "+", 
       RowBox[{"2", " ", 
        SuperscriptBox["r", "2"], " ", 
        RowBox[{"Sin", "[", 
         RowBox[{"4", " ", 
          RowBox[{"F", "[", "r", "]"}]}], "]"}], " ", 
        SuperscriptBox[
         RowBox[{
          SuperscriptBox["F", "\[Prime]",
           MultilineFunction->None], "[", "r", "]"}], "2"]}], "+", 
       RowBox[{
        SuperscriptBox["r", "2"], " ", 
        RowBox[{
         SuperscriptBox["F", "\[Prime]\[Prime]",
          MultilineFunction->None], "[", "r", "]"}]}], "-", 
       RowBox[{
        SuperscriptBox["r", "2"], " ", 
        RowBox[{"Cos", "[", 
         RowBox[{"4", " ", 
          RowBox[{"F", "[", "r", "]"}]}], "]"}], " ", 
        RowBox[{
         SuperscriptBox["F", "\[Prime]\[Prime]",
          MultilineFunction->None], "[", "r", "]"}]}]}], ")"}]}]}]}], 
  "\[Equal]", "0"}]], "Output",
 CellChangeTimes->{3.990090816196821*^9},
 CellLabel->
  "Out[2725]=",ExpressionUUID->"7a503a24-fa7d-4701-9d88-0c503556225f"]
}, Open  ]]
},
WindowSize->{808, 726},
WindowMargins->{{220, Automatic}, {Automatic, 49}},
FrontEndVersion->"13.3 for Mac OS X ARM (64-bit) (April 11, 2023)",
StyleDefinitions->"Default.nb",
ExpressionUUID->"4a79e247-aafa-4a93-a8e9-d0492a5ca096"
]
(* End of Notebook Content *)

(* Internal cache information *)
(*CellTagsOutline
CellTagsIndex->{}
*)
(*CellTagsIndex
CellTagsIndex->{}
*)
(*NotebookFileOutline
Notebook[{
Cell[CellGroupData[{
Cell[580, 22, 7748, 228, 737, "Code",ExpressionUUID->"5fc89e37-e611-4a8f-a0ce-a5d348f2a6d6"],
Cell[8331, 252, 293, 5, 48, "Output",ExpressionUUID->"9e05fc95-d042-4213-a728-50228782aead"],
Cell[8627, 259, 659, 19, 51, "Output",ExpressionUUID->"a19569f7-540a-43bf-a68d-477d93478065"],
Cell[9289, 280, 276, 5, 48, "Output",ExpressionUUID->"b7cce313-5424-440d-b59c-f16515467d60"]
}, Open  ]],
Cell[CellGroupData[{
Cell[9602, 290, 6799, 194, 604, "Code",ExpressionUUID->"555c1727-108a-420c-b0aa-7cc77b198566"],
Cell[16404, 486, 1921, 51, 101, "Output",ExpressionUUID->"c575bbf6-17ec-4f65-bf40-a40250040e98"],
Cell[18328, 539, 2042, 56, 101, "Output",ExpressionUUID->"cadd30d1-8353-4f71-a0f9-43353ee8df78"],
Cell[20373, 597, 877, 22, 65, "Output",ExpressionUUID->"7335d75d-13cc-4b71-8620-49dab1591728"],
Cell[21253, 621, 904, 23, 76, "Output",ExpressionUUID->"7e560d4c-3c49-49a8-b8b9-9ebe8e5fab4f"]
}, Open  ]],
Cell[CellGroupData[{
Cell[22194, 649, 7143, 198, 490, "Code",ExpressionUUID->"f4f9eb2d-ddc9-4810-991c-a3976e85df0c"],
Cell[29340, 849, 2370, 68, 101, "Output",ExpressionUUID->"5a6ce7e9-81d6-4882-b83d-3afdada5b2f3"],
Cell[31713, 919, 1369, 39, 101, "Output",ExpressionUUID->"dae3b23a-d32d-47b3-8ba7-030a51fef0e4"],
Cell[33085, 960, 915, 27, 63, "Output",ExpressionUUID->"b9a95a44-3016-43d9-8d6f-8629b17ae9fe"]
}, Open  ]],
Cell[CellGroupData[{
Cell[34037, 992, 5778, 163, 433, "Code",ExpressionUUID->"9c3c3ff9-5834-4e45-9e8b-267528eb65a6"],
Cell[39818, 1157, 2444, 71, 101, "Output",ExpressionUUID->"965d42e0-6b4d-4eb8-b3e3-faad03c792cf"],
Cell[42265, 1230, 1487, 44, 101, "Output",ExpressionUUID->"badea9dc-2ca5-4c7b-a5fb-687d99313c93"],
Cell[43755, 1276, 914, 27, 63, "Output",ExpressionUUID->"c78c597d-30c2-46f4-b6c0-6e2e30ac54c7"]
}, Open  ]],
Cell[CellGroupData[{
Cell[44706, 1308, 6629, 184, 300, "Code",ExpressionUUID->"37ef5cb7-4fde-479d-be10-689423eac690"],
Cell[51338, 1494, 513, 13, 63, "Output",ExpressionUUID->"b329b807-e4b7-42ec-94fa-59cbe1457a25"],
Cell[51854, 1509, 3465, 96, 137, "Output",ExpressionUUID->"ab84eab9-7c39-4d4c-bfa8-0fdc09b856c1"],
Cell[55322, 1607, 4926, 131, 196, "Output",ExpressionUUID->"22cbab8b-2529-46b8-9bc0-94898af877b2"]
}, Open  ]],
Cell[CellGroupData[{
Cell[60285, 1743, 3928, 102, 243, "Code",ExpressionUUID->"7db69b95-51d8-4fe9-a194-ae7d830aecab"],
Cell[64216, 1847, 801, 24, 69, "Output",ExpressionUUID->"b3f9f341-fdf6-43f3-8fd1-68027ca29267"],
Cell[65020, 1873, 754, 22, 69, "Output",ExpressionUUID->"94332564-c7d5-4b29-afde-9017f332d0bc"]
}, Open  ]],
Cell[CellGroupData[{
Cell[65811, 1900, 1492, 43, 129, "Code",ExpressionUUID->"8ad4369b-a22a-46b8-a504-a774bf8878f2"],
Cell[67306, 1945, 805, 24, 69, "Output",ExpressionUUID->"25571915-8d48-43c7-ab37-e967773fafcf"]
}, Open  ]],
Cell[CellGroupData[{
Cell[68148, 1974, 1675, 48, 129, "Code",ExpressionUUID->"49c8e48b-c9f5-4838-a39b-7a1479c83af8"],
Cell[69826, 2024, 759, 24, 68, "Output",ExpressionUUID->"e3265891-4a22-4c73-859d-5d753b51b397"]
}, Open  ]],
Cell[CellGroupData[{
Cell[70622, 2053, 726, 18, 52, "Code",ExpressionUUID->"898a8d1d-1b97-43c7-8ef1-3b442b607c52"],
Cell[71351, 2073, 855, 25, 69, "Output",ExpressionUUID->"55eecd31-2553-4004-b4e4-614c9877e6b2"]
}, Open  ]],
Cell[CellGroupData[{
Cell[72243, 2103, 2976, 90, 346, "Code",ExpressionUUID->"188477aa-67be-403f-9026-1b6a851fadc9"],
Cell[75222, 2195, 1755, 52, 89, "Output",ExpressionUUID->"a9f332ff-256f-4359-a30b-94ee681f29a3"],
Cell[76980, 2249, 1834, 53, 89, "Output",ExpressionUUID->"7a503a24-fa7d-4701-9d88-0c503556225f"]
}, Open  ]]
}
]
*)

(* End of internal cache information *)

