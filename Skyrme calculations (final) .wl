(* Content-type: application/vnd.wolfram.mathematica *)

(*** Wolfram Notebook File ***)
(* http://www.wolfram.com/nb *)

(* CreatedBy='Mathematica 13.3' *)

(*CacheID: 234*)
(* Internal cache information:
NotebookFileLineBreakTest
NotebookFileLineBreakTest
NotebookDataPosition[       158,          7]
NotebookDataLength[     52398,       1522]
NotebookOptionsPosition[     49032,       1460]
NotebookOutlinePosition[     49427,       1476]
CellTagsIndexPosition[     49384,       1473]
WindowFrame->Normal*)

(* Beginning of Notebook Content *)
Notebook[{

Cell[CellGroupData[{
Cell[BoxData[{
 RowBox[{
  RowBox[{"SetDirectory", "[", "\"\</Applications\>\"", "]"}], "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"coord", " ", "=", " ", 
    RowBox[{"{", 
     RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "}"}]}], ";"}], 
  " ", 
  RowBox[{"(*", 
   RowBox[{"spherical", " ", "coordinates"}], "*)"}], "\n", "\n", 
  "\n"}], "\n", 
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
  RowBox[{"(*", "Euclidean", "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"metricsign", " ", "=", " ", "1"}], ";"}], "\n", 
  RowBox[{"(*", 
   RowBox[{"Load", " ", "differential", " ", "geometry", " ", "utilities"}], 
   "*)"}]}], "\n", 
 RowBox[{
  RowBox[{"<<", "diffgeo.m"}], "\n", "\n"}], "\n", 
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
     RowBox[{"Cos", "[", "\[Theta]", "]"}]}], "}"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"\[Sigma]", " ", "=", " ", 
    RowBox[{"{", 
     RowBox[{
      RowBox[{"PauliMatrix", "[", "1", "]"}], ",", " ", 
      RowBox[{"PauliMatrix", "[", "2", "]"}], ",", " ", 
      RowBox[{"PauliMatrix", "[", "3", "]"}]}], "}"}]}], ";"}], "\n", "\n", 
  RowBox[{"(*", 
   RowBox[{
   "Dot", " ", "product", " ", "of", " ", "unit", " ", "radial", " ", 
    "vector", " ", "with", " ", "Pauli", " ", "matrices"}], "*)"}]}], "\n", 
 RowBox[{
  RowBox[{"U", "[", 
   RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
   " ", 
  RowBox[{"MatrixExp", "[", 
   RowBox[{"\[ImaginaryI]", 
    RowBox[{"(", 
     RowBox[{"Dot", "[", 
      RowBox[{"rhat", ",", " ", "\[Sigma]"}], "]"}], ")"}], " ", 
    RowBox[{"F", "[", "r", "]"}]}], "]"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Ud", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"Simplify", "[", 
    RowBox[{
     RowBox[{"ConjugateTranspose", "[", 
      RowBox[{"U", "[", 
       RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], "]"}], 
     ",", " ", "\n", "   ", 
     RowBox[{"Assumptions", " ", "->", " ", 
      RowBox[{"{", 
       RowBox[{
        RowBox[{"r", " ", "\[Element]", " ", "Reals"}], ",", " ", 
        RowBox[{
         RowBox[{"F", "[", "r", "]"}], " ", "\[Element]", " ", "Reals"}], ",",
         " ", 
        RowBox[{"0", " ", "<=", " ", "\[Theta]", " ", "<=", " ", "\[Pi]"}], 
        ",", " ", 
        RowBox[{"0", " ", "<=", " ", "\[Phi]", " ", "<=", " ", 
         RowBox[{"2", " ", "\[Pi]"}]}]}], "}"}]}]}], "]"}]}], ";"}]}], "Code",\

 CellChangeTimes->{
  3.9783359388371763`*^9, {3.978337095143532*^9, 3.978337132417295*^9}, {
   3.978337175191324*^9, 3.978337223373451*^9}, {3.978337326199746*^9, 
   3.97833733439142*^9}},ExpressionUUID->"ea77fa56-a63e-4668-9e04-\
a97758412350"],

Cell[BoxData["\<\"/Applications\"\>"], "Output",
 CellChangeTimes->{{3.978335945983841*^9, 3.978335946155737*^9}},
 CellLabel->"Out[10]=",ExpressionUUID->"e90b7bc2-ca21-4420-b898-eb7d10f91c00"],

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
 CellChangeTimes->{{3.978335945983841*^9, 3.97833594615655*^9}},
 CellLabel->"Out[12]=",ExpressionUUID->"9b14b500-1ffd-4f5f-910a-b00ffb5381c8"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[
 RowBox[{
  RowBox[{"FullSimplify", "[", 
   RowBox[{"U", "[", 
    RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], "]"}], 
  " ", "==", " ", 
  RowBox[{"FullSimplify", "[", 
   RowBox[{
    RowBox[{"(", 
     RowBox[{
      RowBox[{"Cos", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
      RowBox[{"IdentityMatrix", "[", "2", "]"}]}], ")"}], " ", "+", " ", 
    RowBox[{"\[ImaginaryI]", " ", 
     RowBox[{"Sin", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
     RowBox[{"(", 
      RowBox[{"Dot", "[", 
       RowBox[{"rhat", ",", " ", "\[Sigma]"}], "]"}], ")"}]}]}], 
   "]"}]}]], "Code",
 CellChangeTimes->{3.9783360312909727`*^9},
 CellLabel->"In[19]:=",ExpressionUUID->"5d0bdfed-f374-4113-b546-f6e9634ef767"],

Cell[BoxData["True"], "Output",
 CellChangeTimes->{3.978336033857551*^9},
 CellLabel->"Out[19]=",ExpressionUUID->"1913f318-ff53-4d5f-a0a7-fe00e62b0810"]
}, Open  ]],

Cell[BoxData[
 RowBox[{
  RowBox[{
   RowBox[{"U", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[CurlyPhi]_"}], "]"}], 
   " ", ":=", "\n", "  ", 
   RowBox[{
    RowBox[{
     RowBox[{"Cos", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
     RowBox[{"IdentityMatrix", "[", "2", "]"}]}], " ", "+", "\n", "  ", 
    RowBox[{"I", " ", 
     RowBox[{"Sin", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
     RowBox[{"(", 
      RowBox[{"Dot", "[", 
       RowBox[{"rhat", ",", " ", "\[Sigma]"}], "]"}], ")"}]}]}]}], "\n", 
  "\n"}]], "Code",
 CellChangeTimes->{3.978337556876532*^9, 
  3.978337724343199*^9},ExpressionUUID->"a85c0cc2-b7f3-4b69-8e74-\
76683ef56e4b"],

Cell[CellGroupData[{

Cell[BoxData[
 RowBox[{"Simplify", "[", 
  RowBox[{
   RowBox[{"Dot", "[", 
    RowBox[{"rhat", ",", " ", "\[Sigma]"}], "]"}], ".", " ", 
   RowBox[{"Dot", "[", 
    RowBox[{"rhat", ",", " ", "\[Sigma]"}], "]"}]}], "]"}]], "Code",
 CellChangeTimes->{
  3.978336045015089*^9, {3.978338891974564*^9, 3.9783389062907543`*^9}},
 CellLabel->
  "In[146]:=",ExpressionUUID->"767e328a-dc2c-442e-a1c4-2ddd892fea8c"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{"1", ",", "0"}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{"0", ",", "1"}], "}"}]}], "}"}]], "Output",
 CellChangeTimes->{3.978338907141917*^9},
 CellLabel->
  "Out[146]=",ExpressionUUID->"2d545885-21a1-4cf8-97a3-1e57f9a49cb9"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[{
 RowBox[{
  RowBox[{
   RowBox[{"dU", " ", "=", " ", 
    RowBox[{"partial", "[", 
     RowBox[{"U", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], "]"}]}],
    ";"}], " ", 
  RowBox[{"(*", 
   RowBox[{"dU", " ", "=", " ", 
    RowBox[{"partial", " ", "derivative", " ", "of", " ", "U", 
     RowBox[{"(", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], ")"}]}]}], 
   "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"dUd", " ", "=", " ", 
    RowBox[{"partial", "[", 
     RowBox[{"Ud", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], "]"}]}],
    ";"}], " ", 
  RowBox[{"(*", 
   RowBox[{"dUd", " ", "=", " ", 
    RowBox[{"partial", " ", "derivative", " ", "of", " ", "Udagger"}]}], 
   "*)"}], "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"x", " ", "=", " ", 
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
 RowBox[{"result", " ", "=", " ", 
  RowBox[{
   RowBox[{"Tr", "[", "x", "]"}], " ", "//", " ", 
   "FullSimplify"}]}], "\n"}], "Code",
 CellChangeTimes->{{3.97833606199012*^9, 
  3.97833619338279*^9}},ExpressionUUID->"52839d45-12b7-49f0-b480-\
71920fd203f9"],

Cell[BoxData[
 RowBox[{
  FractionBox[
   RowBox[{"4", " ", 
    SuperscriptBox[
     RowBox[{"Sin", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}], "2"]}], 
   SuperscriptBox["r", "2"]], "+", 
  RowBox[{"2", " ", 
   SuperscriptBox[
    RowBox[{
     SuperscriptBox["F", "\[Prime]",
      MultilineFunction->None], "[", "r", "]"}], "2"]}]}]], "Output",
 CellChangeTimes->{3.978336063507794*^9},
 CellLabel->"Out[24]=",ExpressionUUID->"e536cf54-19d6-4929-9497-73598166344b"]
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
  RowBox[{"UrFast", "[", 
   RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
   " ", 
  RowBox[{"\[ImaginaryI]", " ", 
   RowBox[{
    RowBox[{"F", "'"}], "[", "r", "]"}], " ", 
   RowBox[{"Dot", "[", 
    RowBox[{"rhat", ",", "\[Sigma]"}], "]"}], " ", 
   RowBox[{"MatrixExp", "[", 
    RowBox[{"\[ImaginaryI]", 
     RowBox[{"(", 
      RowBox[{"Dot", "[", 
       RowBox[{"rhat", ",", " ", "\[Sigma]"}], "]"}], ")"}], " ", 
     RowBox[{"F", "[", "r", "]"}]}], "]"}]}]}], "\n", 
 RowBox[{
  RowBox[{"Ur", " ", "=", " ", 
   RowBox[{
    RowBox[{"D", "[", 
     RowBox[{
      RowBox[{"U", "[", 
       RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
      " ", "r"}], "]"}], " ", "//", " ", "FullSimplify"}]}], "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"UFast", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"MatrixExp", "[", 
    RowBox[{"\[ImaginaryI]", 
     RowBox[{"(", 
      RowBox[{"Dot", "[", 
       RowBox[{"rhat", ",", " ", "\[Sigma]"}], "]"}], ")"}], " ", 
     RowBox[{"F", "[", "r", "]"}]}], "]"}]}], "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"UFast", "[", 
     RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
     " ", 
    RowBox[{
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Cos", "[", 
        RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
       RowBox[{"IdentityMatrix", "[", "2", "]"}]}], ")"}], " ", "+", " ", 
     RowBox[{"\[ImaginaryI]", " ", 
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
      RowBox[{"(", 
       RowBox[{"Dot", "[", 
        RowBox[{"rhat", ",", " ", "\[Sigma]"}], "]"}], ")"}]}]}]}], 
   "*)"}]}], "\n", 
 RowBox[{"U\[Theta]", " ", "=", " ", 
  RowBox[{
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UFast", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
     " ", "\[Theta]"}], "]"}], " ", "//", " ", "FullSimplify"}]}], "\n", 
 RowBox[{
  RowBox[{"U\[Phi]", " ", "=", " ", 
   RowBox[{
    RowBox[{"D", "[", 
     RowBox[{
      RowBox[{"UFast", "[", 
       RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
      " ", "\[Phi]"}], "]"}], " ", "//", " ", "FullSimplify"}]}], 
  "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Clear", "[", 
    RowBox[{"Ur", ",", " ", "U\[Theta]", ",", " ", "U\[Phi]"}], "]"}], ";"}], 
  "\n", 
  RowBox[{"(*", 
   RowBox[{"Ur", ",", " ", "U\[Theta]", ",", " ", 
    RowBox[{"U\[Phi]", " ", "are", " ", "matrix", " ", "expressions"}]}], 
   "*)"}], "\n", 
  RowBox[{"(*", 
   RowBox[{"We", " ", 
    RowBox[{"can", "'"}], "t", " ", "turn", " ", "these", " ", "variables", 
    " ", "into", " ", "functions"}], "*)"}], "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"If", " ", "we", " ", 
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
      " ", ":=", " ", "..."}]}], "*)"}], "\n", 
  RowBox[{"(*", 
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
     RowBox[{"each", " ", "entry", " ", "in", " ", "U\[Theta]"}]}], ",", " ", 
    "Ur", ",", " ", "U\[Phi]"}], "*)"}], "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Ur", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"U", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
     " ", "r"}], "]"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"U\[Theta]", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UFast", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
     " ", "\[Theta]"}], "]"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"U\[Phi]", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UFast", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
     " ", "\[Phi]"}], "]"}]}], ";"}]}], "Code",
 CellChangeTimes->{{3.978338999492319*^9, 3.9783390108549643`*^9}},
 CellLabel->
  "In[153]:=",ExpressionUUID->"4a3cb726-13d8-4f57-a5f8-380aa38408e7"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"(", 
       RowBox[{
        RowBox[{"\[ImaginaryI]", " ", 
         RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
         RowBox[{"Cos", "[", 
          RowBox[{"F", "[", "r", "]"}], "]"}]}], "-", 
        RowBox[{"Sin", "[", 
         RowBox[{"F", "[", "r", "]"}], "]"}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}], ",", 
     RowBox[{
      RowBox[{"Cos", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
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
     RowBox[{"\[ImaginaryI]", " ", 
      SuperscriptBox["\[ExponentialE]", 
       RowBox[{"\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
      RowBox[{"Cos", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}], ",", 
     RowBox[{
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
         RowBox[{"Cos", "[", 
          RowBox[{"F", "[", "r", "]"}], "]"}]}], "-", 
        RowBox[{"Sin", "[", 
         RowBox[{"F", "[", "r", "]"}], "]"}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}]}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{3.9783390130327063`*^9},
 CellLabel->
  "Out[155]=",ExpressionUUID->"6abd7347-fcd2-4b43-aa92-f89c3d0d7a48"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"-", "\[ImaginaryI]"}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}]}], ",", 
     RowBox[{
      RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{"\[ImaginaryI]", " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "+", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{"\[ImaginaryI]", " ", 
      SuperscriptBox["\[ExponentialE]", 
       RowBox[{"\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
      RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}]}], ",", 
     RowBox[{"\[ImaginaryI]", " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}]}]}], "}"}]}], "}"}]], "Output",
 CellChangeTimes->{3.978339013117791*^9},
 CellLabel->
  "Out[157]=",ExpressionUUID->"66672fc3-3ad4-4dfb-b368-21603d6d72e3"],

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
       RowBox[{"F", "[", "r", "]"}], "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"-", 
       SuperscriptBox["\[ExponentialE]", 
        RowBox[{"\[ImaginaryI]", " ", "\[Phi]"}]]}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}]}], ",", "0"}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{3.978339013181737*^9},
 CellLabel->
  "Out[158]=",ExpressionUUID->"9993286e-17a5-4d40-b55d-e13b250ec8d5"]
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
  RowBox[{"UdrFast", "[", 
   RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
   " ", 
  RowBox[{
   RowBox[{"-", "\[ImaginaryI]"}], " ", 
   RowBox[{
    RowBox[{"F", "'"}], "[", "r", "]"}], " ", 
   RowBox[{"Dot", "[", 
    RowBox[{"rhat", ",", "\[Sigma]"}], "]"}], " ", 
   RowBox[{"MatrixExp", "[", 
    RowBox[{
     RowBox[{"-", " ", "\[ImaginaryI]"}], 
     RowBox[{"(", 
      RowBox[{"Dot", "[", 
       RowBox[{"rhat", ",", " ", "\[Sigma]"}], "]"}], ")"}], " ", 
     RowBox[{"F", "[", "r", "]"}]}], "]"}]}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Ud", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"ConjugateTranspose", "[", 
    RowBox[{"U", "[", 
     RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], "]"}]}], 
  "\n", 
  RowBox[{"(*", 
   RowBox[{"Udr", " ", "=", " ", 
    RowBox[{
     RowBox[{"D", "[", 
      RowBox[{
       RowBox[{"Ud", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
       " ", "r"}], "]"}], " ", "//", " ", "FullSimplify"}]}], "*)"}], 
  "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"UdFast", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"MatrixExp", "[", 
    RowBox[{
     RowBox[{"-", " ", "\[ImaginaryI]"}], 
     RowBox[{"(", 
      RowBox[{"Dot", "[", 
       RowBox[{"rhat", ",", " ", "\[Sigma]"}], "]"}], ")"}], " ", 
     RowBox[{"F", "[", "r", "]"}]}], "]"}]}], "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"UdFast", "[", 
     RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
     " ", 
    RowBox[{"ConjugateTranspose", "[", 
     RowBox[{"UFast", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], "]"}]}],
    "*)"}]}], "\n", 
 RowBox[{"Udr", " ", "=", " ", 
  RowBox[{
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UdFast", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
     " ", "r"}], "]"}], " ", "//", " ", "FullSimplify"}]}], "\n", 
 RowBox[{"Ud\[Theta]", " ", "=", " ", 
  RowBox[{
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UdFast", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
     " ", "\[Theta]"}], "]"}], " ", "//", " ", "FullSimplify"}]}], "\n", 
 RowBox[{
  RowBox[{"Ud\[Phi]", " ", "=", " ", 
   RowBox[{
    RowBox[{"D", "[", 
     RowBox[{
      RowBox[{"UdFast", "[", 
       RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
      " ", "\[Phi]"}], "]"}], " ", "//", " ", "FullSimplify"}]}], 
  "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Clear", "[", 
    RowBox[{"Udr", ",", " ", "Ud\[Theta]", ",", " ", "Ud\[Phi]"}], "]"}], 
   ";"}], "\n"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Udr", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"UdrFast", "[", 
    RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}]}], 
  ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Ud\[Theta]", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UdFast", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
     " ", "\[Theta]"}], "]"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"Ud\[Phi]", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"D", "[", 
    RowBox[{
     RowBox[{"UdFast", "[", 
      RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ",", 
     " ", "\[Phi]"}], "]"}]}], ";"}], "\n"}], "Code",
 CellChangeTimes->{3.978336315101623*^9},
 CellLabel->
  "In[174]:=",ExpressionUUID->"79710517-63f7-4d3a-a3a1-54b54210b205"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
         RowBox[{"Cos", "[", 
          RowBox[{"F", "[", "r", "]"}], "]"}]}], "-", 
        RowBox[{"Sin", "[", 
         RowBox[{"F", "[", "r", "]"}], "]"}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}], ",", 
     RowBox[{
      RowBox[{"Cos", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "-", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      RowBox[{"Cos", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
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
      RowBox[{"(", 
       RowBox[{
        RowBox[{"\[ImaginaryI]", " ", 
         RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
         RowBox[{"Cos", "[", 
          RowBox[{"F", "[", "r", "]"}], "]"}]}], "-", 
        RowBox[{"Sin", "[", 
         RowBox[{"F", "[", "r", "]"}], "]"}]}], ")"}], " ", 
      RowBox[{
       SuperscriptBox["F", "\[Prime]",
        MultilineFunction->None], "[", "r", "]"}]}]}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{
  3.9783363166828957`*^9, {3.978339016418746*^9, 3.978339019111065*^9}},
 CellLabel->
  "Out[178]=",ExpressionUUID->"152e4937-4a79-497a-9ae1-d91bd44396cc"],

Cell[BoxData[
 RowBox[{"{", 
  RowBox[{
   RowBox[{"{", 
    RowBox[{
     RowBox[{"\[ImaginaryI]", " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}]}], ",", 
     RowBox[{
      RowBox[{"Cos", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"(", 
       RowBox[{
        RowBox[{
         RowBox[{"-", "\[ImaginaryI]"}], " ", 
         RowBox[{"Cos", "[", "\[Phi]", "]"}]}], "-", 
        RowBox[{"Sin", "[", "\[Phi]", "]"}]}], ")"}], " ", 
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}]}]}], "}"}], ",", 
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
       RowBox[{"F", "[", "r", "]"}], "]"}]}], ",", 
     RowBox[{
      RowBox[{"-", "\[ImaginaryI]"}], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}]}]}], "}"}]}], "}"}]], "Output",
 CellChangeTimes->{
  3.9783363166828957`*^9, {3.978339016418746*^9, 3.978339019125461*^9}},
 CellLabel->
  "Out[179]=",ExpressionUUID->"1484ff82-cc5d-4952-b218-a06d7e601442"],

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
       RowBox[{"F", "[", "r", "]"}], "]"}]}]}], "}"}], ",", 
   RowBox[{"{", 
    RowBox[{
     RowBox[{
      SuperscriptBox["\[ExponentialE]", 
       RowBox[{"\[ImaginaryI]", " ", "\[Phi]"}]], " ", 
      RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}]}], ",", "0"}], "}"}]}], 
  "}"}]], "Output",
 CellChangeTimes->{
  3.9783363166828957`*^9, {3.978339016418746*^9, 3.9783390191308727`*^9}},
 CellLabel->
  "Out[180]=",ExpressionUUID->"aa6d66c9-0cb9-42ca-b2b1-824804eda2ab"]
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
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ".", 
       " ", 
       RowBox[{"U\[Theta]", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}]}], 
      ")"}], " ", "-", " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Ud\[Theta]", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ".", 
       " ", 
       RowBox[{"U\[Phi]", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}]}], 
      ")"}]}], " ", "//", " ", "FullSimplify"}]}], ";"}], "\n", 
 RowBox[{
  RowBox[{"Tr", "[", "F\[Theta]\[Phi]", "]"}], ";"}], "\n", 
 RowBox[{
  RowBox[{"F\[Theta]\[Phi]T", " ", "=", " ", 
   RowBox[{
    RowBox[{"Tr", "[", 
     RowBox[{"F\[Theta]\[Phi]", ".", "F\[Theta]\[Phi]"}], "]"}], " ", "//", 
    "FullSimplify"}]}], "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"F\[Theta]\[Phi]Simplified", "[", 
     RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
     " ", 
    RowBox[{"Module", "[", 
     RowBox[{
      RowBox[{"{", 
       RowBox[{
        RowBox[{"rh", " ", "=", " ", "rhat"}], ",", " ", 
        RowBox[{"\[Sigma]vec", " ", "=", " ", "\[Sigma]"}]}], "}"}], ",", " ", 
      RowBox[{"2", " ", "I", " ", 
       RowBox[{
        RowBox[{"Sin", "[", 
         RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}], " ", 
       RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
       RowBox[{"(", 
        RowBox[{"rh", ".", " ", "\[Sigma]vec"}], ")"}]}]}], "]"}]}], "*)"}], 
  "\n", 
  RowBox[{"(*", 
   RowBox[{
    RowBox[{"rh", " ", "=", " ", "rhat"}], ",", " ", 
    RowBox[{
     RowBox[{"\[Sigma]vec", " ", "=", " ", 
      RowBox[{"\[Sigma]", " ", "=", " ", 
       RowBox[{"local", " ", "variables"}]}]}], ";", " ", "temporary"}]}], 
   " ", "*)"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"F\[Theta]\[Phi]Simplified", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
   RowBox[{"2", " ", "I", " ", 
    RowBox[{
     RowBox[{"Sin", "[", 
      RowBox[{"F", "[", "r", "]"}], "]"}], "^", "2"}], " ", 
    RowBox[{"Sin", "[", "\[Theta]", "]"}], " ", 
    RowBox[{"(", 
     RowBox[{"rhat", ".", " ", "\[Sigma]"}], ")"}]}]}], "\n"}], "\n", 
 RowBox[{
  RowBox[{"F\[Phi]r", " ", "=", " ", 
   RowBox[{
    RowBox[{
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Udr", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ".", 
       " ", 
       RowBox[{"U\[Phi]", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}]}], 
      ")"}], " ", "-", " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Ud\[Phi]", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ".", 
       " ", 
       RowBox[{"Ur", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}]}], 
      ")"}]}], " ", "//", " ", "FullSimplify"}]}], ";"}], "\n", 
 RowBox[{"F\[Phi]rT", " ", "=", " ", 
  RowBox[{
   RowBox[{"Tr", "[", 
    RowBox[{"F\[Phi]r", ".", " ", "F\[Phi]r"}], "]"}], " ", "//", " ", 
   "FullSimplify"}]}], "\n", 
 RowBox[{
  RowBox[{
   RowBox[{"F\[Phi]rSimplified", "[", 
    RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
    " ", 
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
     RowBox[{"rhat", ".", " ", "\[Sigma]"}], ")"}]}]}], "\n"}], "\n", 
 RowBox[{
  RowBox[{"Fr\[Theta]", " ", "=", " ", 
   RowBox[{
    RowBox[{
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Ud\[Theta]", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ".", 
       " ", 
       RowBox[{"Ur", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}]}], 
      ")"}], " ", "-", " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{"Udr", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ".", 
       " ", 
       RowBox[{"U\[Theta]", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}]}], 
      ")"}]}], " ", "//", " ", "FullSimplify"}]}], ";"}], "\n", 
 RowBox[{"Fr\[Theta]T", " ", "=", " ", 
  RowBox[{
   RowBox[{"Tr", "[", 
    RowBox[{"Fr\[Theta]", ".", " ", "Fr\[Theta]"}], "]"}], " ", "//", " ", 
   "FullSimplify"}]}], "\n", 
 RowBox[{
  RowBox[{"Fr\[Theta]Simplified", "[", 
   RowBox[{"r_", ",", " ", "\[Theta]_", ",", " ", "\[Phi]_"}], "]"}], " ", ":=",
   " ", 
  RowBox[{
   RowBox[{"-", " ", "2"}], " ", "I", " ", 
   RowBox[{"Cos", "[", 
    RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
   RowBox[{"Sin", "[", 
    RowBox[{"F", "[", "r", "]"}], "]"}], " ", 
   RowBox[{
    RowBox[{"F", "'"}], "[", "r", "]"}], " ", 
   RowBox[{"(", 
    RowBox[{"rhat", ".", " ", "\[Sigma]"}], ")"}]}]}]}], "Code",
 CellChangeTimes->{3.978336345427065*^9},
 CellLabel->
  "In[185]:=",ExpressionUUID->"7c78365f-3424-4dd3-a2bf-e0b7a19ac2c9"],

Cell[BoxData[
 RowBox[{
  RowBox[{"-", "8"}], " ", 
  SuperscriptBox[
   RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"], " ", 
  SuperscriptBox[
   RowBox[{"Sin", "[", 
    RowBox[{"F", "[", "r", "]"}], "]"}], "4"]}]], "Output",
 CellChangeTimes->{3.9783363468843727`*^9, 3.9783390289323807`*^9},
 CellLabel->
  "Out[188]=",ExpressionUUID->"f0d26dc6-8d02-43aa-8394-7d425ccd09a2"],

Cell[BoxData[
 RowBox[{
  FractionBox["1", "2"], " ", 
  SuperscriptBox[
   RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"], " ", 
  RowBox[{"(", 
   RowBox[{
    RowBox[{
     RowBox[{"-", 
      SuperscriptBox[
       RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"]}], " ", 
     SuperscriptBox[
      RowBox[{"Sin", "[", 
       RowBox[{"2", " ", 
        RowBox[{"F", "[", "r", "]"}]}], "]"}], "2"]}], "+", 
    RowBox[{
     SuperscriptBox[
      RowBox[{"Sin", "[", 
       RowBox[{"F", "[", "r", "]"}], "]"}], "2"], " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{
        RowBox[{"-", "16"}], " ", 
        SuperscriptBox[
         RowBox[{"Cos", "[", "\[Theta]", "]"}], "2"], " ", 
        SuperscriptBox[
         RowBox[{"Cos", "[", 
          RowBox[{"F", "[", "r", "]"}], "]"}], "2"]}], "-", 
       RowBox[{
        RowBox[{"(", 
         RowBox[{
          SuperscriptBox[
           RowBox[{"(", 
            RowBox[{"3", "+", 
             RowBox[{"Cos", "[", 
              RowBox[{"2", " ", "\[Theta]"}], "]"}]}], ")"}], "2"], "-", 
          RowBox[{"4", " ", 
           RowBox[{"Cos", "[", 
            RowBox[{"2", " ", "\[Phi]"}], "]"}], " ", 
           SuperscriptBox[
            RowBox[{"Sin", "[", "\[Theta]", "]"}], "4"]}]}], ")"}], " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", 
          RowBox[{"F", "[", "r", "]"}], "]"}], "2"]}], "+", 
       RowBox[{"4", " ", "\[ImaginaryI]", " ", 
        RowBox[{"Cos", "[", "\[Phi]", "]"}], " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", "\[Theta]", "]"}], "3"], " ", 
        RowBox[{"Sin", "[", 
         RowBox[{"2", " ", 
          RowBox[{"F", "[", "r", "]"}]}], "]"}]}]}], ")"}]}]}], ")"}], " ", 
  SuperscriptBox[
   RowBox[{
    SuperscriptBox["F", "\[Prime]",
     MultilineFunction->None], "[", "r", "]"}], "2"]}]], "Output",
 CellChangeTimes->{3.9783363468843727`*^9, 3.978339035047144*^9},
 CellLabel->
  "Out[191]=",ExpressionUUID->"4d0c9f86-fb57-4579-96e7-de8d196c837b"],

Cell[BoxData[
 RowBox[{
  FractionBox["1", "64"], " ", 
  SuperscriptBox["\[ExponentialE]", 
   RowBox[{
    RowBox[{"-", "4"}], " ", "\[ImaginaryI]", " ", 
    RowBox[{"F", "[", "r", "]"}]}]], " ", 
  SuperscriptBox[
   RowBox[{"(", 
    RowBox[{
     RowBox[{"-", "1"}], "+", 
     SuperscriptBox["\[ExponentialE]", 
      RowBox[{"2", " ", "\[ImaginaryI]", " ", 
       RowBox[{"F", "[", "r", "]"}]}]]}], ")"}], "2"], " ", 
  RowBox[{"(", 
   RowBox[{
    RowBox[{"69", " ", 
     SuperscriptBox["\[ExponentialE]", 
      RowBox[{"2", " ", "\[ImaginaryI]", " ", 
       RowBox[{"F", "[", "r", "]"}]}]]}], "-", 
    RowBox[{"18", " ", 
     SuperscriptBox[
      RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"]}], "+", 
    RowBox[{
     FractionBox["1", "2"], " ", 
     SuperscriptBox["\[ExponentialE]", 
      RowBox[{"2", " ", "\[ImaginaryI]", " ", 
       RowBox[{"F", "[", "r", "]"}]}]], " ", 
     RowBox[{"(", 
      RowBox[{
       RowBox[{"6", " ", 
        RowBox[{"Cos", "[", 
         RowBox[{"4", " ", "\[Theta]"}], "]"}]}], "+", 
       RowBox[{"2", " ", 
        RowBox[{"(", 
         RowBox[{"12", "+", 
          RowBox[{"5", " ", 
           RowBox[{"Cos", "[", 
            RowBox[{"4", " ", "\[Theta]"}], "]"}]}]}], ")"}], " ", 
        RowBox[{"Cos", "[", 
         RowBox[{"2", " ", 
          RowBox[{"F", "[", "r", "]"}]}], "]"}]}], "+", 
       RowBox[{"4", " ", 
        RowBox[{"(", 
         RowBox[{
          RowBox[{
           RowBox[{"Cos", "[", 
            RowBox[{"6", " ", "\[Theta]"}], "]"}], " ", 
           SuperscriptBox[
            RowBox[{"Cos", "[", "\[Phi]", "]"}], "2"]}], "+", 
          RowBox[{"2", " ", 
           RowBox[{"Cos", "[", 
            RowBox[{"2", " ", "\[Phi]"}], "]"}], " ", 
           SuperscriptBox[
            RowBox[{"Sin", "[", 
             RowBox[{"2", " ", "\[Theta]"}], "]"}], "2"]}]}], ")"}], " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", 
          RowBox[{"F", "[", "r", "]"}], "]"}], "2"]}], "-", 
       RowBox[{"4", " ", "\[ImaginaryI]", " ", 
        SuperscriptBox[
         RowBox[{"Sin", "[", "\[Theta]", "]"}], "2"], " ", 
        RowBox[{"(", 
         RowBox[{"9", "+", 
          RowBox[{"32", " ", 
           RowBox[{"Cos", "[", "\[Phi]", "]"}], " ", 
           RowBox[{"Sin", "[", "\[Theta]", "]"}]}]}], ")"}], " ", 
        RowBox[{"Sin", "[", 
         RowBox[{"2", " ", 
          RowBox[{"F", "[", "r", "]"}]}], "]"}]}], "-", 
       RowBox[{
        RowBox[{"Cos", "[", 
         RowBox[{"2", " ", "\[Theta]"}], "]"}], " ", 
        RowBox[{"(", 
         RowBox[{
          RowBox[{"-", "111"}], "+", 
          RowBox[{"33", " ", 
           RowBox[{"Cos", "[", 
            RowBox[{"2", " ", 
             RowBox[{"F", "[", "r", "]"}]}], "]"}]}], "+", 
          RowBox[{"2", " ", 
           RowBox[{"Cos", "[", 
            RowBox[{"2", " ", "\[Phi]"}], "]"}], " ", 
           SuperscriptBox[
            RowBox[{"Sin", "[", 
             RowBox[{"F", "[", "r", "]"}], "]"}], "2"]}], "+", 
          RowBox[{"64", " ", "\[ImaginaryI]", " ", 
           RowBox[{"Cos", "[", "\[Phi]", "]"}], " ", 
           SuperscriptBox[
            RowBox[{"Sin", "[", "\[Theta]", "]"}], "3"], " ", 
           RowBox[{"Sin", "[", 
            RowBox[{"2", " ", 
             RowBox[{"F", "[", "r", "]"}]}], "]"}]}]}], ")"}]}]}], ")"}]}]}], 
   ")"}], " ", 
  SuperscriptBox[
   RowBox[{
    SuperscriptBox["F", "\[Prime]",
     MultilineFunction->None], "[", "r", "]"}], "2"]}]], "Output",
 CellChangeTimes->{3.9783363468843727`*^9, 3.978339130586403*^9},
 CellLabel->
  "Out[194]=",ExpressionUUID->"9f0f6eca-0cbc-4554-8fc4-7062a9fea93b"]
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
         RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ".", 
        " ", 
        RowBox[{"F\[Phi]rSimplified", "[", 
         RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}]}], 
       "]"}]}], ",", " ", 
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
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ".", 
       " ", 
       RowBox[{"Fr\[Theta]Simplified", "[", 
        RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}]}], 
      "]"}]}], "]"}]}], ";"}], "\n", 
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
         RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}], ".", 
        " ", 
        RowBox[{"F\[Theta]\[Phi]Simplified", "[", 
         RowBox[{"r", ",", " ", "\[Theta]", ",", " ", "\[Phi]"}], "]"}]}], 
       "]"}]}], "]"}]}], ";"}], "\n"}], "\n", 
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
 CellChangeTimes->{
  3.97833642451479*^9, {3.97833876281715*^9, 3.978338763403288*^9}, {
   3.978339145738072*^9, 3.9783391710746393`*^9}},
 CellLabel->
  "In[202]:=",ExpressionUUID->"2bd842d2-e82e-4d6a-ad6c-680764866b24"],

Cell[BoxData[
 RowBox[{"-", 
  FractionBox[
   RowBox[{"8", " ", 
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
 CellChangeTimes->{3.978336451204982*^9, 3.9783387072433968`*^9, 
  3.978338764140688*^9, 3.978339133996689*^9, 3.9783391721064167`*^9},
 CellLabel->
  "Out[206]=",ExpressionUUID->"1d699aae-20bf-4859-a5c7-dffc3420384a"],

Cell[BoxData[
 RowBox[{"-", 
  FractionBox[
   RowBox[{"16", " ", 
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
 CellChangeTimes->{3.978336451204982*^9, 3.9783387072433968`*^9, 
  3.978338764140688*^9, 3.978339133996689*^9, 3.978339172202626*^9},
 CellLabel->
  "Out[207]=",ExpressionUUID->"d6a0c6f3-05ae-4c09-bba6-58a45b42fc3c"]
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
 CellChangeTimes->{{3.9783392813435793`*^9, 3.97833944705751*^9}, {
  3.978339901112751*^9, 3.978339913154416*^9}},
 CellLabel->
  "In[234]:=",ExpressionUUID->"c21bc8c7-2436-4eb1-90f8-cb6bef34134b"],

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
 CellChangeTimes->{3.978339915963695*^9},
 CellLabel->
  "Out[234]=",ExpressionUUID->"a9ed8102-64e1-4525-8134-4d10512c1068"]
}, Open  ]],

Cell[CellGroupData[{

Cell[BoxData[
 RowBox[{
  RowBox[{"Integrate", "[", 
   RowBox[{
    RowBox[{"resultsimplified", " ", "*", " ", 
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
 CellChangeTimes->{
  3.978336486301024*^9, {3.9783399198843737`*^9, 3.978339923398147*^9}, {
   3.978340499982202*^9, 3.978340502538069*^9}},
 CellLabel->
  "In[238]:=",ExpressionUUID->"6010cef5-f513-4697-b141-7ca53d86c733"],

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
 CellChangeTimes->{
  3.97833649693511*^9, {3.978339926031588*^9, 3.978339928951014*^9}, {
   3.97834056481894*^9, 3.978340569740169*^9}},
 CellLabel->
  "Out[238]=",ExpressionUUID->"ad006769-b9c1-4be6-8707-01b89cba7120"]
}, Open  ]]
},
WindowSize->{808, 522},
WindowMargins->{{213, Automatic}, {Automatic, 99}},
FrontEndVersion->"13.3 for Mac OS X ARM (64-bit) (April 11, 2023)",
StyleDefinitions->"Default.nb",
ExpressionUUID->"c268852e-27fa-4d7a-95f0-fb90a13eef41"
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
Cell[580, 22, 3291, 92, 433, "Code",ExpressionUUID->"ea77fa56-a63e-4668-9e04-a97758412350"],
Cell[3874, 116, 193, 2, 34, "Output",ExpressionUUID->"e90b7bc2-ca21-4420-b898-eb7d10f91c00"],
Cell[4070, 120, 558, 16, 37, "Output",ExpressionUUID->"9b14b500-1ffd-4f5f-910a-b00ffb5381c8"]
}, Open  ]],
Cell[CellGroupData[{
Cell[4665, 141, 765, 21, 52, "Code",ExpressionUUID->"5d0bdfed-f374-4113-b546-f6e9634ef767"],
Cell[5433, 164, 152, 2, 34, "Output",ExpressionUUID->"1913f318-ff53-4d5f-a0a7-fe00e62b0810"]
}, Open  ]],
Cell[5600, 169, 694, 20, 129, "Code",ExpressionUUID->"a85c0cc2-b7f3-4b69-8e74-76683ef56e4b"],
Cell[CellGroupData[{
Cell[6319, 193, 406, 10, 52, "Code",ExpressionUUID->"767e328a-dc2c-442e-a1c4-2ddd892fea8c"],
Cell[6728, 205, 296, 9, 34, "Output",ExpressionUUID->"2d545885-21a1-4cf8-97a3-1e57f9a49cb9"]
}, Open  ]],
Cell[CellGroupData[{
Cell[7061, 219, 1712, 51, 167, "Code",ExpressionUUID->"52839d45-12b7-49f0-b480-71920fd203f9"],
Cell[8776, 272, 475, 14, 54, "Output",ExpressionUUID->"e536cf54-19d6-4929-9497-73598166344b"]
}, Open  ]],
Cell[CellGroupData[{
Cell[9288, 291, 5581, 160, 395, "Code",ExpressionUUID->"4a3cb726-13d8-4f57-a5f8-380aa38408e7"],
Cell[14872, 453, 1966, 56, 60, "Output",ExpressionUUID->"6abd7347-fcd2-4b43-aa92-f89c3d0d7a48"],
Cell[16841, 511, 1206, 33, 60, "Output",ExpressionUUID->"66672fc3-3ad4-4dfb-b368-21603d6d72e3"],
Cell[18050, 546, 809, 24, 37, "Output",ExpressionUUID->"9993286e-17a5-4d40-b55d-e13b250ec8d5"]
}, Open  ]],
Cell[CellGroupData[{
Cell[18896, 575, 4359, 128, 376, "Code",ExpressionUUID->"79710517-63f7-4d3a-a3a1-54b54210b205"],
Cell[23258, 705, 2135, 62, 56, "Output",ExpressionUUID->"152e4937-4a79-497a-9ae1-d91bd44396cc"],
Cell[25396, 769, 1377, 39, 56, "Output",ExpressionUUID->"1484ff82-cc5d-4952-b218-a06d7e601442"],
Cell[26776, 810, 863, 25, 37, "Output",ExpressionUUID->"aa6d66c9-0cb9-42ca-b2b1-824804eda2ab"]
}, Open  ]],
Cell[CellGroupData[{
Cell[27676, 840, 5777, 163, 338, "Code",ExpressionUUID->"7c78365f-3424-4dd3-a2bf-e0b7a19ac2c9"],
Cell[33456, 1005, 376, 10, 34, "Output",ExpressionUUID->"f0d26dc6-8d02-43aa-8394-7d425ccd09a2"],
Cell[33835, 1017, 1981, 57, 74, "Output",ExpressionUUID->"4d0c9f86-fb57-4579-96e7-de8d196c837b"],
Cell[35819, 1076, 3645, 100, 167, "Output",ExpressionUUID->"9f0f6eca-0cbc-4554-8fc4-7062a9fea93b"]
}, Open  ]],
Cell[CellGroupData[{
Cell[39501, 1181, 3662, 97, 243, "Code",ExpressionUUID->"2bd842d2-e82e-4d6a-ad6c-680764866b24"],
Cell[43166, 1280, 846, 24, 55, "Output",ExpressionUUID->"1d699aae-20bf-4859-a5c7-dffc3420384a"],
Cell[44015, 1306, 798, 22, 55, "Output",ExpressionUUID->"d6a0c6f3-05ae-4c09-bba6-58a45b42fc3c"]
}, Open  ]],
Cell[CellGroupData[{
Cell[44850, 1333, 1565, 44, 129, "Code",ExpressionUUID->"c21bc8c7-2436-4eb1-90f8-cb6bef34134b"],
Cell[46418, 1379, 802, 24, 55, "Output",ExpressionUUID->"a9ed8102-64e1-4525-8134-4d10512c1068"]
}, Open  ]],
Cell[CellGroupData[{
Cell[47257, 1408, 805, 20, 52, "Code",ExpressionUUID->"6010cef5-f513-4697-b141-7ca53d86c733"],
Cell[48065, 1430, 951, 27, 55, "Output",ExpressionUUID->"ad006769-b9c1-4be6-8707-01b89cba7120"]
}, Open  ]]
}
]
*)

