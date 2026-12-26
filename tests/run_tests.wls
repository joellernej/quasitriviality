#!/usr/bin/env wolframscript
(* ::Package:: *)

(*
   Self-contained test suite for QuasiTriviality.m.
   Run from the repository root with:
       wolframscript -file tests/run_tests.wls
*)

passed = 0;
failed = 0;

check[name_String, expr_] :=
    If[ TrueQ[expr],
        passed++;
        Print["[PASS] ", name],
        failed++;
        Print["[FAIL] ", name, " (got: ", InputForm[expr], ")"]
    ];

checkAborts[name_String, expr_] :=
    Module[ {res},
        res = Quiet @ CheckAbort[expr, $Aborted];
        check[name, res === $Aborted]
    ];
SetAttributes[checkAborts, HoldRest];

(* Create a Global`\[Lambda] BEFORE loading QuasiTriviality.m to verify shadowing safety *)
preExistingLambdaExpr = 2 \[Lambda] \[Phi][u[x]] + D[\[Phi][u[x]], x];

pkgPath = FileNameJoin[{DirectoryName[$InputFileName], "..", "QuasiTriviality.m"}];
If[ !FileExistsQ[pkgPath],
    pkgPath = FileNameJoin[{Directory[], "QuasiTriviality.m"}]
];
Print["Loading package from: ", pkgPath];
Get[pkgPath];

(* Verify reload works without Protected::write warnings *)
Quiet[Get[pkgPath]];

(* ======================================================================== *)
(* 1. Usage messages for all exported symbols                               *)
(* ======================================================================== *)
exportedSyms = {
    QuasiTriviality`reducingTransformation,
    QuasiTriviality`reducingVector,
    QuasiTriviality`getVectorFromTransformation,
    QuasiTriviality`invertMiura,
    QuasiTriviality`checkGrading,
    QuasiTriviality`exponentialMap,
    QuasiTriviality`applyVector,
    QuasiTriviality`extractEquationsFromExpression,
    QuasiTriviality`schoutenBracketVecVec,
    QuasiTriviality`schoutenBracketVecHamOp,
    QuasiTriviality`transformHamiltonianOperator,
    QuasiTriviality`transformVector,
    QuasiTriviality`calcWithInitialCondition,
    QuasiTriviality`\[Lambda]
};
check["All 14 exported symbols have non-empty ::usage",
    And @@ (StringQ[#::usage] && StringLength[#::usage] > 10 & /@ exportedSyms)
];

(* ======================================================================== *)
(* 2. checkGrading                                                          *)
(* ======================================================================== *)
check["checkGrading accepts KdV*eps",
    checkGrading[(u[x] u'[x] + 1/12 \[Epsilon]^2 u'''[x] + O[\[Epsilon]]^5) * \[Epsilon], u[x], x]
];
check["checkGrading accepts Log[u'[x]] term",
    checkGrading[u[x] + \[Epsilon] u'[x] Log[u'[x]] + O[\[Epsilon]]^3, u[x], x]
];
check["checkGrading accepts unexpanded rational expression",
    checkGrading[u[x] + \[Epsilon]^2 (u''[x]^2 + u'[x] u'''[x]) / (u'[x]^2 + u'[x]^2) + O[\[Epsilon]]^3, u[x], x]
];
check["checkGrading rejects wrong degree",
    !checkGrading[u[x] + \[Epsilon] u''[x] + O[\[Epsilon]]^3, u[x], x]
];
check["checkGrading rejects cross-order cancelling wrong degrees",
    !checkGrading[\[Epsilon] u'[x]^2 - \[Epsilon]^2 u'[x]^3 + O[\[Epsilon]]^3, u[x], x]
];

(* ======================================================================== *)
(* 3. exponentialMap, applyVector, schoutenBracketVecVec                    *)
(* ======================================================================== *)
check["exponentialMap on scalar shift",
    exponentialMap[D[#, x] &, x^2, 3] === x^2 + 2 x + 1
];
check["applyVector non-SeriesData",
    Expand[applyVector[u'[x], u[x] u''[x], u[x], x] - (u'[x] u''[x] + u[x] u'''[x])] === 0
];
check["schoutenBracketVecVec antisymmetry (non-SeriesData)",
    Expand[schoutenBracketVecVec[u[x] u'[x], u'''[x], u[x], x] +
           schoutenBracketVecVec[u'''[x], u[x] u'[x], u[x], x]] === 0
];
check["schoutenBracketVecVec non-SeriesData with Infinity 5th arg",
    Expand[schoutenBracketVecVec[u[x] u'[x], u'''[x], u[x], x, Infinity] -
           schoutenBracketVecVec[u[x] u'[x], u'''[x], u[x], x]] === 0
];
checkAborts["schoutenBracketVecVec non-SeriesData with finite 5th arg aborts",
    schoutenBracketVecVec[u[x] u'[x], u'''[x], u[x], x, 3]
];

(* ======================================================================== *)
(* 4. KdV equation to O[\[Epsilon]]^5                                       *)
(* ======================================================================== *)
KdV = u[x] u'[x] + 1/12 \[Epsilon]^2 u'''[x] + O[\[Epsilon]]^5;
Hopf = u[x] u'[x] + O[\[Epsilon]]^5;

redTransKdV = reducingTransformation[KdV, u[x], x];
invTransKdV = invertMiura[redTransKdV, x];
redVecFromTransKdV = getVectorFromTransformation[redTransKdV, x];
redVecDirectKdV = reducingVector[KdV, u[x], x];

expectedV2KdV = u''[x]^2 / (24 u'[x]^2) - u'''[x] / (24 u'[x]);
expectedU2KdV = -expectedV2KdV;
expectedV4KdV = u''[x]^5 / (72 u'[x]^6) - 11 u''[x]^3 u'''[x] / (288 u'[x]^5) +
    7 u''[x] u'''[x]^2 / (384 u'[x]^4) + u''[x]^2 D[u[x], {x, 4}] / (60 u'[x]^4) -
    37 u'''[x] D[u[x], {x, 4}] / (5760 u'[x]^3) - 29 u''[x] D[u[x], {x, 5}] / (5760 u'[x]^3) +
    D[u[x], {x, 6}] / (1152 u'[x]^2);
expectedU4KdV = u''[x]^5 / (18 u'[x]^6) - 35 u''[x]^3 u'''[x] / (288 u'[x]^5) +
    19 u''[x] u'''[x]^2 / (384 u'[x]^4) + 17 u''[x]^2 D[u[x], {x, 4}] / (480 u'[x]^4) -
    73 u'''[x] D[u[x], {x, 4}] / (5760 u'[x]^3) - 41 u''[x] D[u[x], {x, 5}] / (5760 u'[x]^3) +
    D[u[x], {x, 6}] / (1152 u'[x]^2);

check["KdV reducingTransformation eps^2 coefficient",
    Expand[Coefficient[redTransKdV, \[Epsilon], 2] - expectedV2KdV] === 0
];
check["KdV reducingTransformation eps^4 coefficient",
    Expand[Coefficient[redTransKdV, \[Epsilon], 4] - expectedV4KdV] === 0
];
check["KdV invertMiura eps^2 coefficient",
    Expand[Coefficient[invTransKdV, \[Epsilon], 2] - expectedU2KdV] === 0
];
check["KdV invertMiura eps^4 coefficient",
    Expand[Coefficient[invTransKdV, \[Epsilon], 4] - expectedU4KdV] === 0
];
check["KdV invertMiura[invertMiura[redTrans]] == redTrans",
    Expand[Normal[invertMiura[invTransKdV, x] - redTransKdV]] === 0
];
check["KdV reducingVector == getVectorFromTransformation[reducingTransformation]",
    Expand[Normal[redVecDirectKdV - redVecFromTransKdV]] === 0
];
check["KdV transformVector[-X, KdV] == Hopf",
    Expand[Normal[transformVector[-redVecDirectKdV, KdV, u[x], x] - Hopf]] === 0
];
check["KdV transformVector[X, Hopf] == KdV",
    Expand[Normal[transformVector[redVecDirectKdV, Hopf, u[x], x] - KdV]] === 0
];

(* Hamiltonian operator transformation for KdV using pre-existing Global`\[Lambda] *)
hamOpKdV = preExistingLambdaExpr + O[\[Epsilon]]^5;
transformedHamOpKdV = transformHamiltonianOperator[redVecDirectKdV, hamOpKdV, u[x], x];
bracketEqsKdV = extractEquationsFromExpression[transformedHamOpKdV, u[x], x] /. u[x] -> u;
check["KdV bracketEquations non-empty (shadowed Global`\[Lambda] handled)",
    Length[bracketEqsKdV] >= 1
];
kdvPhiSol = Flatten @ DSolve[bracketEqsKdV[[1]], \[Phi], u];
check["KdV DSolve solution satisfies all bracketEquations",
    And @@ Simplify[bracketEqsKdV /. kdvPhiSol]
];
check["KdV linear ansatz \[Phi](u) = c1 + c2 u satisfies all bracketEquations",
    And @@ Simplify[bracketEqsKdV /. \[Phi] -> Function[{u}, c1 + c2 u]]
];
kdvLocalOp = Expand[Normal[transformedHamOpKdV /. \[Phi] -> Function[{u}, 1 + u]]];
kdvExpectedOp = Expand[2 \[Lambda] (1 + u[x]) + u'[x] + 1/4 \[Epsilon]^2 \[Lambda]^3];
check["KdV transformed local Hamiltonian operator matches bi-Hamiltonian pair",
    Expand[kdvLocalOp - kdvExpectedOp] === 0
];

(* ======================================================================== *)
(* 5. calcWithInitialCondition -> True and general f(u) = a(u)              *)
(* ======================================================================== *)
redTransKdVIC = reducingTransformation[KdV, u[x], x, calcWithInitialCondition -> True];
check["KdV calcWithInitialCondition -> True introduces x[0]'[u[x]]",
    !FreeQ[redTransKdVIC, Derivative[1][x[0]][u[x]]]
];
redTransGen = reducingTransformation[
    a[u[x]] u'[x] + \[Epsilon]^2 u'''[x] + O[\[Epsilon]]^3, u[x], x
];
expectedV2Gen =
    -(a''[u[x]]^2 / a'[u[x]]^3) u'[x]^2 +
    (a''[u[x]] / a'[u[x]]^2) u''[x] +
    (a'''[u[x]] / (2 a'[u[x]]^2)) u'[x]^2 +
    u''[x]^2 / (2 a'[u[x]] u'[x]^2) -
    u'''[x] / (2 a'[u[x]] u'[x]);
check["General f(u) = a[u] reducingTransformation matches exact formula",
    Head[redTransGen] === SeriesData && redTransGen[[5]] === 3 &&
    Expand[Coefficient[redTransGen, \[Epsilon], 2] - expectedV2Gen] === 0
];
redVecGen = reducingVector[
    a[u[x]] u'[x] + \[Epsilon]^2 u'''[x] + O[\[Epsilon]]^3, u[x], x
];
check["General f(u) = a[u] reducingVector matches getVectorFromTransformation",
    Expand[Normal[redVecGen - getVectorFromTransformation[redTransGen, x]]] === 0
];

(* ======================================================================== *)
(* 6. Sawada-Kotera equation to O[\[Epsilon]]^7                             *)
(* ======================================================================== *)
SK = 5 w[x]^2 w'[x] + 5 \[Epsilon]^2 w'[x] w''[x] + 5 \[Epsilon]^2 w[x] w'''[x] +
     \[Epsilon]^4 D[w[x], {x, 5}] + O[\[Epsilon]]^7;
SKDispLess = 5 w[x]^2 w'[x] + O[\[Epsilon]]^7;

redTransSK = reducingTransformation[SK, w[x], x];
redVecSK = reducingVector[SK, w[x], x];
check["Sawada-Kotera reducingVector == getVectorFromTransformation[reducingTransformation]",
    Expand[Normal[redVecSK - getVectorFromTransformation[redTransSK, x]]] === 0
];
check["Sawada-Kotera transformVector[-X, SK] == 5 w^2 w_x",
    Expand[Normal[transformVector[-redVecSK, SK, w[x], x] - SKDispLess]] === 0
];

hamOpSK = (2 QuasiTriviality`\[Lambda] # + D[#, x] &)[\[Phi][w[x]]] + O[\[Epsilon]]^7;
transformedHamOpSK = transformHamiltonianOperator[redVecSK, hamOpSK, w[x], x];
bracketEqsSK = extractEquationsFromExpression[transformedHamOpSK, w[x], x] /. w[x] -> w;
check["Sawada-Kotera linear \[Phi](w) = c w satisfies all bracketEquations",
    DeleteDuplicates[Simplify[bracketEqsSK /. \[Phi] -> Function[{w}, c w]]] === {True}
];
check["Sawada-Kotera constant \[Phi](w) = 1 violates bracketEquations",
    DeleteDuplicates[Simplify[bracketEqsSK /. \[Phi] -> Function[{w}, 1]]] =!= {True}
];
check["Sawada-Kotera \[Phi](w) = w^(2/3) violates bracketEquations at O(\[Epsilon]^6)",
    DeleteDuplicates[Simplify[bracketEqsSK /. \[Phi] -> Function[{w}, w^(2/3)]]] =!= {True}
];
skLocalOp = Expand[Normal[transformedHamOpSK /. \[Phi] -> Function[{w}, w]]];
skExpectedOp = Expand[2 QuasiTriviality`\[Lambda] w[x] + w'[x] + 1/2 \[Epsilon]^2 QuasiTriviality`\[Lambda]^3];
check["Sawada-Kotera unique local Hamiltonian operator matches 2 w D + w_x + (1/2) eps^2 D^3",
    Expand[skLocalOp - skExpectedOp] === 0
];

(* ======================================================================== *)
(* 6b. Formal integrability test: linear-dispersion / ILW ansatz (O(eps^9)) *)
(* ======================================================================== *)
linEq = u[x] u'[x] + c1 \[Epsilon]^2 u'''[x] +
        c2 \[Epsilon]^4 Derivative[5][u][x] +
        c3 \[Epsilon]^6 Derivative[7][u][x] + O[\[Epsilon]]^9;
redVecLin = reducingVector[linEq, u[x], x];
symFlowLin = transformVector[redVecLin, g[u[x]] u'[x] + O[\[Epsilon]]^9, u[x], x];
intEqsLin = extractEquationsFromExpression[symFlowLin, u[x], x, g];
check["Linear-dispersion 8-integrability test yields exact ILW Bernoulli condition 10 c2^2 == 7 c1 c3",
    intEqsLin === {10 c2^2 == 7 c1 c3}
];

(* ======================================================================== *)
(* 7. Edge-case tests for extractEquationsFromExpression & guards           *)
(* ======================================================================== *)
multiLamExpr = SeriesData[\[Epsilon], 0,
    {(c1[u[x]] QuasiTriviality`\[Lambda] + c2[u[x]] QuasiTriviality`\[Lambda]^3) / u'[x]},
    1, 2, 1];
multiLamEqs = extractEquationsFromExpression[multiLamExpr, u[x], x];
check["extractEquationsFromExpression splits distinct powers of \[Lambda]",
    Sort[multiLamEqs] === Sort[{c1[u[x]] == 0, c2[u[x]] == 0}]
];

logExpr = SeriesData[\[Epsilon], 0,
    {c1[u[x]] u'[x] + c2[u[x]] Log[u'[x]] + c3[u[x]] u''[x] Log[u'[x]]},
    1, 2, 1];
logEqs = extractEquationsFromExpression[logExpr, u[x], x];
check["extractEquationsFromExpression extracts Log[u'[x]] non-local obstructions",
    Sort[logEqs] === Sort[{c2[u[x]] == 0, c3[u[x]] == 0}]
];

multiExtraExpr = SeriesData[\[Epsilon], 0,
    {(a1[u[x]] f[u[x]] + a2[u[x]] g'[u[x]]) / u'[x]},
    1, 2, 1];
multiExtraEqs = extractEquationsFromExpression[multiExtraExpr, u[x], x, f, g];
check["extractEquationsFromExpression supports multiple extraArbitraryFunction args",
    Sort[multiExtraEqs] === Sort[{a1[u[x]] == 0, a2[u[x]] == 0}]
];

check["extractEquationsFromExpression returns {} for purely local series",
    extractEquationsFromExpression[2 QuasiTriviality`\[Lambda] u[x] + u'[x] + O[\[Epsilon]]^3, u[x], x] === {}
];

(* Regression tests for symbolic parameter denominators (no ExpandAll denominator blowup) *)
expandedDenExpr = SeriesData[\[Epsilon], 0,
    {c1[u[x]] / (u'[x] + 2 b u'[x] + b^2 u'[x]) + c2[u[x]] Log[u'[x] + b u'[x]]},
    1, 2, 1];
expandedDenEqs = extractEquationsFromExpression[expandedDenExpr, u[x], x];
check["extractEquationsFromExpression catches expanded Plus denominator and Log[(1+b) u'[x]]",
    Sort[Simplify[expandedDenEqs, b != -1]] === Sort[{c1[u[x]] == 0, c2[u[x]] == 0}]
];

(* Symbolic b-parameterized Camassa-Holm b-family to O[\[Epsilon]]^5 *)
bFamRHS = -(b + 1) u[x] u'[x] + \[Epsilon]^2 (b u'[x] u''[x] + u[x] u'''[x]);
bFamEq = Expand[bFamRHS + \[Epsilon]^2 D[bFamRHS, {x, 2}] + \[Epsilon]^4 D[bFamRHS, {x, 4}]] + O[\[Epsilon]]^5;
redVecB = reducingVector[bFamEq, u[x], x];
hamOpB = (2 QuasiTriviality`\[Lambda] # + D[#, x] &)[\[Phi][u[x]]] + O[\[Epsilon]]^5;
transformedHamOpB = transformHamiltonianOperator[redVecB, hamOpB, u[x], x];
bracketEqsB = extractEquationsFromExpression[transformedHamOpB, u[x], x] /. u[x] -> u;
check["Symbolic b-family transformHamiltonianOperator yields non-empty obstructions",
    Length[bracketEqsB] >= 1 &&
    !FreeQ[transformedHamOpB, u'[x]^(-1)] &&
    FreeQ[transformedHamOpB, Power[Plus[___, Times[___, u'[x]], ___], _?(# < 0 &)]]
];
(* Symbolic b-parameterized non-integrable viscous PDE to O[\[Epsilon]]^4:
   verifies transformVector preserves factored denominators and extractEquationsFromExpression
   catches the O[\[Epsilon]^3] non-local integrability obstruction *)
viscBEq = -(b + 1) u[x] u'[x] + \[Epsilon] u[x] u''[x] + O[\[Epsilon]]^4;
redVecViscB = reducingVector[viscBEq, u[x], x];
symFlowViscB = transformVector[redVecViscB, g[u[x]] u'[x] + O[\[Epsilon]]^4, u[x], x];
intEqsViscB = extractEquationsFromExpression[symFlowViscB, u[x], x, g];
check["Symbolic b-parameterized transformVector preserves factored denominators and yields obstructions",
    Length[intEqsViscB] >= 1 &&
    !FreeQ[symFlowViscB, u'[x]^(-1)] &&
    FreeQ[symFlowViscB, Power[Plus[___, Times[___, u'[x]], ___], _?(# < 0 &)]]
];

(* Input validation guards *)
checkAborts["invertMiura rejects non-first-kind Miura v[x]^2/2 + eps v'[x]",
    invertMiura[v[x]^2/2 + \[Epsilon] v'[x] + O[\[Epsilon]]^3, x]
];
checkAborts["getVectorFromTransformation rejects non-first-kind Miura",
    getVectorFromTransformation[v[x]^2/2 + \[Epsilon] v'[x] + O[\[Epsilon]]^3, x]
];
checkAborts["schoutenBracketVecHamOp rejects negative starting power",
    schoutenBracketVecHamOp[
        SeriesData[\[Epsilon], 0, {u'[x]}, -1, 2, 1],
        2 QuasiTriviality`\[Lambda] u[x] + u'[x] + O[\[Epsilon]]^3,
        u[x], x
    ]
];
checkAborts["transformHamiltonianOperator rejects order-0 vector field",
    transformHamiltonianOperator[
        u[x] u'[x] + O[\[Epsilon]]^3,
        2 QuasiTriviality`\[Lambda] u[x] + u'[x] + O[\[Epsilon]]^3,
        u[x], x
    ]
];
checkAborts["transformVector rejects order-0 vector field",
    transformVector[
        u[x] u'[x] + O[\[Epsilon]]^3,
        u[x] u'[x] + O[\[Epsilon]]^3,
        u[x], x
    ]
];
emptySeries = SeriesData[\[Epsilon], 0, {}, 0, 0, 1];
checkAborts["reducingTransformation rejects empty SeriesData[..., {}, 0, 0, 1]",
    reducingTransformation[emptySeries, u[x], x]
];
checkAborts["reducingVector rejects empty SeriesData[..., {}, 0, 0, 1]",
    reducingVector[emptySeries, u[x], x]
];
checkAborts["invertMiura rejects empty SeriesData[..., {}, 0, 0, 1]",
    invertMiura[emptySeries, x]
];
checkAborts["getVectorFromTransformation rejects empty SeriesData[..., {}, 0, 0, 1]",
    getVectorFromTransformation[emptySeries, x]
];
checkAborts["reducingTransformation rejects non-hydrodynamic leading term u'[x]^2",
    reducingTransformation[u[x] u'[x]^2 + O[\[Epsilon]]^3, u[x], x]
];
checkAborts["reducingVector rejects constant f(u)",
    reducingVector[u'[x] + \[Epsilon]^2 u'''[x] + O[\[Epsilon]]^3, u[x], x]
];

(* ======================================================================== *)
(* Summary                                                                  *)
(* ======================================================================== *)
Print["\n=========================================="];
Print["Tests passed: ", passed, "  |  Tests failed: ", failed];
Print["=========================================="];
Exit[If[failed === 0, 0, 1]];
