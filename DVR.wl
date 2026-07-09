(* ::Package:: *)

BeginPackage["DVR`"];
Needs["NumericalCalculus`"];
Needs["MolecularConstants`"];

DVR::usage = "DVR[curveFile, m1, m2, molecule, jmax, maxrange:50, rotgFile:'', vibgFile:'',] Finds rovibrational states for a given molecule and the provided PEC.";
DVRuncertainties::usage = "DVRuncertainties[curveFile, m1, m2, molecule, jmax, maxrange:50, rotgFile:'', vibgFile:'',] Finds rovibrational states for a given molecule and the provided PEC.";


Begin["`Private`"];


(* ::Section:: *)
(*Diagonalization*)


Evj[Vf_, j_, scalling_, mRed_, rotg_, vibg_, dvibg_, vibrationalMatrixInput_:Null, centrifugalMatrixInput_:Null]:= Module[{V},

effMRedVib[r_]:= mRed (1 + memp vibg[r]);
effMRedVibDerivative[r_]:= mRed memp dvibg[r];
effMRedRot[r_]:= mRed (1 + memp rotg[r]);

V[r_]:=Vf[r]*scalling; 


rToX[r_] := Log[r];
xToR[x_] := Exp[x];


firstR = 1.5;
lastR = 800;
dist = rToX[lastR]-rToX[firstR];
nn = 2000;

gridEl[a_] := rToX[firstR] + a*(dist)/nn;
gridElOff[a_, b_]:= rToX[firstR] + (a+b)/2*(dist)/nn;

ii=Range[nn-1];
vibrationalMatrix = vibrationalMatrixInput;
centrifugalMatrix = centrifugalMatrixInput;

If[centrifugalMatrix === Null,
	centrifugalV[r_]:= 1/(2 effMRedRot[r] r^2);
	centrifugalMatrix = DiagonalMatrix[centrifugalV[xToR[gridEl[ii]]]];
];

If[vibrationalMatrix === Null, 
	mii=Table[Range[nn-1],{i,1,nn-1}];
	mjj=Transpose[mii];
	mid=IdentityMatrix[IntegerPart[(nn-1)]];
	ipj=mii+mjj+mid;
	imj=mii-mjj+mid;
	
	kineticDiagonalMatrix = DiagonalMatrix[
	Module[{x, mRedVib},
		 x= xToR[gridEl[ii]];
		 mRedVib = effMRedVib[x];
		1./4. (1./(2. x^2 *mRedVib) -x* effMRedVibDerivative[x]/mRedVib^2 ) + 
		
		- 1./(2. x * mRedVib)( 
		(*Terms from d^2/dx^2 *)
		((1./x *Pi^2/(2. (dist)^2 ))(-(2. nn^2 + 1.)/3. + 1./Sin[Pi ii/nn]^2)) +
		(*Terms from d/dx *)
		- effMRedVibDerivative[x]/mRedVib (- Pi/(2. (dist)) Cot[Pi ii/nn])
		) ]
	];
	
	
	kineticOffdiagonalMatrix = 
	    Module[{x, mRedVib},
	    x = xToR[rToX[firstR] + (ipj)/2.*(rToX[lastR]- rToX[firstR])/nn];
	    mRedVib = effMRedVib[x];
	      -1./(2. x * mRedVib) *
	        ((1./x * Pi^2/(2. (dist)^2) * (-1.)^(imj) * 
	          (1./Sin[Pi (ipj)/(2. nn)]^2 - 1./Sin[Pi (imj)/(2. nn)]^2)) +
	         (- effMRedVibDerivative[x]/mRedVib * (-1.)*Pi/(2. (dist)) * (-1.)^(imj) *
	           (Cot[Pi (ipj)/(2. nn)] + Cot[Pi (imj)/(2. nn)]))
	        )
	    ];
	
	vibrationalMatrix = kineticOffdiagonalMatrix - DiagonalMatrix[Diagonal[kineticOffdiagonalMatrix]] + kineticDiagonalMatrix + DiagonalMatrix[V[xToR[gridEl[ii]]]];
];

fullMatrix = vibrationalMatrix + j(j+1)centrifugalMatrix;

eigen = Transpose[Eigensystem[fullMatrix]];

bound = SortBy[{N[#[[1]]]/cmtoEh, #[[2]]} & /@ Select[eigen, First[#]/cmtoEh < 0 &], First];

wavefunctions = bound[[All, 2]];

wavefunctionsNormalized = Table[
  Module[{psiv, norm},
    psiv = Table[Module[{r = xToR[gridEl[i]]},
      {r, wavefunction[[i]]/Sqrt[r]}
      ],
      {i, 1, nn-1}
    ];
    
    norm = Total[
      (psiv[[ii[[2 ;;]] - 1, 2]]^2 + psiv[[ii[[2 ;;]], 2]]^2)/2 *
      (psiv[[ii[[2 ;;]], 1]] - psiv[[ii[[2 ;;]] - 1, 1]])
    ];
    
	
    psiv[[All, 2]] = psiv[[All, 2]]/Sqrt[norm];

    psiv
  ],
  {wavefunction, wavefunctions}
];

If[vibrationalMatrixInput =!= Null, vibrationalMatrix = Null];
If[centrifugalMatrixInput =!= Null, centrifugalMatrix = Null];

Return[<|"energies" -> bound[[All, 1]], "wavefunctions"-> wavefunctionsNormalized, "vibrationalMatrix"->vibrationalMatrix, "centrifugalMatrix"-> centrifugalMatrix|>];
result

]


(* ::Section::Closed:: *)
(*Parse and save results to files*)


ExportRovibStates[energies_, molecule_, workDir_, uncertainties_:False] := Module[{}, 
	maxJ = Max[Length /@ energies];
	
	paddedEnergies = PadRight[#, maxJ, ""] & /@ energies;
	
	rectEnergies = Transpose[paddedEnergies];
	
	rows = Table[
	   Prepend[rectEnergies[[v + 1]], "v = " <> ToString[v]],
	   {v, 0, Length[rectEnergies] - 1}
	];
	
	numJ = Length[paddedEnergies];
	header = Prepend[Table["j = " <> ToString[j], {j, 0, numJ - 1}], ""];
	
	csvData = Prepend[rows, header];
	csvDataRounded = Map[If[NumberQ[#], ToString[NumberForm[#, {Infinity, 3}, NumberPadding -> {"", "0"}, NumberFormat -> (Row[{#1}] &)]], #] &, csvData, {2}];

	uncertaintiesName = "";
	If[uncertainties == True, uncertaintiesName="_uncertainties"];
	exportPath = FileNameJoin[{workDir,"final-curves",molecule,molecule~~"_rovibrational_states"~~uncertaintiesName~~".csv"}];
	Export[exportPath, csvData, "CSV","TextDelimiters" -> None];
	
	exportPathRounded = FileNameJoin[{workDir,"final-curves",molecule,molecule~~"_rovibrational_states"~~uncertaintiesName~~"_rounded.csv"}];
	Export[exportPathRounded, csvDataRounded, "CSV","TextDelimiters" -> None];
]

trimAndSubtract2D[a_List, b_List] := Module[{r, cols},
  r    = Min[Length[a], Length[b]];
  cols = MapThread[Min[Length[#1], Length[#2]] &, {a[[;; r]], b[[;; r]]}];
  MapThread[Take[#1, #3] - Take[#2, #3] &, {a[[;; r]], b[[;; r]], cols}]
]

trimAndSubtract1D[a_List, b_List] := Module[{n},
  n = Min[Length[a], Length[b]];
  Take[a, n] - Take[b, n]
]

ExportVTransitions[energies_, molecule_, workDir_, uncertainties_:False] := Module[{},

	vValues = energies[[1]];
	
	eDiff = Abs[Rest[vValues] - Most[vValues]];
	
	csvData = Prepend[
	   Table[
	      {"v = " <> ToString[v], eDiff[[v + 1]]},
	      {v, 0, Length[eDiff] - 1}
	   ],
	   {"v", "E_diff [cm^(-1)]"}
	];
	
	csvDataRounded = Map[
	   If[NumberQ[#],
	      ToString[NumberForm[#, {Infinity, 3}, NumberPadding -> {"", "0"}, NumberFormat -> (Row[{#1}] &)]],
	      #
	   ] &,
	   csvData,
	   {2}
	];
	
	uncertaintiesName = "";
	If[uncertainties == True, uncertaintiesName="_uncertainties"];
	
	exportPath = FileNameJoin[{workDir,"final-curves",molecule,molecule~~"_v_transitions"~~uncertaintiesName~~".csv"}];
	exportPathRounded = FileNameJoin[{workDir,"final-curves",molecule,molecule~~"_v_transitions"~~uncertaintiesName~~"_rounded.csv"}];
	
	Export[exportPath, csvData, "CSV","TextDelimiters" -> None];
	Export[exportPathRounded, csvDataRounded, "CSV","TextDelimiters" -> None];
]

ExportRovibRotationalDiffsJ0J1J2[energies_, molecule_, workDir_, uncertainties_:False] := Module[
    {maxV, paddedEnergies, rectEnergies, numV, csvData, csvDataRounded, header, rows, exportPath, exportPathRounded, diffs},
    
    maxV = Max[Length /@ energies];
    paddedEnergies = PadRight[#, maxV, ""] & /@ energies;
    rectEnergies = Transpose[paddedEnergies];
    numV = Length[rectEnergies];
    
    diffs = Table[
       If[rectEnergies[[v, 1]] === "", {"", ""}, {Abs[rectEnergies[[v, 2]] - rectEnergies[[v, 1]]], Abs[rectEnergies[[v, 3]] - rectEnergies[[v, 1]]]}],
       {v, numV}
    ];
    
    header = {"v", "E_diff (j=0 -> j=1) [cm^(-1)]", "E_diff (j=0 -> j=2) [cm^(-1)]"};
    
    rows = Table[
       Prepend[diffs[[v]], "v = " <> ToString[v - 1]],
       {v, 1, numV}
    ];
    
    csvData = Prepend[rows, header];
    
    csvDataRounded = Map[
       If[NumberQ[#],
          ToString[NumberForm[#, {Infinity, 3}, NumberPadding -> {"", "0"}, NumberFormat -> (Row[{#1}] &)]],
          #
       ] &,
       csvData,
       {2}
    ];
    
    uncertaintiesName = "";
	If[uncertainties == True, uncertaintiesName="_uncertainties"];
    
    exportPath = FileNameJoin[{workDir, "final-curves", molecule, molecule <> "_rovibrational_rotational_diffs_j0j1j2"~~uncertaintiesName~~".csv"}];
    exportPathRounded = FileNameJoin[{workDir, "final-curves", molecule, molecule <> "_rovibrational_rotational_diffs_j0j1j2"~~uncertaintiesName~~"_rounded.csv"}];

    Export[exportPath, csvData, "CSV"];
    Export[exportPathRounded, csvDataRounded, "CSV"];
]


ParseAndSave[energies_, molecule_,workDir_] := Module[{}, 
	ExportRovibStates[energies, molecule, workDir];
	ExportVTransitions[energies, molecule, workDir];
	ExportRovibRotationalDiffsJ0J1J2[energies, molecule, workDir];
]

ParseAndSaveUncertainties[energies_, energiesPlus_, energiesMinus_, molecule_,workDir_] := Module[{}, 
	ExportRovibStates[Abs[trimAndSubtract2D[energiesPlus, energiesMinus]]/2, molecule, workDir, True];
	ExportVTransitions[trimAndSubtract2D[energiesPlus, energiesMinus]/2, molecule, workDir, True];
	ExportRovibRotationalDiffsJ0J1J2[trimAndSubtract2D[energiesPlus, energiesMinus]/2, molecule, workDir, True];
]


(* ::Section:: *)
(*Import, setup*)


DVR[workDir_, curveFile_, m1_, m2_, molecule_, jmax_, maxRange_:50,rotgFile_:"", vibgFile_:""] := Module[{mRed, Vf, rotgf, vibgf}, 
mRed = m1 m2/(m1 + m2) * massunit;
Print[curveFile];
V = Import[curveFile,  {"Table", "Data", All, {1,2}}, FieldSeparators -> ";", HeaderLines->1];


Vin = Interpolation[V, Method-> "Spline"];

Vf[r_] = If[r < maxRange, Vin[r], multipolepotential[molecule][r]] * cmtoEh; 
SetAttributes[Vf, Listable];

FM=FindMinimum[Vf[r]/cmtoEh,{r,2,18}][[2]][[1]][[2]];

Print[Style["Comparison with analytic expansion", Bold, 16]];
Print[Show[Plot[{Vf[r]/cmtoEh,analyticLongRange[molecule][r]},{r,FM-1,FM+8}],ListPlot[V]]];
Print[Show[Plot[{Vf[r]/cmtoEh,analyticLongRange[molecule][r]},{r,FM+15,FM+50}],ListPlot[V]]];

(* 
Implement importing of g factors
*)
rotgf[x_] = 0;
vibgf[x_] = 0;
dvibgf[x_] = 0;
(* *)

j0Result = Evj[Vf, 0, 1.0, mRed, rotgf, vibgf, dvibgf];

j=0;
allJResults = Monitor[
   Reap[
     While[True,
       val = KeyDrop[
         Evj[Vf, j, 1.0, mRed, rotgf, vibgf, dvibgf,
             j0Result["vibrationalMatrix"],
             j0Result["centrifugalMatrix"]],
         "kineticMatrix"
       ];
       If[val["energies"] == {}, Break[]];
       Sow[val];
       j++
     ]
   ][[2, 1]],
   j
];
Print["Done"];
Print["Max j = ", j - 1];

ParseAndSave[Lookup[allJResults,"energies"],molecule, workDir];
Return[allJResults];
]


DVRuncertainties[workDir_, curveFile_, m1_, m2_, molecule_, jmax_, maxRange_:50,rotgFile_:"", vibgFile_:""] := Module[{mRed, Vf, rotgf, vibgf}, 
mRed = m1 m2/(m1 + m2) * massunit;
Print[curveFile];
V = Import[curveFile,  {"Table", "Data", All, {1,2}}, FieldSeparators -> ";", HeaderLines->1];
uV = Import[curveFile,  {"Table", "Data", All, {1,3}}, FieldSeparators -> ";", HeaderLines->1];

Vin = Interpolation[V, Method-> "Spline"];
uVin = Interpolation[uV, Method->"Spline"];

Vf[r_] = If[r < maxRange, Vin[r], multipolepotential[molecule][r]] * cmtoEh; 
VfMinus[r_] = If[r < maxRange, Vin[r] - uVin[r], multipolepotential[molecule][r]] * cmtoEh;
VfPlus[r_] = If[r < maxRange, Vin[r] + uVin[r], multipolepotential[molecule][r]] * cmtoEh;

SetAttributes[Vf, Listable];
SetAttributes[VfMinus, Listable];
SetAttributes[VfPlus, Listable];

FM=FindMinimum[Vf[r]/cmtoEh,{r,2,18}][[2]][[1]][[2]];

Print[Style["Comparison with analytic expansion", Bold, 16]];
Print[Show[Plot[{Vf[r]/cmtoEh,analyticLongRange[molecule][r]},{r,FM-1,FM+8}],ListPlot[V]]];
Print[Show[Plot[{Vf[r]/cmtoEh,analyticLongRange[molecule][r]},{r,FM+15,FM+50}],ListPlot[V]]];

(* 
Implement importing of g factors
*)
rotgf[x_] = 0;
vibgf[x_] = 0;
dvibgf[x_] = 0;
(* *)


jMaxResult = Evj[Vf, jmax, 1.0, mRed, rotgf, vibgf, dvibgf];
jMaxResultPlus = Evj[VfPlus, jmax, 1.0, mRed, rotgf, vibgf, dvibgf];
jMaxResultMinus = Evj[VfMinus, jmax, 1.0, mRed, rotgf, vibgf, dvibgf];
Print["Eigenenergies for j = ", jmax, " :", jMaxResult["energies"]];

Print["Now calculating for all j"];
allJResults = Monitor[Table[KeyDrop[Evj[Vf, j, 1.0, mRed, rotgf, vibgf, dvibgf, jMaxResult["vibrationalMatrix"], jMaxResult["centrifugalMatrix"]], "kineticMatrix"], {j, 0, jmax}], Column[{ProgressIndicator[j, {0, jmax}],    Dynamic[Row[{"Progress: ", j, "/", jmax}]]}]];
allJResultsPlus = Monitor[Table[KeyDrop[Evj[VfPlus, j, 1.0, mRed, rotgf, vibgf, dvibgf, jMaxResultPlus["vibrationalMatrix"], jMaxResultPlus["centrifugalMatrix"]], "kineticMatrix"], {j, 0, jmax}], Column[{ProgressIndicator[j, {0, jmax}],    Dynamic[Row[{"Progress: ", j, "/", jmax}]]}]];
allJResultsMinus = Monitor[Table[KeyDrop[Evj[VfMinus, j, 1.0, mRed, rotgf, vibgf, dvibgf, jMaxResultMinus["vibrationalMatrix"], jMaxResultMinus["centrifugalMatrix"]], "kineticMatrix"], {j, 0, jmax}], Column[{ProgressIndicator[j, {0, jmax}],    Dynamic[Row[{"Progress: ", j, "/", jmax}]]}]];
Print["Done"];

ParseAndSave[Lookup[allJResults,"energies"],molecule, workDir];
ParseAndSaveUncertainties[Lookup[allJResults,"energies"],Lookup[allJResultsPlus,"energies"],Lookup[allJResultsMinus,"energies"],molecule, workDir];

Return[allJResults];

]
End[];
EndPackage[];
