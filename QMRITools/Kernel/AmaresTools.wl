(* ::Package:: *)

(* ::Title:: *)
(*QMRITools AmaresTools*)


(* ::Subtitle:: *)
(*Written by: Martijn Froeling, PhD*)
(*m.froeling@gmail.com*)


(* ::Section:: *)
(*Begin Package*)


BeginPackage["QMRITools`AmaresTools`", Join[{"Developer`"}, Complement[QMRITools`$Contexts, {"QMRITools`AmaresTools`"}]]];


(* ::Section:: *)
(*Usage Notes*)


(* ::Subsection:: *)
(*Functions*)


EditAmaresMatrix::usage = 
"EditAmaresMatrix[matrix] is used to edit the Amares fitting matrix which can be compressed or extended using
ToFullAmaresMatrix or FromFullAmaresMatrix. 
The default properties are \"amp\": -1, \"sigma\": 0, \"gamma\": -1, \"shift\": -1, \"phase\": 0, \"B1\": False, \"init\": False.

The matrix has one row per metabolite and one column per fit property. For \"amp\", \"sigma\", \"gamma\", \"shift\" and \"phase\" the value sets how the parameter is shared between metabolites:
-1 (unique): the metabolite has its own free parameter.
0 (same): all metabolites with 0 share one common parameter.
1, 2, ... (group-01, group-02, ...): all metabolites with the same number share one parameter, different numbers are different parameters.
\"B1\" is True or False and switches the B1 (Ernst-angle) amplitude correction on or off for that metabolite.
\"init\" is True or False and selects the metabolites that are summed to the base spectrum used by AmaresInitialValues for the initial shift and linewidth calibration. If none are selected all metabolites are used.

EditAmaresMatrix[matrix, names] will do the same but will only do it for the values in the list names. If values are not in matrix
they will be added, if values are names but not in matrix they will be removed from matrix."

ToFullAmaresMatrix::usage = 
"ToFullAmaresMatrix[names_List] completes the Amares fitting matrix to its full form by using defaults for the values not defined.
To edit the matrix the function EditAmaresMatrix can be used and to compress it FromFullAmaresMatrix can be used."

FromFullAmaresMatrix::usage = 
"FromFullAmaresMatrix[matrix] compresses the Amares fitting matrix from its full form by removing all defaults from the defined.
To edit the matrix the function EditAmaresMatrix can be used and to extend it ToFullAmaresMatrix can be used."

AmaresBasis::usage = 
"AmaresBasis[settings, {metabolites, split}] generates basis function needed for Amares fitting.
The settings are defined as {nSamp, bw, field, nuc, te, f0} and the metabolites are a member of
\"PE\", \"PC\", \"Piin\", \"Piex\", \"GPE\", \"GPC\", \"PTDC\", \"PCr\", \"ATP\", \"NAD\" and \"UDPG\".
When \"ATP\" is defined in split the 3 ATP peaks will be separate spectra to fit. 
When using B1 correction \"ATP\" should be split, else the 3 peaks get one average correction and B1 can not be estimated from their ratio.
The output is {basisFunc, {time, ppm, gyro}} where basisFunc is an Association."

AmaresInitialValues::usage = 
"AmaresInitialValues[fid, time, {gyro, dw}, basis, matrix] makes a guess for the initial fit values to initialize AmaresFitFidI.
The time, basis and gyro can be obtained from AmaresBasis and the matrix can be obtained from EditAmaresMatrix.
AmaresInitialValues[fid, time, {gyro, dw}, basis, matrix, plot] also exports the calibration plots if plot is set to True."

AmaresFitFidI::usage = 
"AmaresFitFidI[fid, time, gyro, basis, matrix, cons] fits the fid with using the basis spectra. The initial values are calculated with AmaresInitialValues.
AmaresFitFidI[fid, time, gyro, basis, matrix, {cons, init}] fits the fid using initial values init which can be obtained from a 
previous fit or from AmaresInitialValues.
AmaresFitFidI[fid, time, gyro, basis, matrix, b1pars, cons] the b1pars are needed if in the matrix B1 correction is set True.
The b1pars are defined as {tau, fa, TR} or {tau, fa, TR, f0} with tau and TR in ms, fa in degrees and f0 the transmitter position in ppm as used in AmaresBasis (default 0).
AmaresFitFidI[fid, time, gyro, basis, matrix, b1pars, {cons, init}] fits using initial values using b1pars for B1 correction.

The time, basis and gyro can be obtained from AmaresBasis and the matrix can be obtained from EditAmaresMatrix.
The cons have to be defined for {\"amp\", \"sigma\", \"gamma\", \"shift\", \"phase\", \"B1\"} as {min, max} for each.
The \"amp\" limits apply to the data scaled to a maximum of 1, so {0, 2} allows amplitudes up to 2 times the maximum of the fid.
Output is the {fitted parameters, the SE, the SE in %, the standard deviation of the residuals.}."

ShowParameterMatrix::usage = 
"ShowParameterMatrix[fit, metabolites] shows the fitted or initial fit parameter matrix from AmaresFitFidI and AmaresInitialValues using met as labels.
ShowParameterMatrix[fit, true, metabolites] shows the relative difference between the true and fitted parameters.
The amplitudes are shown as percentage of \"ATP-\[Gamma]\", or of the largest amplitude if \"ATP-\[Gamma]\" is not in metabolites."

AmaresSignalCalc::usage = 
"AmaresSignalCalc[basis, matrix, time, pars, gyro] generates a fid from the basis functions according to matrix and pars.
AmaresSignalCalc[basis, matrix, time, pars, b1Pars, gyro] also generates a fid but also using the B1 effect if set True in matrix.
The values of b1Pars are {tau, fa, TR} or {tau, fa, TR, f0} with tau and TR in ms, fa in degrees and f0 the transmitter position in ppm as used in AmaresBasis (default 0)."

AmaresSignalJacobianCalc::usage = 
"AmaresSignalJacobianCalc[basis, matrix, time, pars, gyro] generates a fid and the Jacobian from the basis functions according to matrix and pars.
AmaresSignalJacobianCalc[basis, matrix, time, pars, b1Pars, gyro] also generates a fid but also using the B1 effect if set True in matrix.
The values of b1Pars are {tau, fa, TR} or {tau, fa, TR, f0} with tau and TR in ms, fa in degrees and f0 the transmitter position in ppm as used in AmaresBasis (default 0)."


$AmaresB1Regularization::usage = 
"$AmaresB1Regularization is the regularization of B1 towards 1 during Amares fitting. It is 1 / sd^2 with sd the expected spread of B1 around 1, e.g. 4 for sd = 0.5, and is scaled with the noise variance of the data.
Use 0 for no regularization."

$AmaresT1Values::usage = 
"$AmaresT1Values is an association that holds the T1 values of the metabolites used in Amares fitting."

$AmaresMatrixDefaults::usage = 
"$AmaresMatrixDefaults is an association that holds the default values for the Amares fit matrix."

(* ::Subsection:: *)
(*Options*)


AmaresUseB1::usage =
"AmaresUseB1 is an option for AmaresFitFidI. When True, the B1 value supplied through init is used to apply 
the Ernst-angle amplitude correction even if the fitting matrix has \"B1\"->False for all metabolites 
(i.e. B1 is applied but not fitted). Default is False."


(* ::Subsection:: *)
(*Error Messages*)


AmaresFitFidI::atp = "B1 correction is used but \"ATP\" is not split, the B1 correction of ATP is an average over the 3 peaks and B1 is not reliable. Split \"ATP\" in AmaresBasis."


(* ::Section:: *)
(*Functions*)


Begin["`Private`"]


$AmaresT1Values = <|
	"PE" -> 3900, "PC" -> 2300, "Piin" -> 4300, "Piex" -> 2300, "GPE" -> 4400, "GPC" -> 3900, "PTDC" -> 1000, 
	"PCr" -> 3800, "ATP" -> 560, "ATP-\[Gamma]" -> 560, "ATP-\[Alpha]" -> 570, "ATP-\[Beta]" -> 560, "NAD" -> 2000, "UDPG" -> 3300
|>;


$AmaresB1Regularization = 1;


$AmaresMatrixDefaults = <|"amp" -> -1, "sigma" -> 0, "gamma" -> -1, "shift" -> -1, "phase" -> 0, "B1" -> False, "init" -> False|>;


ComplexToVector = Join @@ Through[{Re, Im}[#]] &;


VectorToComplex = {1, I} . Partition[#, Length[#]/2] &;


(* ::Subsection::Closed:: *)
(*ShowParameterMatrix*)


SyntaxInformation[ShowParameterMatrix] = {"ArgumentsPattern" -> {_, _, _.}};

ShowParameterMatrix[fit_, mets_] := Block[{fitI = fit, met},
	met = GetReferenceMet[fit, mets];
	fitI[[1]] = Round[100 fit[[1]] / fit[[1, met]], .1];
	ShowMat[fitI, mets]
]


ShowParameterMatrix[fit_, ref_, mets_] := Block[{fitI = fit, refI = ref, met},
	met = GetReferenceMet[ref, mets];
	fitI[[1]] = Round[100 fit[[1]] / fit[[1, met]], .1];
	refI[[1]] = Round[100 ref[[1]] / ref[[1, met]], .1];
	fitI = fitI - refI;
	ShowMat[fitI, mets]
]


(*gamma ATP is the reference, if not present use the largest amplitude*)
GetReferenceMet[fit_, mets_] := First@FirstPosition[mets, "ATP-\[Gamma]", Ordering[fit[[1]], -1]]


ShowMat[fitI_, mets_]:=MatrixForm[
	Transpose@Prepend[Transpose[Prepend[Round[fitI, .01], mets]], 
	{"met", "amp", "sigma", "gamma", "shift", "phase", "B1"}[[;; Length[fitI] + 1]]]
]


(* ::Subsection::Closed:: *)
(*AmaresBasis*)


SyntaxInformation[AmaresBasis] = {"ArgumentsPattern" -> {_, _}};

AmaresBasis[settings_, metabolites_?VectorQ] := AmaresBasis[settings, {metabolites, {}}]

AmaresBasis[settings_, {metabolites_?ListQ, split_?ListQ}] := Block[{
		nSamp, bw, field, nuc, te, f0, dw, gyro, time, ppm, names, fids, basisFunc, sp, spin
	},

	{nSamp, bw, field, nuc, te, f0} = settings;
	dw = 1./bw;
	gyro = GetGyro[field, nuc];

	{time, ppm} = GetTimePpmRange[nSamp, dw, gyro] + {te, 0};
	{names, fids, sp, spin} = GetSpectraBasisFunctions[metabolites, split,
		BasisSequence -> {"PulseAcquire", te},
		SpectraSamples -> nSamp, SpectraBandwidth -> bw,
		SpectraPpmShift -> f0, SpectraFieldStrength -> field,
		SpectraNucleus -> nuc];
	basisFunc = Association[Thread[names -> fids]];

	{basisFunc, {time, ppm, gyro}}
]


(* ::Subsection::Closed:: *)
(*AmaresFitMatrix*)


(* ::Subsubsection::Closed:: *)
(*ToFullAmaresMatrix*)


SyntaxInformation[ToFullAmaresMatrix] = {"ArgumentsPattern" -> {_, _.}};

ToFullAmaresMatrix[names_List] := Association[# -> $AmaresMatrixDefaults & /@ names];

ToFullAmaresMatrix[matrix_Association] := Association[# -> Join[$AmaresMatrixDefaults, matrix[#]] & /@ Keys[matrix]];

ToFullAmaresMatrix[matrix_Association, names_List] := Association[# -> Join[$AmaresMatrixDefaults, Lookup[matrix, #, <||>]] & /@ names];


(* ::Subsubsection::Closed:: *)
(*FromFullAmaresMatrix*)


SyntaxInformation[FromFullAmaresMatrix] = {"ArgumentsPattern" -> {_}};

FromFullAmaresMatrix[matrix_Association] := Select[
	Association[# -> Association[
		KeyValueMap[Function[{k, v}, If[v === $AmaresMatrixDefaults[k], Nothing, k -> v]], matrix[#]]
		] & /@ Keys[matrix]],
	# =!= <||> &]


(* ::Subsubsection::Closed:: *)
(*EditAmaresMatrix*)


SyntaxInformation[EditAmaresMatrix] = {"ArgumentsPattern" -> {_, _.}};

EditAmaresMatrix[names_List] := EditAmaresMatrix[<||>, names];

EditAmaresMatrix[matrix_Association] := EditAmaresMatrix[matrix, Keys[matrix]];

EditAmaresMatrix[matrix_Association, names_List] := Block[{start, return, list, nn, np, cellStart, fitPar},
	fitPar = Keys[$AmaresMatrixDefaults];
	list = Join[{-1 -> "unique", 0 -> "same"}, # -> "group-" <> IntegerString[#, 10, 2] & /@ Range[1, Length[names]]];
	start = ToFullAmaresMatrix[matrix, names];
	{nn, np} = {Length[names], Length[fitPar]};
	cellStart = Table[start[names[[i]], fitPar[[j]]], {i, nn}, {j, np}];

	return = DialogInput[DynamicModule[{data = cellStart, dataI = cellStart},
		Column[{
			Grid[Prepend[Table[Prepend[Table[
				With[{i = i, j = j, param = fitPar[[j]]},
					If[param === "init" || param === "B1",
						Checkbox[Dynamic[data[[i, j]]]],
						PopupMenu[Dynamic[data[[i, j]]], list]
					]
				]
				, {j, np}], names[[i]]], {i, nn}], Prepend[fitPar, "Metabolite"]]
			, Frame -> All, Alignment -> Center, Spacings -> {1, 1}]
			,
			Row[{
				Button["Save", DialogReturn[data], ImageSize -> 80],
				Spacer[10],
				Button["Cancel", DialogReturn[dataI], ImageSize -> 80]
			}]
		}]
	]];
	(*closing the window is the same as cancel*)
	If[return === $Canceled, return = cellStart];

	Association[Thread[names -> (Association[Thread[fitPar -> #]] & /@ return)]]
]


(* ::Subsection:: *)
(*Amares fit groups*)


(* ::Subsubsection::Closed:: *)
(*GetGroupIds*)


GetGroupIds[matrix_] := GetGroupIds[matrix] = GetGroupIds[matrix, Keys[matrix]]

GetGroupIds[matrix_, names_] := Table[
	(*only make B1 group IDs if any B1 fitting is true*)
	If[lab === "B1",
		If[AnyTrue[Values[matrix[[All, lab]]], # === True &], 
			ConstantArray[1, Length@names], 
			Nothing
		],
		ResolveGroupIds[matrix[#, lab] & /@ names]
	]
, {lab, Most[Keys[$AmaresMatrixDefaults]]}]


ResolveGroupIds[codes_List] := Module[{result, nextId, pos},
	(*step 0: initialize group matrix and id*)
	result = ConstantArray[0, Length[codes]];
	nextId = 1;
	
	(*step 1: all default-group (code 0) entries share one id*)
	pos = Flatten[Position[codes, 0]];
	If[Length[pos] > 0, result[[pos]] = nextId; nextId += 1];
	
	(*step 2: each distinct explicit positive code becomes its own group, in order of first appearance*)
	Do[
		pos = Flatten[Position[codes, g]];
		result[[pos]] = nextId; nextId += 1;
	, {g, DeleteDuplicates[Select[codes, # > 0 &]]}];
	
	(*step 3: each unique (-1) entry gets its own group*)
	pos = Flatten[Position[codes, -1]];
	Do[result[[p]] = nextId; nextId += 1, {p, pos}];

	(*give the resolved group id*)
	result
];


(* ::Subsubsection::Closed:: *)
(*MakeParVec*)


MakeParVec[groupsId_] := Flatten[Table[Unique[#[[1]], Temporary], {#[[2]]}] & /@ Thread[
	{Most[Keys[$AmaresMatrixDefaults]][[;; Length@groupsId]], Max /@ groupsId}]]


(* ::Subsubsection::Closed:: *)
(*ParVecToMat*)


ParVecToMat[pVec_, groupsId_] := #[[1]][[#[[2]]]] & /@ Thread[{TakeList[pVec, Max /@ groupsId], groupsId}]


ParVecToMat[pVec_, groupsId_, fixedB1_] := Block[{expanded, nRows},
	expanded = ParVecToMat[pVec, groupsId];(*however many rows groupsId actually has*)
	nRows = Length[groupsId];
	(*full matrix always contains 6*)
	If[nRows < 6, Append[expanded, ConstantArray[fixedB1, Length[First[expanded]]]], expanded]
];


(* ::Subsubsection::Closed:: *)
(*ParMatToVec*)


ParMatToVec[mat_, groupsId_] := Block[{np, pp},
	{np, pp} = Dimensions[groupsId];
	Flatten[Table[(
		Mean[mat[[i, Flatten[Position[groupsId[[i]], #]]]]]) & /@ Range[Max[groupsId[[i]]]]
	, {i, 1, np}], 1]
]


(* ::Subsection::Closed:: *)
(*MakeT1Model*)


(* ::Subsubsection::Closed:: *)
(*MakeT1Model*)


MakeT1Model[matrix_Association]:=MakeT1Model[Keys[matrix], matrix]

MakeT1Model[basis_Association, matrix_, f0_:0]:= MakeT1Model[Keys[basis], matrix, f0]

MakeT1Model[names_List, matrix_, f0_:0]:={
	(*resonance relative to the transmitter*)
	(GetSpinResonance /@ names) - f0,
	$AmaresT1Values /@ names,
	Boole[matrix[#, "B1"] & /@ names]
};


(* ::Subsubsection::Closed:: *)
(*SplitB1Par*)


SplitB1Par[{tau_, fa_, tr_, f0_:0}] := {{tau, fa, tr}, f0}


(* ::Subsubsection::Closed:: *)
(*GetSpinResonance*)


GetSpinResonance[nn_?ListQ] := Association[# -> GetSpinResonance[#] & /@ nn]
GetSpinResonance[nn_?StringQ] := Block[{res, tags},
	{res, tags} = GetSpinSystem[nn /. Thread[{"ATP-\[Gamma]", "ATP-\[Alpha]", "ATP-\[Beta]"} -> "ATP"]][[{-4, -3}]];
	If[StringContainsQ[nn, "ATP-"],
		Mean[res[[First@Position[tags, Last[StringSplit[nn, "-"]]]]]],
		Mean[res]
	]
]


(* ::Subsection::Closed:: *)
(*AmaresInitialValues*)


SyntaxInformation[AmaresInitialValues] = {"ArgumentsPattern" -> {_, _, {_, _}, _, _, _.}};

AmaresInitialValues[dat_, time_, {gyro_, dw_}, basis_, matrix_] := AmaresInitialValues[dat, time, {gyro, dw}, basis, matrix, False]

AmaresInitialValues[dat_, time_, {gyro_, dw_}, basis_, matrix_, pl_] := Block[{
		sc, datf, model, rf, a, p, e, g, am, gm, sm, eps, ph, epi, ami, gmi,
		fids, sel, base, sig, corr, ppm, wght, fit, obj,
		decay, amp, opts, pEps, pGam, pPh, pAmp, init
	},
	
	(*Normalize the signal*)
	sc = 1. / Max[Abs@dat];
	datf = sc dat;
	
	(*the signal model for linewidth*)
	model[a_?NumberQ, g_] := a Exp[-Pi (g time + 2 Pi g^2 time^2)];
	model[a_?NumberQ, p_, e_, g_, s_] := a Exp[-Pi (g time + 2 Pi s^2 time^2) + (-p + 2 Pi e gyro time) I];
	model[a_?VectorQ, p_, e_, g_, s_] := model[#, p, e, g, s] & /@ a;
	rf = Rescale[Abs[ShiftedFourier[#]]]&;

	(*get basis functions and base for calibration*)
	fids = Values[basis];
	(*use all metabolites if none are selected for init*)
	sel = Table[matrix[name, "init"], {name, Keys[basis]}];
	base = Total[If[Or @@ sel, Pick[fids, sel], fids]];

	(*Step 1. find initial shift using autocorrelation*)
	corr = ListCorrelate[rf[base], rf[datf], Round[Length[base]/2], 0];
	(*find max peak closest to 0 after smoothing auto correlation*)
	ppm = GetPpmRange[datf, dw, gyro];
	sig = 5 (*ppm*);
	wght = 1 / (Exp[(ppm^2 / (2 sig^2))] (Sqrt[2 Pi] sig));
	epi = ppm[[Position[wght corr, Max[wght corr]][[1, 1]]]];
	
	(*Step 2. find initial linewidth using the absolute signal*)
	obj[a_?NumberQ, g_?NumericQ] := Total[(Abs[datf] - model[a, g])^2];
	fit = Last[Quiet@FindMinimum[{obj[a, g], g > 1}, 
		{{a, 1}, {g, 10}}, MaxIterations -> 50]];
	{ami, gmi} = {a, g} /. fit;

	(*Step 3. guess the amplitudes*)
	am = Abs[LeastSquares[Transpose[fids] model[1, 0, epi, gmi, gmi], datf]];

	(*Step 4. find the phase and fine-tune the shift, lw*)
	obj[a_?VectorQ, p_?NumericQ, e_?NumericQ, g_?NumericQ, s_?NumericQ] := Total[Abs[datf - Total[fids model[a, p, e, g, s]]]^2];
	fit = Last[Quiet@FindMinimum[{obj[am, p, e, g, g], 
			-2 Pi < p < 2 Pi, Max[{1, gmi - 5}] <= g <= gmi + 5, epi - 0.2 < e < epi + 0.2}, 
		{{p, 0}, {e, epi}, {g, gmi}}, MaxIterations -> 50]];
	{ph, eps, gm, sm} = {p, e, g, g} /. fit;

	(*Step 5. fine-tune the amplitudes*)
	decay = model[1, ph, eps, gm, sm];
	amp = Abs[LeastSquares[Transpose[fids] decay, datf]];

	(*Finalize by generating parameter matrix*)
	init = Join[{amp / sc}, ConstantArray[#, Length@amp] & /@ {sm, gm, eps, ph, 1}];

	(*Make the plots if needed*)
	If[pl,
		opts = Sequence[ImageSize -> 200, Frame -> True, Axes -> True, PlotHighlighting -> None,
			FrameTicks -> {{False, False}, {True, False}}];
		(*Step 1. make autocorrelation test plot*)
		pEps = ListLinePlot[
			Transpose[{ppm, #}] & /@ {rf[datf], rf[base model[1, 0, epi, 0, 0]], Rescale[wght corr]}, 
			ScalingFunctions -> {"Reverse", None}, PlotRange -> {Full, {0, 1.2}}, PlotLabel -> "1. Estimation of shift", opts];
		(*Step 2. make the Linewidth test plot*)
		pGam = ListLinePlot[
			Transpose[{1000 time, Abs[#]}] & /@ {datf, model[ami, gmi]},
			PlotRange -> Full, PlotLabel -> "2. Estimation of linewidth", opts];
		(*Step 3. make the phase test plot*)
		pPh = ListLinePlot[
			Transpose[{1000 time, Re[#]}] & /@ {datf, decay (am . fids)},
			PlotRange -> Full, PlotLabel -> "3. Estimation of phase", opts];
		(*Step 4. make the linear amplitude fit test plot*)
		pAmp = ListLinePlot[
			Transpose[{ppm, rf[#]}] & /@ {datf, decay (amp . fids)}, 
			ScalingFunctions -> {"Reverse", None}, PlotRange -> {Full, {0, 1.2}}, PlotLabel -> "4. Fine-tune estimations", opts];
		
		(*output including plots*)
		{init, Grid[{{pEps, pGam, pPh, pAmp}}, Spacings -> {2, 1}]}
		,
		(*output without plots*)
		init
	]
]


(* ::Subsection:: *)
(*AmaresFitFidI*)


(* ::Subsubsection::Closed:: *)
(*AmaresFitFidI*)

Options[AmaresFitFidI] = {
	AmaresUseB1 -> False
};


SyntaxInformation[AmaresFitFidI] = {"ArgumentsPattern" -> {_, _, _, _, _, _, _., OptionsPattern[]}};

AmaresFitFidI[dat_, time_, gyro_, basis_, matrix_?AssociationQ, cons_?MatrixQ, opts:OptionsPattern[]] := AmaresFitFidI[
		dat, time, gyro, basis, matrix, {1, 1, 1}, cons, opts]

AmaresFitFidI[dat_, time_, gyro_, basis_, matrix_?AssociationQ, {cons_?MatrixQ, init_}, opts:OptionsPattern[]] := AmaresFitFidI[
		dat, time, gyro, basis, matrix, {1, 1, 1}, {cons, init}, opts]

AmaresFitFidI[dat_, time_, gyro_, basis_, matrix_?AssociationQ, b1Par_, cons_?MatrixQ, opts:OptionsPattern[]] := AmaresFitFidI[
		dat, time, gyro, basis, matrix, b1Par,
		{cons, AmaresInitialValues[dat, time, {gyro, time[[2]] - time[[1]]}, basis, matrix]}, opts]

AmaresFitFidI[dat_, time_, gyro_, basis_, matrix_?AssociationQ, b1Par_, {cons_?MatrixQ, init_}, opts:OptionsPattern[]] := Block[{
		fids, names, nb, sc, datF, groups, parsV, parsM, con, int, parsFit,
		jacobian, hessian, residual, sigma, cov, se, t1Model, b1Val, b1, f0, reg
	},

	(*define fit parameters and constrains*)
	fids = Values[basis];
	names = Keys[basis];
	nb = Length@fids;

	(*make the t1model for b1 correction, if B1 is False wil be 1,0,.. and then tau tr and fa does not matter*)
	{b1, f0} = SplitB1Par[b1Par];
	t1Model = MakeT1Model[names, matrix, f0];
	(*Use given b1 and excitation profile even if b1 fitting is off by matrix*)
	b1Val = N[If[Length[init]==6, init[[6, 1]], 1.]];
	If[OptionValue[AmaresUseB1], t1Model[[3]] = 0.t1Model[[3]] + 1];
	(*the b1 correction needs the separate ATP peaks*)
	If[MemberQ[names, "ATP"] && Max[t1Model[[3]]] > 0, Message[AmaresFitFidI::atp]];

	(*determine data scaling for normalized data range*)
	sc = 1. / Max[Abs@dat]; (*force all amplitudes between 0 and 1*)
	datF = ComplexToVector[sc dat];

	(*see how the parameters are grouped and make cons and inits accordingly*)
	groups = GetGroupIds[matrix, names];
	parsV = MakeParVec[groups];
	parsM = ParVecToMat[parsV, groups, b1Val];(*always 6 inc B1*)

	(*scale the amplitudes of the initial values*)
	int = init;
	int[[1]] = sc int[[1]];

	(*noise variance of the initial values, with or without b1*)
	residual = Min[ResidualFunc[datF, fids, time, gyro, int, b1, #] & /@ {t1Model, {1, 1, 0} t1Model}];
	sigma = residual / (Length[datF] - Length@parsV);
	(*scale the b1 regularization with the noise*)
	reg = $AmaresB1Regularization sigma;

	(*create the initial fit values vector*)
	int = Thread[{parsV, ParMatToVec[int, groups]}];

	(*create the fit constraints*)
	con = ParMatToVec[Transpose@ConstantArray[cons, nb], groups];
	con = Thread[con[[All, 1]] <= parsV <= con[[All, 2]]];

	(*perform the minimization*)
	parsFit = parsV /. Last[Quiet@FindMinimum[
		{ObjectiveFunc[datF, fids, time, gyro, parsM, b1, t1Model, reg], con}, int,
		Gradient -> GradientFunc[datF, fids, time, gyro, parsM, b1, t1Model, groups, reg],
		MaxIterations -> 100]];
	parsFit = ParVecToMat[parsFit, groups, b1Val];(*always 6 inc B1*)
	parsFit[[-2]] = Wrap[parsFit[[-2]]]; (*wrap the phase to [-Pi, PI]*)

	(*calculate the SE and noise sigma (CRLB), including the b1 regularization*)
	residual = ResidualFunc[datF, fids, time, gyro, parsFit, b1, t1Model];
	sigma = residual / (Length[datF] - Length@parsV);
	jacobian = JacobianFunc[datF, fids, time, gyro, parsFit, b1, t1Model, groups];
	hessian = jacobian . Transpose[jacobian];
	If[Length[groups] == 6, hessian[[-1, -1]] += reg];
	cov = sigma PseudoInverse[hessian];
	se = ParVecToMat[Sqrt[Diagonal[cov]], groups, 0.];

	(*give the fit output with correct scaling*)
	parsFit[[1]] = parsFit[[1]] / sc;
	se[[1]] = se[[1]] / sc;
	{
		parsFit, 
		se, 
		Round[100 se / ReplacePart[Abs[parsFit], -2 -> 2 Pi], .1], 
		Sqrt[sigma] / sc
	}
]


(* ::Subsubsection::Closed:: *)
(*AmaresSignalCalc*)


SyntaxInformation[AmaresSignalCalc] = {"ArgumentsPattern" -> {_, _, _, _, _, _.}};

AmaresSignalCalc[basis_, matrix_, time_, pars_, gyro_?NumberQ]:=VectorToComplex[
	SignalCalcC[Values[basis], time, gyro, pars, {1., 1. ,1.}, MakeT1Model[basis, matrix]]
]

AmaresSignalCalc[basis_, matrix_, time_, pars_, b1Par_?VectorQ, gyro_?NumberQ]:=Block[{b1, f0},
	{b1, f0} = SplitB1Par[b1Par];
	VectorToComplex[SignalCalcC[Values[basis], time, gyro, pars, b1, MakeT1Model[basis, matrix, f0]]]
]


SignalCalcC = Compile[{{bs, _Complex, 2}, {t, _Real, 1}, {gyro, _Real}, 
	{pars, _Real, 2}, {b1Par, _Real, 1}, {t1b1, _Real, 2}}, Block[{
		bRe, bIm, bt, as, sm, gm ,ep, ph, b1, epR, t1, b1Mask, fab1, fSyncE,
		fa, tr, tau, trt1, decay, theta, cosT, sinT, epTau, b1Amp, s0, s0Loc,
		abRe, abIm, mAmp
	},

	(*split the complex signal of the basis vectors*)
	bRe = Re[bs];
	bIm = Im[bs];

	(*make time vector to matrix*)
	bt = Table[t, {Length@bs}];

	(*Split parameter vector and b1 model parameters*)
	{as, sm, gm, ep, ph, b1} = pars;
	{tau, fa, tr} = b1Par;
	{epR, t1, b1Mask} = t1b1; (*reference ppm, t1 and b1 correction mask*)
	fa = fa Degree;
	tau = tau / 1000;

	(*generate the parts of the signal equation.*)
	
	(*the line widths or the decay function*)
	decay = Exp[-Pi (gm bt + 2 Pi sm^2 bt^2)];
	(*the phase rotation is complex rotation can be written as Sin[] Cos[]*)
	theta = -ph + 2 Pi gyro ep bt;
	cosT = decay Cos[theta];
	sinT = decay Sin[theta];

	(*The ernst angle b1 model*)
	epTau = (epR + ep) gyro Pi tau;
	trt1 = Exp[-tr / t1];
	fab1 = fa b1;
	fSyncE = fab1 Sinc[epTau];
	s0 = (1 - trt1) Sin[fa] / (1 - trt1 Cos[fa]);(*amp normalization*)
	s0Loc = (1 - trt1) Sin[fSyncE] / (1 - trt1 Cos[fSyncE]); (*t1 b1 correction at each location*)
	
	(*the amplitudes with or without b1 correction*)
	mAmp = (1 - b1Mask) + b1Mask (s0Loc / s0);
	b1Amp = as mAmp;

	(*complex split basis signals with decay and phase*)
	abRe = b1Amp . (bRe cosT - bIm sinT);
	abIm = b1Amp . (bIm cosT + bRe sinT);

	(*The final signal*)
	Join[abRe, abIm]

], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*AmaresSignalJacobianCalc*)


SyntaxInformation[AmaresSignalJacobianCalc] = {"ArgumentsPattern" -> {_, _, _, _, _, _.}};

AmaresSignalJacobianCalc[basis_, matrix_, time_, pars_, gyro_?NumberQ]:= SignalJacCalcC[
	Values[basis], time, gyro, pars, {1., 1. ,1.}, MakeT1Model[basis, matrix]]

AmaresSignalJacobianCalc[basis_, matrix_, time_, pars_, b1Par_?VectorQ, gyro_?NumberQ]:= Block[{b1, f0},
	{b1, f0} = SplitB1Par[b1Par];
	SignalJacCalcC[Values[basis], time, gyro, pars, b1, MakeT1Model[basis, matrix, f0]]
]


SignalJacCalcC = Compile[{{bs, _Complex, 2}, {t, _Real, 1}, {gyro, _Real, 0}, 
	{pars, _Real, 2}, {b1Par, _Real, 1}, {t1b1, _Real, 2}}, Block[{
		bRe, bIm, bt, as, sm, gm ,ep, ph, b1, epR, ep2, t1, b1Mask, fa, tr, tau, trt1, decay, theta, s0, s0Loc,
		cosT, sinT, epTau, b1Amp, mAmp, sigRe, sigIm, abRe, abIm, b1Dep, b1Db1, daRe, daIm, fab1,
		dsmRe, dsmIm, dgmRe, dgmIm, depRe, depIm, dphRe, dphIm, db1Re, db1Im, dRe, dIm, fSyncE,
		sig, jac, dsLocDep, dsLocDb1
	},

	(*split the complex signal of the basis vectors*)
	bRe = Re[bs];
	bIm = Im[bs];

	(*make time vector to matrix*)
	bt = Table[t, {Length@bs}];

	(*Split parameter vector and b1 model parameters*)
	{as, sm, gm, ep, ph, b1} = pars;
	{epR, t1, b1Mask} = t1b1; (*reference ppm, t1 and b1 correction mask*)
	{tau, fa, tr} = b1Par;
	fa = fa Degree;
	tau = tau / 1000;

	(*generate the parts of the signal equation.*)
	
	(*the line widths or the decay function*)
	decay = Exp[-Pi (gm bt + 2 Pi sm^2 bt^2)];
	(*the phase rotation is complex rotation can be written as Sin Cos*)
	theta = -ph + 2 Pi gyro ep bt;
	cosT = decay Cos[theta];
	sinT = decay Sin[theta];
	
	(*The ernst angle b1 model*)
	epTau = (epR + ep) gyro Pi tau;
	trt1 = Exp[-tr / t1];
	fab1 = fa b1;
	fSyncE = fab1 Sinc[epTau];
	s0 = (1 - trt1) Sin[fa] / (1 - trt1 Cos[fa]);(*amp normalization*)
	s0Loc = (1 - trt1) Sin[fSyncE] / (1 - trt1 Cos[fSyncE]); (*t1 b1 correction at each location*)

	(*the amplitudes with or without b1 correction*)
	mAmp = (1 - b1Mask) + b1Mask (s0Loc / s0);
	b1Amp = as mAmp;

	(*complex split basis signals with decay and phase*)
	sigRe = bRe cosT - bIm sinT;
	sigIm = bIm cosT + bRe sinT;
	(*split signal modulated with amplitudes and b1*)
	abRe = b1Amp sigRe;
	abIm = b1Amp sigIm;

	(*start derivatives for jacobian*)
	(*derivatives of the b1 dependency to ep and b1*)
	ep2 = (epR + ep)^2 + 10^-50;
	dsLocDep = (fab1 (-1 + trt1) (trt1 - Cos[fSyncE]) (
			(epR + ep) gyro Pi tau Cos[epTau] - Sin[epTau])
				) / (ep2 gyro Pi tau (-1 + trt1 Cos[fSyncE])^2);
	b1Dep = as b1Mask (dsLocDep / s0);
	dsLocDb1 = (fa (-1 + trt1) (trt1 - Cos[fSyncE]) Sinc[epTau]
			) / (-1 + trt1 Cos[fSyncE])^2;
	b1Db1 = as b1Mask (dsLocDb1 / s0);

	(* derivatives to amplitudes*)
	daRe = mAmp sigRe;
	daIm = mAmp sigIm;
	(*derivatives Gaussian decay*)
	dsmRe = -4 Pi^2 sm bt^2 abRe;
	dsmIm = -4 Pi^2 sm bt^2 abIm;
	(*derivatives Lorentzian decay*)
	dgmRe = -Pi bt abRe;
	dgmIm = -Pi bt abIm;
	(*complex derivatives for the shift including b1 part*)
	depRe = -2 Pi gyro bt abIm + b1Dep sigRe;
	depIm = 2 Pi gyro bt abRe + b1Dep sigIm;
	(*complex derivatives for the phase*)
	dphRe = abIm;
	dphIm = -abRe;
	(*derivative to b1*)
	db1Re = b1Db1 sigRe;
	db1Im = b1Db1 sigIm;

	(*combining all derivatives into the full jacobian*)
	dRe = Join[daRe, dsmRe, dgmRe, depRe, dphRe, db1Re];
	dIm = Join[daIm, dsmIm, dgmIm, depIm, dphIm, db1Im];

	(*output the signal and the jacobian*)
	sig = {Total[Join[abRe, abIm, 2]]};
	jac = Join[dRe, dIm, 2];
	(*First column is signal rest is jacobian*)
	Join[sig, jac]

], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*ObjectiveFunc*)


ObjectiveFunc[data_, fids_, time_, gyro_, pars_?(MatrixQ[#, NumericQ]&), b1par_, b1Model_, reg_] := 
	ResidualFunc[data, fids, time, gyro, pars, b1par, b1Model] + reg (pars[[-1, 1]] - 1.)^2


(* ::Subsubsection::Closed:: *)
(*ResidualFunc*)


ResidualFunc[data_, fids_, time_, gyro_, pars_?(MatrixQ[#, NumericQ] &), b1par_, b1Model_] := 
	Total[(data - SignalCalcC[fids, time, gyro, pars, b1par, b1Model])^2]


(* ::Subsubsection::Closed:: *)
(*JacobianFunc*)


JacobianFunc[data_, fids_, time_, gyro_, pars_?(MatrixQ[#, NumericQ] &), b1par_, b1Model_, grp_] := 
	CollapseJacMat[Rest@SignalJacCalcC[fids, time, gyro, pars, b1par, b1Model], grp]


(* ::Subsubsection::Closed:: *)
(*GradientFunc*)

GradientFunc[data_, fids_, time_, gyro_, pars_?(MatrixQ[#, NumericQ] &), b1par_, b1Model_, grp_, reg_] := Block[{sigJac, gradVec},
	sigJac = SignalJacCalcC[fids, time, gyro, pars, b1par, b1Model];
	gradVec = -2 CollapseJacMat[Rest@sigJac, grp] . (data - First@sigJac);
	If[Length[grp] == 6, gradVec[[-1]] += reg 2 (pars[[-1, 1]] - 1.)];
	gradVec
]


(* ::Subsubsection::Closed:: *)
(*CollapseJacMat*)


CollapseJacMat[jac_, groupsId_] := Block[{np, pp, jacMat},
	{np, pp} = Dimensions[groupsId];
	jacMat = Partition[jac, pp];
	Flatten[Table[
		(Total[jacMat[[i, Flatten[Position[groupsId[[i]], #]]]]]) & /@ Range[Max[groupsId[[i]]]]
	, {i, 1, np}], 1]
]


(* ::Section:: *)
(*End Package*)


End[](* End Private Context *)

EndPackage[]
