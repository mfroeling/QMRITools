(* ::Package:: *)

(* ::Title:: *)
(*QMRITools DixonTools*)


(* ::Subtitle:: *)
(*Written by: Martijn Froeling, PhD*)
(*m.froeling@gmail.com*)


(* ::Section:: *)
(*Begin Package*)


BeginPackage["QMRITools`DixonTools`", Join[{"Developer`"}, Complement[QMRITools`$Contexts, {"QMRITools`DixonTools`"}]]];


(* ::Section:: *)
(*Usage Notes*)


(* ::Subsection::Closed:: *)
(*Functions*)


DixonPhase::usage = 
"DixonPhase[{real, imag}, echos] calculates the initial field maps for DixonReconstruct. Echo times echos are in s.

Output is {{b0, t2star, phi0, phib}, {e1, e2, n}}, with b0 in Hz, t2star in s, the initial phase phi0 and bipolar 
phase phib in cycles, e1 and e2 the echos used for b0 and n the first echo used for t2star.

DixonPhase[] is based on DOI: 10.1016/j.mri.2010.08.011, 10.1002/mrm.24657, 10.1002/mrm.21747, 10.1002/jmri.22111,
10.1002/mrm.20654, 10.1002/mrm.21522, 10.1002/mrm.22177 and 10.1002/mrm.26479."

DixonReconstruct::usage = 
"DixonReconstruct[{real, imag}, echo] reconstructs Dixon data with initial guess b0 = 0 and T2star = 0.
DixonReconstruct[{real, imag}, echo, {b0}] reconstructs Dixon data with initial guess T2star = 0.
DixonReconstruct[{real, imag}, echo, {b0, t2}] reconstructs Dixon data with t2star and B0.
DixonReconstruct[{real, imag}, echo, {b0, t2, ph0}] reconstructs Dixon data with initial phase.
DixonReconstruct[{real, imag}, echo, {b0, t2, ph0, phb}] reconstructs Dixon data with bipolar phase.

Echo times echo are in s, the initial b0 in Hz, t2 in s and the phases ph0 and phb in cycles.

Output is {{watFr, fatFr}, {watSig, fatSig, ...}, {inphase, outphase}, {{b0, phb, ph0, phbt}, {t2, r2}}, iterations, residuals}.
The phase maps are only those selected with DixonPhases, if R2 is fitted the T2 and R2 maps are given separately.
If a fat model is used the signals are followed by the fitted fat model parameters (e.g. double bonds).
With DixonPhaseCorrection, DixonFixBonds or DixonFatShift a seventh element is added, an association with the correction maps
(\"PhaseCorrection\" in rad as {z, echo, y, x}, \"BondFit\" the double bond map with a free double bond, \"FatShift\" in ppm)
and their settings.
\"PhaseCorrectionInfo\" is always given with DixonPhaseCorrection, \"Corrected\" tells if the correction was done.

The fractions are between 0 and 1 (see DixonClipFraction), the B0 field map is in Hz, the T2star 
map in s and R2star in 1/s.

DixonReconstruct[] is based on DOI: 10.1002/mrm.20624 and 10.1002/mrm.21737 (10.1002/nbm.3766).
DixonPhaseCorrection is based on DOI: 10.1002/mrm.23044, 10.1002/mrm.26485, 10.1002/jmri.22111, 10.1002/mrm.24657,
10.3389/fphy.2023.1124980 and 10.1002/mrm.27557.
DixonFixBonds is based on DOI: 10.1016/j.mri.2011.07.004, 10.1002/mrm.24196 and 10.1002/nbm.5217.
DixonFatShift is based on DOI: 10.1002/mrm.70565."

GenerateAmps::usage = 
"GenerateAmps[amp] generates the fat based chemical species amplitudes needed for DixonReconstruct."

DixonToPercent::usage = 
"DixonToPercent[water, fat] converts the dixon water and fat data to fraction maps clipped between 0 and 1.
DixonToPercent[water, fat, clip] does the same, but if clip is False the fractions are clipped between 
-0.1 and 1.1, keeping small negative values caused by noise.

Output is {waterFraction, fatFraction}.
The values of water and fat are arbitrary units and can be complex. The smallest component is derived 
from the dominant one (magnitude discrimination) to avoid a noise bias.

DixonToPercent[] is based on DOI: 10.1002/mrm.21301."


DixonPrecessionCheck::usage =
"DixonPrecessionCheck[{real, imag}, echos, fatFraction, phib] checks if the fitted data matches the 
precession sense of the fat model (DixonPrecessions). 
real and imag are {z, echo, y, x}, echos in s, fatFraction the fitted fat fraction and phib the fitted 
bipolar phase in cycles, or 0.

A fixed random sample of the voxels with the highest fat fraction (above the 0.9 quantile) is fitted 
with a water fat model for both precession senses.
Output is {ratio, result}, where ratio is the residual of the current sense divided by that of the 
opposite sense and result is \"ok\" (ratio < 0.9), \"undecided\" or \"opposite precession fits better\" (ratio > 1.1)."

FixDixonFlips::usage =
"FixDixonFlips[{mag, phase, real, imag}] checks if any echoes are 180 degrees out of phase and corrects them.
The data is {z, echo, y, x} with at least 4 equally spaced echoes. The whole volume is checked first and
then each separate body part, e.g. a leg, of at least 5% of the volume with signal. Echoes are only corrected if the flips are clear.
Output is {{mag, phase, real, imag}, echoes}, with echoes the list of corrected echoes, or one list per body part if they differ."


SimulateDixonSignal::usage = 
"SimulateDixonSignal[echo, fr, B0, T2] simulates an Dixon gradient echo sequence with echotimes.
Echotimes echo in s, water fraction fr between 0 and 1 (fat fraction is 1 - fr), field of resonance 
B0 in Hz and relaxation T2 in s. T2 can be a single value or {T2water, T2fat}.

Output is {real, imag}."

OptimizeDixonEcho::usage = 
"OptimizeDixonEcho[] shows a manipulate panel which allows to optimize the dixon echos 
using the condition number of the water fat model."


FindInPhaseEchos::usage = 
"FindInPhaseEchos[echos, iop] finds the two nearest echos to inphase which are best 
used for unwrapping using the iop time."

Wrap::usage = 
"Wrap[data] wraps phase values between -Pi and Pi."

Unwrap::usage = 
"Unwrap[data] unwraps the given dataset. The data should be between -Pi and Pi. 
Unwrap[] is based on DOI: 10.1364/AO.46.006623 and 10.1364/AO.41.007437."

UnwrapSplit::usage = 
"UnwrapSplit[phase, data] unwarps the give phase dataset but splits the data into left and right using SplitData 
based in the data and performs the unwrapping separately. The data should be between -Pi and Pi.
UnwrapSplit[] is based on DOI: 10.1364/AO.46.006623 and 10.1364/AO.41.007437."

UnwrapList::usage = 
"UnwrapList[list] unwraps a 1D list of values between -Pi and Pi."


UnwrapDCT::usage = 
"UnwrapDCT[data] unwraps the given dataset using DCT transform . The data should be between -Pi and Pi.
UnwrapDCT[data, weights] unwraps using weighted least squares, weights can be Automatic or an array 
with the dimensions of data.

UnwrapDCT[] is based on DOI: 10.1364/JOSAA.11.000107."


(* ::Subsection::Closed:: *)
(*Options*)


DixonPrecessions::usage = 
"DixonPrecessions is an option for DixonReconstruct. Defines the rotation of the signal {-1,1} default is 1."

DixonFieldStrength::usage = 
"DixonFieldStrength is an option for DixonReconstruct. Defines the fieldstrengths in Tesla on which the data was acquired."

DixonFrequencies::usage = 
"DixonFrequencies is an option for DixonReconstruct. Defines the frequencies in ppm of the fat peaks being used."

DixonAmplitudes::usage = 
"DixonAmplitudes is an option for DixonReconstruct. Defines the relative amplitudes of the fat peaks being used. 
Can also be a fat model string, \"Fixed\", \"Full\", \"FitCL\", \"FitDB\", \"FitIDB\", 
\"CallCL\", \"CallDB\" or \"CallIDB\", see GenerateAmps."

DixonRelaxivity::usage = 
"DixonRelaxivity is an option for DixonReconstruct. Defines the T2 relaxation times in ms of water and the fat peaks 
being used. Is only used if DixonFixT2 is set to True."

DixonNucleus::usage = 
"DixonNucleus is an option for DixonReconstruct. Defines the nucleus for which the reconstruction is performed."

DixonTolerance::usage = 
"DixonTolerance is an option for DixonReconstruct. Defines at which change per iteration the iterative method stops. 
The change is the sum of R2star (1/s) and b0 (Hz) plus 100 times the phases (cycles) 
and bipolar phase drift (Hz). Default value is 1."

DixonMaskThreshold::usage = 
"DixonMaskThreshold is an option for DixonReconstruct. Defines at which Threshold the dixon reconstruction 
considers a voxel to be background noise. 
It is an absolute value of the first echo magnitude, default values is 0.1."

DixonFilterInput::usage = 
"DixonFilterInput is an option for DixonReconstruct. If True the input b0 and T2star values are smoothed 
using the DixonFilterType filter."

DixonFilterOutput::usage = 
"DixonFilterOutput is an option for DixonReconstruct. If True the output field maps are 
smoothed using the DixonFilterType filter before the water and fat maps are recomputed. The default is False.
R2 is always limited to 1 - 200 1/s."

DixonFilterSize::usage = 
"DixonFilterSize is an option for DixonReconstruct. Defines the filter size in voxels with which the 
input and output field maps are smoothed."

DixonIterations::usage = 
"DixonIterations is an option for DixonReconstruct. Defines the maximum iterations the fit can use."

DixonPhases::usage = 
"DixonPhases is an option for DixonReconstruct. It defines which phases to fit within the model.
The order is {R2, B0, bipolar phase, initial phase, bipolar phase drift}."

DixonFitPhase::usage =
"DixonFitPhase is an option for DixonReconstruct. If set to True the phase maps are fitted using polynomial functions,
the output maps only if DixonFilterOutput is True."

PhaseEchos::usage = 
"PhaseEchos is an option for DixonPhase. Can be Automatic or a list of two integers."

DixonClipFraction::usage =
"DixonClipFraction is an option for DixonReconstruct. If set True the fractions are clipped between 0 and 1, 
otherwise between -0.1 and 1.1."

DixonConstrainPhase::usage = 
"DixonConstrainPhase is an option for DixonReconstruct. If set True everything is fitted as real values."

DixonFilterType::usage = 
"DixonFilterType is an option for DixonReconstruct. FilterType can me \"Median\" or \"Laplacian\"."

DixonCorrectT1::usage = 
"DixonCorrectT1 is an option for DixonReconstruct. To perform T1 correction provide the TR and FA as 
a list, {TR, FA}. TR is in ms and FA in degrees."

DixonFixT2::usage = 
"DixonFixT2 is an option for DixonReconstruct. If set to true the R2' is fitted rather then the R2*. 
This is done by fixing the T2 of water and each fat peak to the DixonRelaxivity values."

DixonPhaseCorrection::usage =
"DixonPhaseCorrection is an option for DixonReconstruct. Can be False, True, 1, 2 or 3.
If True the echo phase that the model does not describe (e.g. eddy currents of the bipolar readout) is fitted as one smooth
quadratic field over the whole mask, with its own coefficients per echo. 1, 2 or 3 sets the order of the field
(linear, quadratic or cubic), True is 2. After a short fit the field is estimated from the
low fat voxels that fit the water fat model, weighted by their signal power, removed from the data and the fit is continued.
The echo phase terms that are not fitted (DixonPhases) are part of the field. The coordinates are set by DixonGeometry.
Needs at least 2 echoes more than the fitted phases and enough of these voxels (240 and 5% of the body), else it is skipped (\"Corrected\" is False)."

DixonGeometry::usage =
"DixonGeometry is an option for DixonReconstruct. Sets the coordinates of the DixonPhaseCorrection field.
None uses the voxel index and the voxel size {z, y, x} uses mm, both from the image centre. The 4x4 affine aff given by
ImportNii with NiiMethod \"geometry\" uses the scanner position in mm, left-right and anterior-posterior from the isocentre
and feet-head from the stack centre (the table moves the stack to the isocentre). The field and the fit are the same for
all three, only the coefficients in \"PhaseCorrectionInfo\" differ."

DixonFixBonds::usage =
"DixonFixBonds is an option for DixonReconstruct. Can be False, True or {refFraction, {low, high}}.
If not False and the fat model fits the double bonds (\"CallDB\" or \"FitDB\"), the double bond is fixed in low fat voxels
to the median double bond of the voxels with a fat fraction above refFraction. The fixed solution is used below
the fat fraction low, the fitted one above high and they are blended in between (low = high gives a hard switch).
True uses {0.85, {0.2, 0.4}}. With fewer than 100 reference voxels the \"Fixed\" model value 2.62 is used."

DixonFatShift::usage =
"DixonFatShift is an option for DixonReconstruct. Can be False or True.
If True the frequency shift of the fat signal relative to water is included, which is caused by the magnetic susceptibility
of fat and depends on the angle of the muscle fibers to B0. After a short fit the shift is fitted per voxel, with the double
bond fixed if the fat model fits it, smoothed in-plane and then kept fixed in the final fit. With DixonPhaseCorrection the echo
phase and the shift are estimated three times, each with the result of the other. Where there is little water or
fat the shift cannot be measured and is filled in from the surroundings. The map \"FatShift\" is in ppm, positive is towards water.
Needs at least 6 echoes, else it is skipped."

MonitorUnwrap::usage = 
"MonitorUnwrap is an option for Unwrap. Monitor the unwrapping progress."

UnwrapDimension::usage = 
"UnwrapDimension is an option for Unwrap. Can be \"2D\" or \"3D\". 2D is for unwarpping 2D images or unwrapping 
the individual images from a 3D dataset (does not unwrap in the slice direction). 
3D unwraps a 3D dataset in all dimensions."

DixonGraphCut::usage =
"DixonGraphCut is an option for DixonPhase. False or the in-plane block size in voxels (default 3) of the 3D graph cut
that chooses between the water and fat solution of the initial b0 map."

UnwrapMask::usage =
"UnwrapMask is an option for DixonPhase. If True the mask is used as weights in UnwrapDCT, which removes 
artefacts at the mask edges but is slower."

UnwrapThresh::usage =
"UnwrapThresh is an option for Unwrap. Is a value between 0.3 and 0.9 (default 0.5), and defines when 
to unwrap, the higher the value the less unwrapping will be done."

DixonBipolar::usage = 
"DixonBipolar is an option for DixonPhase and FindInPhaseEchos. For DixonPhase False leaves out the bipolar phase, for echoes that all have the
same readout direction, e.g. one echo per acquisition. For FindInPhaseEchos True only finds echos of the same polarity."

(* ::Subsection::Closed:: *)
(*Error Messages*)


Unwrap::data2D = "Unwrapping Dimensions is 2D and this can only be preformed on 2D or 3D data. This data is `1`D."

Unwrap::data3D = "Unwrapping Dimensions is 3D and this can only be preformed on 3D data. This data is `1`D."

Unwrap::dim = "Unwrapping Dimensions can be \"2D\" or \"3D\", current value is `1`."

UnwrapDCT::dim = "The weights dimensions `2` do not match the data dimensions `1`."

DixonPrecessionCheck::sign = "The opposite precession sense fits the data better than
DixonPrecessions -> `1` (residual ratio `2`), check the DixonPrecessions setting."

DixonReconstruct::pcor = "The echo phase correction needs at least `2` echoes (two more than the fitted phase terms), the data has `1`, it is skipped."

DixonReconstruct::bond = "DixonFixBonds needs a fat model that fits only the double bond (\"CallDB\" or \"FitDB\"), it is skipped."

DixonReconstruct::shift = "DixonFatShift needs at least 6 echoes, the data has `1`, it is skipped."

DixonReconstruct::empty = "The data has no signal."

DixonReconstruct::opt = "`1` must be True or False, the value `2` is taken as False."

DixonPhase::echo = "DixonPhase needs at least 3 echoes, the data has `1`."

DixonPhase::empty = "The data has no signal, the field maps are zero."

DixonPhase::order = "The echo times are not ascending, the graph cut is skipped."

DixonPhase::spacing = "The echo spacing is not equal, the bipolar phase is not aligned per object."


(* ::Section:: *)
(*Functions*)


Begin["`Private`"]


(* ::Subsection::Closed:: *)
(*Fat spectra*)


(*fat model used in multiple functions as options*)
dixFreq = ({{4.7}, {0.89, 1.3, 1.58, 2.03, 2.25, 2.76, 4.07, 4.3, 5.22, 5.32}} - 4.7); (*ppm with water = 0*)
dixAmp = {{1}, {0.089, 0.577, 0.059, 0.093, 0.059, 0.013, 0.02, 0.02, 0.01, 0.059}}; (*{17.5, 3.0, 0.62}*)
dixRel = {{35}, {80, 85, 35, 45, 50, 40, 50, 50, 35, 35}+50};(*in ms*)


(* ::Subsection:: *)
(*DixonPhase*)


(* ::Subsubsection::Closed:: *)
(*DixonPhase*)


Options[DixonPhase] = {
	DixonPrecessions -> 1,
	DixonFieldStrength -> 3,
	DixonNucleus -> "1H",
	DixonFrequencies -> dixFreq,
	DixonAmplitudes -> dixAmp,
	MonitorCalc->False,
	UnwrapDimension->"3D",
	UnwrapMask->True,
	MaxIterations->15,
	PhaseEchos -> Automatic,
	DixonGraphCut -> 3,
	DixonBipolar -> True
};

SyntaxInformation[DixonPhase] = {"ArgumentsPattern" -> {_, _, OptionsPattern[]}};

DixonPhase[{real_, imag_}, echos_, OptionsPattern[]] := Block[{
	freqs, amps, iop, A, Ah, Ai, Ap, proj, e1, e2, de, dt, hz, bip, mat, msk, comp, compi, ph, ph1, ph0, phi, 
	ph1i, ph0i, norm, i, itt, l, hl, sw0, normN, UF, n, t2s, r2s, Ac,
	unwrapF, um, cr, dm, t1 ,t2, t3, sl, bp, gc, objs, bipolar
	},

	(*initial phase 10.1016/J.MRI.2010.08.011*)
	(*bipolar phase 10.1002/mrm.24657*)

	(*the bipolar echo triplets need 3 echoes*)
	If[Length[echos] < 3,
		Message[DixonPhase::echo, Length[echos]];
		Return[$Failed, Block]
	];

	(*define the water and fat frequencies and amplitudes*)
	freqs = OptionValue[DixonPrecessions] OptionValue[DixonFieldStrength] OptionValue[DixonFrequencies] GyromagneticRatio[OptionValue[DixonNucleus]];
	amps = # / Total[#] & /@ OptionValue[DixonAmplitudes];
	iop = 1 / Abs[Total[(amps[[2]]^2) (freqs[[2]] - freqs[[1,1]])] / Total[amps[[2]]^2]];

	(*define the solution matrix*)
	A = (Total /@ (amps Exp[(2 Pi freqs #) I ])) & /@ echos;
	Ah = ConjugateTranspose[A];
	Ai = Inverse[Re[Ah . A]];
	(*pseudo inverse and the projection on the residual space of the water fat model*)
	Ap = PseudoInverse[A];
	proj = IdentityMatrix[Length[echos]] - A . Ap;

	(*make the time matrix*)
	bip = (-1)^Range[Length[echos]];
	mat = -I Transpose[{echos, Abs[bip], bip}];

	(*get the two first inphase locations and calculate timing*)
	e1 = OptionValue[PhaseEchos];
	{e1, e2} = If[e1===Automatic, FindInPhaseEchos[echos, iop], e1];
	de = e2 - e1;
	dt = (echos[[e2]] - echos[[e1]]);
	hz = {Abs[1/dt], 0.5, 0.25};

	(*prepare signals for*)
	comp = Transpose[ToPackedArray[N@Chop@real] + ToPackedArray[N@Chop@imag] I];
	msk = Unitize@Total@Abs@comp;

	(*first echo for t2star*)
	n = First@FirstPosition[echos, First[Select[echos, # > 0.75 iop &]]];

	(*no signal gives zero maps*)
	If[Total[msk, -1] === 0,
		Message[DixonPhase::empty];
		Return[{ConstantArray[0., Dimensions[msk]]& /@ Range[4], {e1, e2, n}}, Block]
	];

	(*crop data to speed up processing*)
	cr = FindCrop[msk];
	dm = Dimensions[msk];
	comp = compi = ApplyCrop[#, cr] & /@ comp;
	msk = Round@ApplyCrop[msk, cr];

	(*prepare iterative optimization*)
	itt = OptionValue[MaxIterations];
	ph = ph1 = ph0 = phi = ph1i = ph0i = ToPackedArray[0. Re@First@compi];
	norm = {{1., 1., 1.}};
	i = 0;
	l = Length[echos];
	hl = Floor[l/3];
	sl = Range[e1, l - de, Min[{hl, 3}]];
	bp = Range[2, l - 1, 2];
	sw0 = False;
	bipolar = OptionValue[DixonBipolar];

	(*unwrapping function, optionally with the mask as weights, with the DCT constant restored*)
	um = OptionValue[UnwrapMask];
	unwrapF = Switch[OptionValue[UnwrapDimension],
		"2D", With[{w = If[um, MaskWeights /@ msk, 1. & /@ msk]}, 
			Function[psi, MapThread[RestoreDC[#1, UnwrapDCTi[#2 #1, #3], #2]&, {psi, msk, w}]]],
		"3D", With[{w = If[um, MaskWeights[msk], 1.]}, 
			RestoreDC[#, UnwrapDCTi[msk #, w], msk]&]
	];

	(*start optimization*)
	t1=t2=t3=0.;
	If[OptionValue[MonitorCalc], PrintTemporary[Dynamic[{i, normNor[norm], {t1,t2,t3}}]]];
	Do[If[i =!= 0, AppendTo[norm, norm[[-1]]]];i++;

		(*b0 phase*)
		t1 = First@AbsoluteTiming[
			phi = Mean[unwrapF/@Arg[compi[[sl + de]] Conjugate[compi[[sl]]]]];
			norm[[-1, 1]] = Norm@Flatten@Pick[phi, msk, 1];
			ph += phi;
			normN = normNor[norm];
		];

		(*biplolar phase*)
		t2 = First@AbsoluteTiming[
			If[bipolar && normN[[2]] >= 1,
				UF = If[normN[[3]] < 25 || sw0, sw0 = True; # &, unwrapF];
				ph0i = Mean[UF /@ Arg[bip[[bp]] Conjugate[compi[[bp - 1]] compi[[bp + 1]]] compi[[bp]]^2]];
				norm[[-1, 2]] = Norm@Flatten@Pick[ph0i, msk, 1];
				ph0 += ph0i
			];
			normN = normNor[norm];
		];

		(*initial phase*)
		t3 = First@AbsoluteTiming[
			Ac = Ah . compi; 
			ph1i = unwrapF[Arg[DotAc[RotateDimensionsLeft[Ac], RotateDimensionsLeft[Ai . Ac]]]];
			norm[[-1, 3]] = Norm@Flatten@Pick[ph1i, msk, 1];
			ph1 += ph1i;
			normN = normNor[norm];
		];

		(*remove estimated phases for next iteration*)
		compi = ApplyPhase[comp, hz {ph, ph1, ph0}, mat];

		(*stop if norm does not change anymore*)
		If[AllTrue[normN[[If[bipolar, All, {1, 3}]]], # < 10 &], Break[]]
	, {itt}];

	(*get R2 star*)
	t2s = Last@T2Fit[Abs[Transpose[comp[[n ;;]]]], echos[[n ;;]]];
	r2s = DivideNoZero[1, t2s];
	mat = Transpose[Join[{echos}, -I {echos, Abs[bip], bip}]];

	(*one mask per connected object*)
	objs = ObjectMasks[msk];

	(*bipolar phase per object from its echo triplets, they need equal echo spacing*)
	If[bipolar,
		If[Max[Abs[Differences[echos, 2]]] <= 0.01 Abs[Mean[Differences[echos]]],
			ph0 = AlignBipolar[comp, ph0, objs, bip, bp],
			Message[DixonPhase::spacing]
		]
	];

	(*b0 alias per object, on data without decay*)
	compi = ApplyPhase[comp, Prepend[hz, 1] {Clip[r2s, {0., 200.}], ph, ph1, ph0}, mat];
	ph += 2 Pi SelectAlias[compi, ph / (2 Pi), proj, echos, dt, 1 / iop, objs];

	(*graph cut chooses the water or fat solution of b0 per block, on data without bipolar phase and decay*)
	gc = OptionValue[DixonGraphCut];
	If[IntegerQ[gc],
		compi = ApplyPhase[comp, Prepend[hz, 1] {Clip[r2s, {0., 200.}], 0. ph, 0. ph1, ph0}, mat];
		ph = 2 Pi GraphCutField[compi, hz[[1]] ph / (2 Pi), msk, {proj, Ap}, echos, 1 / iop, gc] / hz[[1]];

		(*update the initial phase to the new b0*)
		compi = ApplyPhase[comp, Prepend[hz, 1] {0. r2s, ph, ph1, ph0}, mat];
		Ac = Ah . compi;
		ph1 += unwrapF[Arg[DotAc[RotateDimensionsLeft[Ac], RotateDimensionsLeft[Ai . Ac]]]];
	];

	(*make initial phase take up the global sign of the signal, ph1 holds twice the initial phase*)
	compi = ApplyPhase[comp, Prepend[hz, 1] {r2s, ph, ph1, ph0}, mat];
	ph1 += msk 2 Arg[Total[Flatten[Total[Ap . compi]]]];

	(*scale output and reverse cropping*)
	{ph, ph1, ph0} = hz {ph, ph1, ph0} / (2 Pi);
	{ph, t2s, ph1, ph0} = ReverseCrop[#, dm, cr] & /@ {ph, t2s, ph1, ph0};

	(*the output*)
	{{ph, t2s, ph1, ph0}, {e1, e2, n}}
]


normNor[norm_] := 100 (Last[norm] / (Max /@ Transpose[norm]))


RestoreDC[psi_, unw_, msk_] := msk (unw + Arg[Total[Flatten[msk Exp[I (psi - unw)]]]])


AlignBipolar[comp_, ph0_, objs_, bip_, bp_] := Block[{trip},
	(*echo triplets, without b0 and initial phase, weighted by the signal, the angle is the bipolar phase in the units of ph0*)
	(*linear bipolar phase along the readout 10.1002/mrm.21747 and 10.1002/jmri.22111*)
	trip = Total[bip[[bp]] Conjugate[comp[[bp - 1]] comp[[bp + 1]]] comp[[bp]]^2];

	(*per object a linear bipolar phase from the triplets, and the map within half a cycle of it*)
	Total[Table[With[{pl = BipolarPlane[o trip]}, o (pl + Arg[Exp[I (ph0 - pl)]])], {o, objs}]]
]


BipolarPlane[trip_] := Block[{sl, cen, pl},
	(*phase step per voxel along z, y and x from the products of neighbouring triplets, unit weight per voxel*)
	sl = Table[Arg[Total[Flatten[Conjugate[#1] #2 & @@ EdgeParts[Sign[trip], ax]]]], {ax, 3}];

	(*linear phase around the centre of the object, the offset from the triplets*)
	cen = Mean[N@Position[Unitize[Abs[trip]], 1]];
	pl = Outer[Plus, Sequence @@ MapThread[#1 (Range[#2] - #3) &, {sl, Dimensions[trip], cen}]];
	pl + Arg[Total[Flatten[trip Exp[-I pl]]]]
]


(*one mask per connected object of the mask*)
ObjectMasks[msk_] := Block[{lab},
	lab = MorphologicalComponents[msk];
	Table[1 - Unitize[lab - c], {c, Max[lab]}]
]


SelectAlias[comp_, b0_, proj_, echos_, dt_, fs_, objs_] := Block[{
		size, mean, ref, kb, nAlias, res, shift, cand, kAll
	},
	(*field map ambiguity 10.1002/mrm.20654, offsets between disconnected regions 10.1002/mrm.10354*)
	(*b0 in units of 1/dt, comp without decay and phases, proj on the residual space of the water fat model*)

	(*object sizes, the largest is the reference*)
	size = Total[#, -1] & /@ objs;
	mean = Function[map, Table[Total[o map, -1], {o, objs}] / size];
	ref = First@Ordering[size, -1];

	(*align the other objects to the mean b0 of the reference*)
	kb = Round[mean[b0][[ref]] - mean[b0]];

	(*number of different aliases, the echo steps between the two echoes of b0*)
	nAlias = Max[2, Round[dt / Mean[Differences[echos]]]];

	(*model residual of each alias per object*)
	res = AliasResidual[comp, #, Transpose[proj], echos, dt, fs, nAlias] & /@ objs;

	(*one global alias from the residual summed over all objects, the reference takes the smallest field*)
	shift = First@Ordering[Table[
		Total@MapThread[#1[[Mod[#2 + alias, nAlias] + 1]] &, {res, kb}]
	, {alias, 0, nAlias - 1}]] - 1;
	cand = Select[Range[-nAlias, nAlias], Divisible[# - shift, nAlias] &];
	kAll = First@MinimalBy[cand, Abs[mean[b0][[ref]] + #] &];

	(*each voxel gets the b0 alias of its object*)
	Total[(kb + kAll) objs]
]


AliasResidual[comp_, obj_, proj_, echos_, dt_, fs_, nAlias_] := Block[{pos, sig, wd},
	(*signals of the object as voxel rows*)
	pos = Position[obj, 1];
	sig = Transpose[Extract[#, pos] & /@ comp];

	(*search window around each alias, from the fat shift fs*)
	wd = Min[0.18 Abs[fs], 0.2 / dt];

	(*per voxel the lowest residual within the window around each alias*)
	(*variable projection residual 10.1002/mrm.21522*)
	(*summed residual of each alias*)
	Table[Total[Min /@ Transpose@Table[
		Total[Abs[sig . (Exp[-2 Pi I (k / dt + df) echos] proj)]^2, {2}]
	, {df, -wd, wd, wd / 8}]], {k, 0, nAlias - 1}]
]


(* ::Subsubsection::Closed:: *)
(*GraphCutField*)


GraphCutField[comp_, b0_, msk_, {proj_, ainv_}, echos_, fs_, ds_] := Block[{
		nz, ny, nx, pairs, tau, taus, qmat, terms, energy, c0, bmask, bfield,
		dims, sel, nBlock, toGrid, eNorm, width, grid, res, swap,
		fLow, fHigh, rLow, rHigh, gLow, gHigh, gEnergy, ids, unary, edges,
		lowP, lowQ, highP, highQ, enP, enQ, weight, cLL, cLH, cHL, cHH, pair,
		src, snk, dirEdges, caps, flow, srcSide, useHigh, cand, b0s, amp, ffc, pad
	},
	(*b0 in Hz from a graph cut on blocks of ds x ds voxels, fs is the fat shift in Hz*)
	(*proj and ainv the residual projection and pseudo inverse of the water fat matrix*)
	(*graph cut 10.1002/mrm.22177, on blocks 10.1002/mrm.26479*)
	(*the search width needs ascending echoes, else the field is kept*)
	If[!AllTrue[Differences[echos], Positive],
		Message[DixonPhase::order];
		Return[b0, Block]
	];
	{nz, ny, nx} = Dimensions[b0];

	(*echo pairs and their unique time differences*)
	pairs = Select[Tuples[Range[Length[echos]], 2], #[[1]] >= #[[2]] &];
	tau = Round[echos[[#[[1]]]] - echos[[#[[2]]]], 10.^-7] & /@ pairs;
	taus = DeleteCases[Union[tau], 0.];

	(*pair weights for the energy, c0 and each c_tau of the residual r(f) = c0 + 2 Re Sum c_tau Exp[2 Pi I f tau]*)
	qmat = ToPackedArray[N@Join[
		{Boole[Equal @@ #] & /@ pairs, Boole[Equal @@ #] proj[[Sequence @@ #]] & /@ pairs},
		Table[Boole[tau[[i]] == tk] proj[[Sequence @@ pairs[[i]]]], {tk, taus}, {i, Length[pairs]}]
	], Complex];

	(*all pair terms per slice, summed per block*)
	terms = Transpose[Table[
		With[{sig = Flatten /@ comp[[All, z]]}, qmat . (Conjugate[sig[[pairs[[All, 1]]]]] sig[[pairs[[All, 2]]]])]
	, {z, nz}]];
	terms = BlockSum[ArrayReshape[#, {nz, ny, nx}], ds] & /@ terms;

	(*block mask and mean start field per block*)
	bmask = BlockSum[msk, ds];
	bfield = DivideNoZero[BlockSum[b0 msk, ds], bmask];
	bmask = Unitize[bmask];
	dims = Dimensions[bmask];
	sel = Flatten@Position[Flatten[bmask], 1];
	nBlock = Length[sel];
	(*values on the block grid, zero outside the masked blocks*)
	toGrid = ArrayReshape[Normal@SparseArray[Transpose[{sel}] -> #, Times @@ dims, 0.], dims] &;

	(*masked block values*)
	{energy, c0} = Re[(Flatten /@ terms[[;; 2]])[[All, sel]]];
	terms = (Flatten /@ terms[[3 ;;]])[[All, sel]];
	bfield = Flatten[bfield][[sel]];

	(*residual per block on a grid around its mean start field, relative to the median energy*)
	eNorm = Median[energy];
	(*search over +-1.25 fs, at most half the alias period 1/dTE, in steps of 5 Hz*)
	width = Min[1.25 fs, 0.5 / Min[Differences[echos]]];
	grid = Range[-width, width, 5.];
	res = Transpose[terms] Exp[2. Pi I Outer[Times, bfield, taus]];
	res = (c0 + 2 Re[res . Exp[2. Pi I Outer[Times, taus, grid]]]) / eNorm;

	(*two candidate fields per block at least fs/2 apart, sorted in a low and high field which makes the problem submodular*)
	{fLow, rLow, fHigh, rHigh} = Transpose[GraphCutCandidatesC[res, grid, 0.5 fs]];
	{fLow, fHigh} = {fLow + bfield, fHigh + bfield};
	swap = UnitStep[fLow - fHigh];
	{fLow, fHigh, rLow, rHigh} = {
		fLow + swap (fHigh - fLow), fHigh - swap (fHigh - fLow),
		rLow + swap (rHigh - rLow), rHigh - swap (rHigh - rLow)
	};

	(*candidates, energy, unary costs and block ids on the block grid*)
	{gLow, gHigh, gEnergy, unary} = toGrid /@ {fLow, fHigh, energy / eNorm, rHigh - rLow};
	ids = Round@toGrid[N@Range[nBlock]];
	edges = {};
	pad = ConstantArray[{0, 0}, 3];

	(*smoothness costs between neighbouring blocks p and q in z, y and x*)
	Do[
		{lowP, lowQ} = EdgeParts[gLow, ax];
		{highP, highQ} = EdgeParts[gHigh, ax];
		{enP, enQ} = EdgeParts[gEnergy, ax];

		(*cost min(E) (df/fs)^2 for the four label combinations, zero if a block is outside the mask*)
		weight = (Times @@ EdgeParts[bmask, ax]) (enP + enQ - Abs[enP - enQ]) / (2 fs^2);
		{cLL, cLH, cHL, cHH} = weight # & /@ {
			(lowP - lowQ)^2, (lowP - highQ)^2, (highP - lowQ)^2, (highP - highQ)^2
		};

		(*pairwise edge weight and the rest moved to the unary costs*)
		pair = Ramp[(cLH + cHL - cLL - cHH) / 2];
		unary += ArrayPad[cHL - cLL - pair, ReplacePart[pad, ax -> {0, 1}]];
		unary += ArrayPad[cLH - cLL - pair, ReplacePart[pad, ax -> {1, 0}]];
		edges = Join[edges, Pick[
			Transpose[Append[Flatten /@ EdgeParts[ids, ax], Flatten[pair]]],
			Unitize[Flatten[pair]], 1
		]];
	, {ax, 3}];

	(*terminal edges, from the source for a positive and to the sink for a negative unary cost*)
	src = nBlock + 1;
	snk = nBlock + 2;
	unary = Flatten[unary][[sel]];
	edges = Join[edges,
		Pick[Transpose[{ConstantArray[src, nBlock], Range[nBlock], unary}], UnitStep[-unary], 0],
		Pick[Transpose[{Range[nBlock], ConstantArray[snk, nBlock], -unary}], UnitStep[unary], 0]
	];

	(*maximum flow over the edges in both directions*)
	dirEdges = Join[edges[[All, ;; 2]], Reverse /@ edges[[All, ;; 2]]];
	caps = Join[edges[[All, 3]], edges[[All, 3]]];
	flow = FindMaximumFlow[
		Graph[Range[nBlock + 2], DirectedEdge @@@ dirEdges, EdgeCapacity -> caps],
		src, snk, "OptimumFlowData"
	]["FlowMatrix"];

	(*minimum cut, the source side is what the source still reaches in the residual graph*)
	flow = SparseArray[dirEdges -> caps, {nBlock + 2, nBlock + 2}] - flow + Transpose[flow];
	(*edges that still have capacity, above rounding noise*)
	flow = AdjacencyGraph[Range[nBlock + 2], UnitStep[flow - 10.^-9], DirectedEdges -> True];
	srcSide = VertexOutComponent[flow, src];

	(*blocks on the source side take the low field candidate*)
	useHigh = ConstantArray[1, nBlock];
	useHigh[[Select[srcSide, # <= nBlock &]]] = 0;

	(*block field and the start field moved by the step to the chosen candidate, upsampled to the voxels*)
	cand = msk toGrid[fLow + useHigh (fHigh - fLow)][[All, Ceiling[Range[ny] / ds], Ceiling[Range[nx] / ds]]];
	useHigh -= UnitStep[Abs[bfield - fLow] - Abs[bfield - fHigh]];
	b0s = b0 + msk toGrid[useHigh (fHigh - fLow)][[All, Ceiling[Range[ny] / ds], Ceiling[Range[nx] / ds]]];

	(*fat fraction at the block field*)
	amp = Table[Abs[ainv . (comp[[All, z]] Exp[-2. Pi I Outer[Times, echos, cand[[z]]]])], {z, nz}];
	ffc = DivideNoZero[amp[[All, 2]], amp[[All, 1]] + amp[[All, 2]]];

	(*water keeps the start field unless it is more than fs/8 from the block field, fat takes the block field*)
	ffc = 1 - (1 - ffc) (1 - Clip[8 Abs[cand - b0s] / fs - 1, {0., 1.}]);
	b0s + ffc (cand - b0s)
]


BlockSum[dat_, ds_] := Block[{sumY, sumX},
	(*summation matrices for blocks of ds voxels in y and x, the last block can be partial*)
	{sumY, sumX} = Table[
		ToPackedArray[N@Table[Boole[Ceiling[j / ds] == i], {i, Ceiling[len / ds]}, {j, len}]]
	, {len, Rest[Dimensions[dat]]}];

	(*block sums per slice*)
	sumY . # . Transpose[sumX] & /@ dat
]


(*the two blocks of each neighbour pair along axis ax*)
EdgeParts[arr_, ax_] := With[{a = Sequence @@ ConstantArray[All, ax - 1]}, {arr[[a, ;; -2]], arr[[a, 2 ;;]]}]


(* ::Subsubsection::Closed:: *)
(*GraphCutCandidatesC*)


GraphCutCandidatesC = Compile[{{res, _Real, 1}, {grid, _Real, 1}, {sep, _Real, 0}},
	Block[{n, step, loc, far, pos1, pos2, curv},
		n = Length[res];
		step = grid[[2]] - grid[[1]];

		(*local minima*)
		loc = Select[Range[2, n - 1], res[[#]] < res[[# - 1]] && res[[#]] <= res[[# + 1]] &];

		(*lowest local minimum (or the global minimum), and the lowest other one at least sep away (or the first again)*)
		pos1 = If[Length[loc] > 0, loc[[First[Ordering[res[[loc]], 1]]]], First[Ordering[res, 1]]];
		far = Select[loc, Abs[grid[[#]] - grid[[pos1]]] >= sep &];
		pos2 = If[Length[far] > 0, far[[First[Ordering[res[[far]], 1]]]], pos1];

		(*parabolic refinement, field and residual of both candidates*)
		Flatten[Table[
			curv = If[1 < p < n, res[[p - 1]] - 2 res[[p]] + res[[p + 1]], 0.];
			{grid[[p]] + If[curv > 0, 0.5 step (res[[p - 1]] - res[[p + 1]]) / curv, 0.], res[[p]]}
		, {p, {pos1, pos2}}]]
	],
RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}, Parallelization -> True];


(* ::Subsubsection::Closed:: *)
(*ApplyPhase*)


ApplyPhase = Compile[{{comp, _Complex, 4}, {phase, _Complex, 4}, {mat, _Complex, 2}},
	comp Exp[mat . phase],
RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}, Parallelization -> True];


(* ::Subsubsection::Closed:: *)
(*DotAc*)


DotAc = Compile[{{v1, _Complex, 1}, {v2, _Complex, 1}}, 
	v1 . v2,
RuntimeOptions -> {"Speed", "WarningMessages" -> False}, Parallelization -> True, RuntimeAttributes -> {Listable}];


(* ::Subsection:: *)
(*DixonReconstruct*)


(* ::Subsubsection::Closed:: *)
(*FixDixonFlips*)


SyntaxInformation[FixDixonFlips] = {"ArgumentsPattern" -> {{_, _, _, _}}};

FixDixonFlips[{mag_, phase_, real_, imag_}] := Block[{
		comp, mask, flips, objs, flipObj, objFlips, step, ref, even, extra
	},
	comp = real + I imag;
	mask = Unitize[Total[Transpose[Abs[comp]]]];

	(*echoes that are flipped in the whole volume*)
	flips = FindComplexFlips[comp, mask];
	comp[[All, flips]] *= -1;

	(*separate body parts of at least 5% of the mask*)
	objs = ObjectMasks[DeleteSmallComponents[MorphologicalComponents[mask], Round[0.05 Total[mask, -1]]]];
	If[Length[objs] < 2, objs = {}];

	(*echoes that are flipped in only some of the body parts*)
	flipObj = Function[{obj, echoes}, Do[comp[[All, echo]] *= 1 - 2 obj, {echo, echoes}]];
	objFlips = FindComplexFlips[comp, #] & /@ objs;
	If[Flatten[objFlips] =!= {},
		MapThread[flipObj, {objs, objFlips}];

		(*mean phase step between the echoes per part, the parts without flips are the reference*)
		step = Total[Transpose[Sign[comp[[All, 2 ;;]] Conjugate[comp[[All, ;; -2]]]]]];
		step = Total[# step, -1] & /@ objs;
		ref = Total[step Boole[# === {} & /@ objFlips]];
		If[ref == 0, ref = First[MaximalBy[step, Abs]]];

		(*also flip the even echoes of a part with the opposite step*)
		even = Range[2, Dimensions[comp][[2]], 2];
		extra = MapThread[If[#1 =!= {} && Re[#2 Conjugate[ref]] < 0, even, {}] &, {objFlips, step}];
		MapThread[flipObj, {objs, extra}];

		(*one list of echoes per body part*)
		flips = MapThread[SymmetricDifference[flips, SymmetricDifference[#1, #2]] &, {objFlips, extra}]
	];

	{If[flips === {},
		{mag, phase, real, imag},
		Through[{Abs, Arg, Re, Im}[comp]]
	], flips}
]


FindComplexFlips[compI_, mask_] := Block[{
		nEcho, comp, mag, sel, trip, quad, signs, flips
	},
	(*needs at least four echoes*)
	nEcho = Dimensions[compI][[2]];
	If[nEcho < 4, Return[{}, Block]];

	(*unit signal of the voxels with enough signal, per echo*)
	comp = Flatten /@ Transpose[compI];
	mag = Mean[Abs[comp]];
	sel = Flatten[Position[DixonSignalMask[mag, Flatten[mask]], 1]];
	comp = Sign[comp[[All, sel]]];

	(*echo triplets without b0, products of neighbouring triplets also without bipolar phase*)
	trip = Table[comp[[echo]]^2 Conjugate[comp[[echo - 1]] comp[[echo + 1]]], {echo, 2, nEcho - 1}];
	quad = Re[Mean /@ (Most[trip] Rest[trip])];
	trip = Re[Mean /@ trip];

	(*no flips if all products are positive or if they are not clear*)
	If[Min[quad] > 0 || Min[Abs[quad]] < 0.2, Return[{}, Block]];

	(*sign per triplet, the overall sign follows the measured triplets*)
	signs = FoldList[Times, 1, Sign[quad]];
	If[signs . trip < 0, signs = -signs];

	(*sign per echo, a triplet gives the sign between its first and last echo*)
	flips = ConstantArray[1, nEcho];
	Do[flips[[echo + 2]] = signs[[echo]] flips[[echo]], {echo, nEcho - 2}];

	(*fewest flips in the odd and in the even echoes*)
	Do[If[Total[flips[[start ;; ;; 2]]] < 0, flips[[start ;; ;; 2]] *= -1], {start, 2}];
	Flatten[Position[flips, -1]]
]


(* ::Subsubsection::Closed:: *)
(*DixonReconstruct*)


Options[DixonReconstruct] = {
	DixonPrecessions -> 1, 
	DixonFieldStrength -> 3, 
	DixonNucleus -> "1H",
	DixonFrequencies -> dixFreq,
	DixonAmplitudes -> dixAmp,
	DixonRelaxivity -> dixRel,
	DixonIterations -> 10, 
	DixonTolerance -> 1, 
	DixonMaskThreshold -> 0.1,
	DixonFilterInput -> False, 
	DixonFilterOutput -> False,
	DixonFilterSize -> 1,
	DixonFilterType -> "Median",
	DixonPhases -> {True, True, False, False, False},
	DixonClipFraction -> False,
	DixonCorrectT1-> False,
	DixonFixT2 ->False,
	DixonPhaseCorrection -> False,
	DixonGeometry -> None,
	DixonFixBonds -> False,
	DixonFatShift -> False,
	DixonConstrainPhase -> False,
	MonitorCalc -> False,
	DixonFitPhase -> False,
	Parallelize ->True
};


SyntaxInformation[DixonReconstruct] = {"ArgumentsPattern" -> {_, _, _, _., _., OptionsPattern[]}};

DixonReconstruct[{real_, imag_}, echo_, opts : OptionsPattern[]] := DixonReconstruct[{real, imag}, echo, {0, 0, 0, 0}, opts]

DixonReconstruct[{real_, imag_}, echo_, {b0i_}, opts : OptionsPattern[]] := DixonReconstruct[{real, imag}, echo, {b0i, 0, 0, 0}, opts]

DixonReconstruct[{real_, imag_}, echo_, {b0i_, t2i_}, opts : OptionsPattern[]] := DixonReconstruct[{real, imag}, echo, {b0i, t2i, 0, 0}, opts]

DixonReconstruct[{real_, imag_}, echo_, {b0i_, t2i_, ph0i_}, opts : OptionsPattern[]] := DixonReconstruct[{real, imag}, echo, {b0i, t2i, ph0i, 0}, opts]


DixonReconstruct[{real_, imag_}, echo_, {b0i_, t2i_, ph0i_, phbi_}, OptionsPattern[]] := Block[{
		mon, freqs, amps, eta, maxItt, thresh, filti, filto, filtFunc, n, mout, con, sig,
		t1c, tr, fa, t1f, t1m, sf, sw, ne, vp, v1, sel, fitSel, r2, phi, par,
		matA, matAc, matAi, vec, matC, complex, mask, max, scale, zero, ipi, masks, ph,
		result, itt, res, fraction, signal, iop, fitphase, pcor, pord, fixb, xm, nt, extra, pmap, pinfo, ff, b0, fat, dbFit, binfo,
		fshift, bond, refFF, short, nPass, raw, ppmHz, shift, dbRef, matS, nS,
		filtType, filtSize, nuc, prec, fieldStr, ampMod, relax, fixT2, corT1, clipFr, geo
	},


	(*---- algorithm is base on: ----*)	

	(*Triplett WT et.al. 10.1002/mrm.24917 - fat peaks*)
	(*Reeder et.al. 10.1002/mrm.20624 - iDEAL*)
	(*Huanzhou Yu et.al. 10.1002/jmri.21090 - iDEAL algorithm and T2* correction*)
	(*Bydder et.al. 10.1016/j.mri.2010.08.011 - initial phase*)
	(*Peterson et.al.10.1002/mrm.24657 - bipolar*)
	(*Chebrolu et.al. 10.1002/mrm.22300 - two t2* species*)
	(*Peterson et. al. 10.1002/MRM.24297 - fatty acid composition*)
	(*Bydder et al. 10.1016/j.mri.2011.07.004 - a matrix with bonds*)
	(*Hamilton et al. 10.1002/nbm.1622 - model cl db idb*)
	(*Baudin et al. 10.1002/mrm.70565 - fat frequency shift*)

	(*---- all the options and bookkeeping for what is needed ----*)

	(*monitoring, optimization and filter settings*)
	{mon, par, eta, maxItt, thresh} = OptionValue[{MonitorCalc, Parallelize, DixonTolerance, DixonIterations, DixonMaskThreshold}];
	{filti, filto, filtType, filtSize, fitphase} = OptionValue[{DixonFilterInput, DixonFilterOutput, DixonFilterType, DixonFilterSize, DixonFitPhase}];

	(*signal model settings*)
	{nuc, prec, fieldStr, freqs} = OptionValue[{DixonNucleus, DixonPrecessions, DixonFieldStrength, DixonFrequencies}];
	{ampMod, relax, fixT2, corT1, clipFr} = OptionValue[{DixonAmplitudes, DixonRelaxivity, DixonFixT2, DixonCorrectT1, DixonClipFraction}];

	(*fitted phases and correction settings*)
	{sel, con} = OptionValue[{DixonPhases, DixonConstrainPhase}];
	{pcor, geo, fixb, fshift} = OptionValue[{DixonPhaseCorrection, DixonGeometry, DixonFixBonds, DixonFatShift}];

	(*define filter for input and output*)
	filtFunc = Switch[filtType, "Median", MedFilter, "Laplacian", LapFilter][#, filtSize]&;

	(*Get the T1 correction Factor*)
	t1c = If[corT1 === False, 1,
		{tr, fa} = corT1;
		{t1f, t1m} = {400, 1400};
		sw = (1. - Exp[-tr/t1m] Cos[fa Degree])/((1. - Exp[-tr/t1m]) Sin[fa Degree]);
		sf = (1. - Exp[-tr/t1f] Cos[fa Degree])/((1. - Exp[-tr/t1f]) Sin[fa Degree]);
		sw / sf
	];

	(*Hz per ppm, metabolite frequencies and amplitudes*)
	ppmHz = GyromagneticRatio[nuc] prec fieldStr;
	freqs = ppmHz freqs;
	{amps, mout} = GenerateAmps[ampMod];
	sig = If[fixT2, -1000. / relax, 0.] + 2 Pi freqs I;

	If[Length[amps]=!=Length[freqs],
		sig = Join[{sig[[1]]}, ConstantArray[sig[[2]], Length[amps] - 1]];
		freqs = Join[{freqs[[1]]}, ConstantArray[freqs[[2]], Length[amps] - 1]];
	];

	(*define the water fat matrix, for real (constrained) or complex amplitudes*)
	matAc = DixonAmpMatrix[amps, sig, echo, False];
	matA = If[con, DixonAmpMatrix[amps, sig, echo, True], matAc];
	matAi = PseudoInverse@matA;
	n = Length@matAi;

	(*figure out which phases to fit and identify location of initial phase*)
	sel = Boole[sel];
	ipi = Total[sel[[;;4]]];
	sel = Flatten[Position[sel, 1]];

	(*with complex amplitudes the initial phase is derived after the fit*)
	fitSel = If[con, sel, DeleteCases[sel, 4]];

	(* define the timing for the selected phases  {r2, b0, bp, init, bpt}, for the fit and the final output *)
	ne = Length[echo];
	vp = (-1)^Range[ne];
	v1 = ConstantArray[1, ne];
	vec = {-echo, 2 Pi echo, 2 Pi  vp, 2 Pi v1, 2 Pi vp echo};
	matC = N@Transpose[{1, I, I, I, I} vec][[All, sel]];

	(*the echo phase correction needs 2 echoes more than the fitted echo time terms, else it is skipped*)
	If[!MemberQ[{True, False, 1, 2, 3}, pcor], Message[DixonReconstruct::opt, 
		DixonPhaseCorrection, pcor]];
	pord = Switch[pcor, True, 2, 1 | 2 | 3, pcor, _, 0];
	pcor = pord > 0;
	xm = Transpose[vec[[Union[{4}, Intersection[sel, {2, 3, 5}]]]]];
	nt = Length[First@xm] + 2;
	extra = <||>;
	If[pcor && ne < nt,
		Message[DixonReconstruct::pcor, ne, nt];
		pcor = False;
		extra = <|"PhaseCorrectionInfo" -> <|"Corrected" -> False, "Reason" -> "too few echoes"|>|>;
	];

	(*the fat frequency shift is skipped with too few echoes*)
	fshift = TrueQ[fshift];
	If[fshift && ne < 6,
		Message[DixonReconstruct::shift, ne];
		fshift = False;
	];

	(*check if the fat model fits only the double bond and get the fat fraction of the reference voxels*)
	bond = Length[mout[[2]]] === 1 && SymbolName[First@mout[[2]]] === "db";
	If[fixb === True, fixb = {0.85, {0.2, 0.4}}];
	refFF = If[fixb === False, 0.85, First@fixb];


	(*---- start with actual input data ----*)

	(*create data for fit*)
	If[mon, PrintTemporary["Prepairing data and field maps"]];
	complex = ToPackedArray[N@Chop@real] + ToPackedArray[N@Chop@imag] I;
	If[ArrayDepth[complex] === 4, complex = Transpose[complex]];
	mask = Closing[UnitStep[Abs[First@complex] - thresh], 1] Unitize[Total[Abs[complex]]];
	max = 2 Max[Abs[complex]];
	(*no signal gives a zero output*)
	If[max == 0,
		Message[DixonReconstruct::empty];
		max = 1.
	];
	scale = 1000. / max;
	zero = 0. Re[First@complex];

	(*define data and complex field map and background phase for fitting*)
	complex = RotateDimensionsLeft@MaskData[complex, mask];
	r2 = If[t2i === 0, 0, DivideNoZero[1., Clip[t2i, {0., 0.25}, {0., 0.25}]]];
	phi = {r2, b0i, phbi, ph0i, 0};

	If[!fitphase,
		phi = If[# === 0||# === zero, zero, mask If[filti, filtFunc[#], #]]& /@ phi;
		,
		masks = DilateMask[mask, -4];
		(*all five start maps, r2 and b0 are smoothed and the phases are fitted*)
		phi = Table[ph = phi[[i]];
				If[ph === 0||ph === zero, zero,
					If[filti, If[i <= 2, filtFunc[ph], FitGradientMap[{ph, masks}, 3, 50]], ph]
				]
			, {i, 5}];
	];
	phi = RotateDimensionsLeft@phi;


	(*---- the actual fitting ----*)

	(*perform the dixon reconstruction*)
	If[mon, PrintTemporary["Performing dixon iDEAL reconstruction"]];

	(*with real amplitudes, start values from a fit with complex amplitudes*)
	If[con,
		result = DixonFit[complex, phi, mask, vec, matAc, DeleteCases[sel, 4], 
			{eta, maxItt}, {zero, 0, 0., False}, par];
		phi = RotateDimensionsRight[phi];
		phi[[DeleteCases[sel, 4]]] = result[[Length[matAc[[1]]] + 3 ;; -2]];
		phi[[4]] = TotalPhase[result, Length[matAc[[1]]]];
		phi = RotateDimensionsLeft[phi];
	];

	(*the fat frequency shift in Hz*)
	shift = zero;

	(*the actual fit, a short fit first with the echo phase correction or the fat shift*)
	short = pcor || fshift;
	result = DixonFit[complex, phi, mask, vec, matA, fitSel, 
		{eta, If[short, 3, maxItt]}, {shift, 0, 0., con}, par];

	If[short,
		(*continue from the short fit maps*)
		phi = RotateDimensionsRight[phi];
		phi[[fitSel]] = result[[n + 3 ;; -2]];
		phi = RotateDimensionsLeft[phi];

		(*water fat signals of the short fit*)
		signal = DixonSignalPD[DixonComplexSignal[result[[1 ;; n]], con], amps, mout];
		ff = DixonFatFraction[signal];

		(*fix the double bond to the reference value for the shift fit if it is part of the fat model*)
		matS = matA;
		If[fshift && bond,
			dbRef = First@DixonReferenceBond[signal, ff, mask, refFF];
			matS = DixonAmpMatrix[{amps[[1]], amps[[2]] + dbRef amps[[3]]}, sig[[1 ;; 2]], echo, con];
		];
		nS = Length[First@matS];

		(*three passes if both corrections are used, always starting from the uncorrected data*)
		nPass = If[pcor && fshift, 3, 1];
		raw = complex;

		Do[
			(*optional echo phase correction, estimated with the last fat fraction, B0 and shift and removed from the data*)
			If[pcor,
				If[mon, PrintTemporary["Estimating and removing the unmodelled echo phase"]];
				b0 = If[MemberQ[fitSel, 2], result[[Position[fitSel, 2][[1, 1]] - Length[fitSel] - 2]], zero];
				fat = If[StringQ[ampMod], GenerateAmps["Fixed"][[1, 2]], amps[[2]]];
				{pmap, pinfo} = DixonPhaseMap[raw, {echo, xm}, {fat, sig}, {ff, b0, shift, mask}, {geo, pord}];
				complex = raw Exp[-I pmap];
				extra = <|"PhaseCorrectionInfo" -> pinfo|>;
				If[pinfo["Corrected"], extra = <|"PhaseCorrection" -> Transpose[RotateDimensionsRight[pmap]], extra|>];
			];

			(*optional fat frequency shift*)
			If[fshift,
				If[mon, PrintTemporary["Fitting and smoothing the fat frequency shift"]];
				(*fit the shift per voxel, limited to 0.5 ppm*)
				result = DixonFit[complex, phi, mask, vec, matS, fitSel, 
					{eta, maxItt}, {shift, 2, 0.5 Abs[ppmHz], con}, par];

				(*water fat signals of the shift fit*)
				signal = DixonComplexSignal[result[[1 ;; nS]], con];
				If[bond, signal = Append[signal, dbRef signal[[2]]]];
				signal = DixonSignalPD[signal, amps, mout];
				ff = DixonFatFraction[signal];

				(*smooth the shift*)
				shift = ppmHz DixonSmoothShift[Last[result] / ppmHz, ff, Abs[signal[[1]] + signal[[2]]], mask];
				extra = Join[extra, <|"FatShift" -> shift / ppmHz|>];
			];

			(*one pass is enough if no echo phase could be estimated*)
			If[pcor && !pinfo["Corrected"], Break[]];
		, {pass, nPass}];(*close loop over passes*)

		(*the full fit with the corrections*)
		result = DixonFit[complex, phi, mask, vec, matA, fitSel, 
			{eta, maxItt}, {shift, Boole[fshift], 0., con}, par];
	];

	(*get the residuals and iterations and phases*)
	{res, itt} = result[[n+1 ;; n+2]];
	itt = Round@itt;
	phi = result[[n+3 ;; -2]];

	(*with complex amplitudes the initial phase is the phase of the total signal*)
	If[!con && MemberQ[sel, 4], phi = Insert[phi, TotalPhase[result, n], ipi]];

	(*constrain R2*)
	If[First[sel]===1, phi[[1]] = mask (-(Ramp[-(Ramp[phi[[1]] - 1] + 1) + 200] - 200))];

	(*smooth the output field maps if needed*)
	If[filto,
		If[mon, PrintTemporary["Filtering field estimation"]];
		phi = If[!fitphase,
			filtFunc /@ phi,
			Table[
				If[sel[[i]] <= 2, filtFunc[phi[[i]]], FitGradientMap[{phi[[i]], masks}, 3, 50]]
			, {i, Range@Length@sel}]
		];
	];
	phi = mask RotateDimensionsLeft[phi];

	(*recalculate the signals and redefine the residuals and phases*)
	If[mon, PrintTemporary["Recalculating signal fractions"]];
	result = RotateDimensionsRight@ToPackedArray@N@Chop@DixonFitFC[complex, phi, mask, shift, 
		matC, matA, matAi, DixonShiftMatrix[matA, con], 2 Pi Join[echo, echo], Boole[fshift]];

	(*get the residuals and phases*)
	phi = RotateDimensionsRight[phi];
	res = Abs[result[[-1]]];

	(*residuals in the same scale as the signals*)
	res = scale Clip[ToPackedArray@N@Chop[res], {0., max}];

	(*Fitted signals, make complex if not phase constrained*)
	signal = DixonComplexSignal[scale Clip[result[[1;;n]], {-max, max}], con];

	(*optional fixed double bond in low fat voxels*)
	If[fixb =!= False,
		If[bond,
			If[mon, PrintTemporary["Fixing the double bond in low fat voxels"]];
			{signal, res, dbFit, binfo} = DixonFixBond[
				{signal, res},
				{complex, RotateDimensionsLeft[phi], shift, mask},
				{echo, sig, amps, mout},
				{matC, con, fshift, scale, max},
				fixb
			];
			extra = Join[extra, <|"BondFit" -> dbFit, "BondFitInfo" -> binfo|>];
			,
			Message[DixonReconstruct::bond];
		]
	];


	(*---- All the bookkeeping for the outputs ----*)

	(*create the output*)
	If[mon, PrintTemporary["Generating all the needed outputs"]];

	(*in\out phase data*)
	iop = {0, 0.5} / Abs[Total[Flatten[(amps[[2 ;;]]^2) freqs[[2 ;;]]]] / Total[Flatten[amps[[2 ;;]]]^2]];
	matA = DixonAmpComplex[amps, sig, iop];
	iop = ToPackedArray@N@Chop@RotateDimensionsRight[InOutPhase[RotateDimensionsLeft[signal], matA]];
	iop = Transpose[NormalizeData[Transpose[iop]]];

	(*correct the signals if a fat model is used to get cl db idb*)
	signal = DixonSignalPD[signal, amps, mout];

	(*fraction and residuals*)
	fraction = DixonToPercent[t1c signal[[1]], signal[[2]], clipFr];

	(*convert R2 to T2 and split phase and relaxsivity*)
	phi = If[MemberQ[sel, 1], {Rest@phi, {DivideNoZero[1, First@phi], First@phi}}, phi];

	(*give the output, with the correction maps if any*)
	If[extra === <||>,
		{fraction, signal, iop, phi, itt, res},
		{fraction, signal, iop, phi, itt, res, extra}
	]
]


(* ::Subsubsection::Closed:: *)
(*DixonSignalPD*)


(*complex signals from the real fit vector and proton density from the fat model, extra signals as ratio to fat*)
DixonComplexSignal[rho_, con_] := If[con, rho, rho[[1 ;; Length[rho]/2]] + I rho[[Length[rho]/2 + 1 ;;]]]


DixonFatFraction[pd_] := Last@DixonToPercent[pd[[1]], pd[[2]], False]


DixonSignalPD[signal_, amps_, mout_] := Block[{sigo, ls, fF},
	sigo = signal;
	If[mout[[2]] =!= None,
		ls = Range[3, Length@sigo];
		fF = Abs@sigo[[2]];
		sigo[[ls]] = Clip[DivideNoZero[Abs@sigo[[#]], fF] &/@ ls, {0, 30}, {0, 0}];
		(*convert water and fat to proton density*)
		sigo[[1;;2]] = {amps[[1, 1]], mout[[1]] /. Thread[mout[[2]] -> sigo[[ls]]]} sigo[[1;;2]];
	];
	sigo
]


(* ::Subsubsection::Closed:: *)
(*DixonPhaseMap*)


DixonPhaseMap[complex_, {echo_, xm_}, {fat_, sig_}, {ff_, b0_, shift_, mask_}, {geo_, ord_}] := Block[{
		ne, proj, body, pos, fp, mod, dat, res, sel, frac, wgt, dim, typ, coef, all, pmap
	},
	(*unmodelled echo phase errors 10.1002/mrm.23044, 10.1002/mrm.26485, 10.1002/jmri.22111 and 10.1002/mrm.24657*)
	(*smooth eddy current fields of the gradient system 10.3389/fphy.2023.1124980 and 10.1002/mrm.27557*)
	(*projection off the echo time model of the fitted phases and the offset*)
	ne = Length[echo];
	proj = IdentityMatrix[ne] - xm . PseudoInverse[xm];

	(*low fat voxels with enough signal, at least 240*)
	body = DixonSignalMask[Abs[complex[[All, All, All, 1]]], mask];
	pos = Position[body UnitStep[0.3 - ff] UnitStep[ff + 0.1], 1];
	If[Length[pos] < 240,
		Return[{0., <|"Corrected" -> False, "Reason" -> "too few low fat voxels", "Voxels" -> Length[pos]|>}, Block]
	];

	(*water fat signal of the fat fraction, the fat with its frequency shift*)
	fp = Extract[ff, pos];
	mod = DixonAmpComplex[{{1.}, fat / Total[fat]}, sig[[1 ;; 2]], echo];
	mod = Outer[Times, 1. - fp, mod[[All, 1]]] + Outer[Times, fp, mod[[All, 2]]] Exp[2 Pi I Outer[Times, Extract[shift, pos], echo]];

	(*unwrapped echo phase without B0 and the water fat signal, then without the echo time model*)
	dat = Extract[complex, pos] Exp[-2 Pi I Outer[Times, Extract[b0, pos], echo]] Conjugate[mod];
	res = Accumulate /@ (Prepend[#, 0.] & /@ Arg[Rest /@ dat Conjugate[Most /@ dat]]);
	res = res . proj;

	(*keep the voxels that fit the model, misfit phase below 0.1 rad*)
	sel = Flatten[Position[UnitStep[0.1 - Sqrt[Total[res^2, {2}] / (ne - Length[First@xm])]], 1]];
	{pos, dat, res} = #[[sel]]& /@ {pos, dat, res};

	(*skip if these voxels are less than 5% of the body*)
	frac = N[Length[pos] / Total[body, -1]];
	If[Length[pos] < 240 || frac < 0.05,
		Return[{0., <|
			"Corrected" -> False,
			"Reason" -> "too little lean muscle, " <> ToString[Round[100 frac]] <> "% of the body",
			"Voxels" -> Length[pos],
			"BodyFraction" -> frac
		|>}, Block]
	];

	(*voxel weights from the mean signal power*)
	wgt = Mean /@ (Abs[dat]^2);
	wgt = Sqrt[wgt / Mean[wgt]];

	(*one polynomial field of order ord over the mask, a weighted least squares fit per echo*)
	dim = Dimensions[mask];
	coef = LeastSquares[wgt DixonSpatialBasis[pos, dim, geo, ord], wgt res];

	(*the field on all mask voxels, filled by linear index*)
	all = SparseArray[Unitize[mask]]["NonzeroPositions"];
	pmap = ConstantArray[0., {Times @@ dim, ne}];
	pmap[[(all - 1) . {dim[[2]] dim[[3]], dim[[3]], 1} + 1]] = DixonSpatialBasis[all, dim, geo, ord] . coef;

	(*map as {z, y, x, echo} and the fit settings*)
	typ = DixonGeometryType[geo];
	{ArrayReshape[pmap, Append[dim, ne]], <|
		"Corrected" -> True,
		"Voxels" -> Length[pos],
		"BodyFraction" -> frac,
		"Weights" -> "mean signal power",
		"Coordinates" -> typ,
		"Order" -> ord,
		"Basis" -> Take[{"1", "x", "y", "z", "x2", "y2", "z2", "xy", "xz", "yz",
			"x3", "y3", "z3", "x2y", "x2z", "xy2", "y2z", "xz2", "yz2", "xyz"}, {4, 10, 20}[[ord]]],
		"Coefficients" -> coef,
		"Units" -> "rad per echo, coordinates in " <> Switch[typ,
			"Scanner", "100 mm, left-right and anterior-posterior from the isocentre, feet-head from the stack centre",
			"Millimeter", "100 mm from the image centre",
			"Voxel", "100 voxels from the image centre"
		]
	|>}
]


(*coordinate type of the DixonGeometry value*)
DixonGeometryType[geo_] := Which[
	MatrixQ[geo, NumericQ] && Dimensions[geo] === {4, 4}, "Scanner",
	VectorQ[geo, NumericQ] && Length[geo] === 3, "Millimeter",
	True, "Voxel"
]


DixonSpatialBasis[pts_, dim_, geo_, ord_] := Block[{cen, g, x, y, z, bas},
	(*positions from the image centre as {z, y, x} rows*)
	cen = (dim + 1) / 2.;
	g = Transpose[N[pts]] - cen;

	(*scanner {x, y, z} with feet-head from the stack centre, else image {x, y, z} in mm or voxels, in units of 100*)
	{x, y, z} = Switch[DixonGeometryType[geo],
		"Scanner", geo[[1 ;; 3, 1 ;; 3]] . g + Append[geo[[1 ;; 2]] . Append[cen, 1.], 0.],
		"Millimeter", Reverse[geo g],
		"Voxel", Reverse[g]
	] / 100.;
	
	(*polynomial basis {n, 4 | 10 | 20} of the voxel positions {z, y, x} up to order ord*)
	bas = {1. + 0. x, x, y, z};
	If[ord > 1, bas = Join[bas, {x^2, y^2, z^2, x y, x z, y z}]];
	If[ord > 2, bas = Join[bas, {x^3, y^3, z^3, x^2 y, x^2 z, x y^2, y^2 z, x z^2, y z^2, x y z}]];
	Transpose[bas]
]


(* ::Subsubsection::Closed:: *)
(*DixonFixBond*)


DixonFixBond[{signal_, res_}, {complex_, phi_, shift_, mask_}, {echo_, sig_, amps_, mout_}, {matC_, con_, fshift_, scale_, max_},
	{refFF_, {lo_, hi_}}] := Block[{
		pd, ff, dbFit, nRef, dbRef, matF, fixd, nF, sigF, resF, wgt
	},
	(*double bond mapping 10.1016/j.mri.2011.07.004 and 10.1002/mrm.24196, fat model variation 10.1002/nbm.5217*)
	(*fat fraction and free double bond of the fit*)
	pd = DixonSignalPD[signal, amps, mout];
	ff = DixonFatFraction[pd];
	dbFit = pd[[3]];

	(*reference double bond from the high fat voxels*)
	{dbRef, nRef} = DixonReferenceBond[pd, ff, mask, refFF];

	(*amplitude refit with the fixed double bond, in the same scaling as the fitted model*)
	matF = DixonAmpMatrix[{amps[[1]], amps[[2]] + dbRef amps[[3]]}, sig[[1 ;; 2]], echo, con];
	fixd = RotateDimensionsRight@ToPackedArray@N@Chop@DixonFitFC[complex, phi, mask, shift, 
		matC, matF, PseudoInverse[matF], DixonShiftMatrix[matF, con], 2 Pi Join[echo, echo], Boole[fshift]];
	nF = Length[First@matF];
	sigF = DixonComplexSignal[scale Clip[fixd[[1 ;; nF]], {-max, max}], con];
	sigF = Append[sigF, dbRef sigF[[2]]];
	resF = scale Clip[Abs[fixd[[-1]]], {0., max}];

	(*fixed below lo, fitted above hi and blended in between*)
	wgt = If[hi > lo,
		Clip[(ff - lo)/(hi - lo), {0., 1.}],
		UnitStep[ff - lo]
	];
	{
		MapThread[wgt #1 + (1 - wgt) #2 &, {signal, sigF}],
		wgt res + (1 - wgt) resF,
		dbFit,
		<|
			"ReferenceDB" -> dbRef,
			"ReferenceVoxels" -> nRef,
			"ReferenceSource" -> If[nRef < 100, "Fixed model", "Data"],
			"ReferenceFraction" -> refFF,
			"BlendFractions" -> {lo, hi}
		|>
	}
]


DixonReferenceBond[pd_, ff_, mask_, refFF_] := Block[{vals, nRef},
	(*median double bond of the high fat voxels with enough signal, the "Fixed" model value if there are too few*)
	vals = Pick[Flatten[pd[[3]]], Flatten[DixonSignalMask[Abs[pd[[1]] + pd[[2]]], mask] UnitStep[ff - refFF]], 1];
	nRef = Length[vals];
	{If[nRef < 100, 2.62, Median[vals]], nRef}
]


(* ::Subsubsection::Closed:: *)
(*DixonFatShift*)


DixonShiftMatrix[matA_, con_] := Block[{ne, nCol, matF},
	(*split in the water part, the fat part and the fat part times I*)
	ne = Length[matA] / 2;
	nCol = Length[First@matA];
	matF = N[matA];
	matF[[All, If[con, {1}, {1, nCol/2 + 1}]]] = 0.;
	ToPackedArray@N@{matA - matF, matF, Join[-matF[[ne + 1 ;;]], matF[[;; ne]]]}
]


DixonShiftFat = Function[{shiftMat, shiftAng}, Cos[shiftAng] shiftMat[[2]] + Sin[shiftAng] shiftMat[[3]]];


DixonSmoothShift[shift_, ff_, mag_, mask_] := Block[{
		msk, pos, num, frac, ref, wgt, dim, ind, pairs, from, to, lap, mat, sol, out
	},
	msk = Flatten[Unitize[mask]];
	num = Total[msk];
	If[num === 0, Return[0. shift, Block]];
	pos = Pick[Range[Length[msk]], msk, 1];

	(*weights, highest for voxels with both water and fat, none for voxels at the fit limit*)
	frac = Clip[Flatten[ff][[pos]], {0., 1.}];
	ref = Flatten[mag][[pos]];
	wgt = (frac (1. - frac))^2 Clip[ref / Median[ref], {0., 2.}]^2 UnitStep[0.45 - Abs[Flatten[shift][[pos]]]];

	(*pairs of in-plane neighbours within the mask*)
	dim = Take[Dimensions[mask], -2];
	ind = ArrayReshape[msk Accumulate[msk], Prepend[dim, Length[msk] / (Times @@ dim)]];
	pairs = Join[
		{Flatten[ind[[All, ;; -2]]], Flatten[ind[[All, 2 ;;]]]},
		{Flatten[ind[[All, All, ;; -2]]], Flatten[ind[[All, All, 2 ;;]]]}
	, 2];
	{from, to} = Pick[#, Unitize[Times @@ pairs], 1] & /@ pairs;

	(*weighted least squares with a penalty on differences between neighbours, goes to zero without any weight*)
	lap = SparseArray[Transpose[{Join[from, to], Join[to, from]}] -> ConstantArray[-1., 2 Length[from]], {num, num}];
	mat = 0.01 lap + SparseArray[Band[{1, 1}] -> wgt + 0.00001 - 0.01 Total[lap, {2}], {num, num}];
	sol = LinearSolve[mat, wgt Flatten[shift][[pos]], Method -> {"Krylov", "Method" -> "ConjugateGradient", 
		"Preconditioner" -> "ILU0", "Tolerance" -> 1.*^-5, "MaxIterations" -> 3000}];

	(*put the voxels back in the map*)
	out = 0. msk;
	out[[pos]] = sol;
	ToPackedArray@N@ArrayReshape[out, Dimensions[mask]]
]


(* ::Subsubsection::Closed:: *)
(*DixonAmpMatrix*)


(*water fat matrix in real block form, complex amplitudes or real (constrained) amplitudes*)
DixonAmpMatrix[amps_, sig_, echo_, con_] := Block[{mat},
	mat = DixonAmpComplex[amps, sig, echo];
	If[con,
		Join[Re@mat, Im@mat],
		Join[Join[Re@mat, Im@mat], Join[-Im@mat, Re@mat], 2]
	]
]


(*complex water fat matrix {echo, species}*)
DixonAmpComplex[amps_, sig_, echo_] := (Total /@ (amps Exp[sig #])) & /@ echo


(*voxels in the mask with a signal above 10% of the 98% quantile*)
DixonSignalMask[mag_, mask_] := Block[{magN, msk, vals},
	(*a non numeric voxel counts as no signal, a packed array has none*)
	magN = If[Developer`PackedArrayQ[mag], mag, Replace[mag, Except[_?NumericQ] -> 0., {ArrayDepth[mag]}]];
	msk = Unitize[mask];
	vals = Pick[Flatten[magN], Flatten[msk], 1];
	If[Total[msk, -1] === 0,
		msk,
		msk UnitStep[magN - 0.1 Quantile[vals, 0.98]]
	]
]


(* ::Subsubsection::Closed:: *)
(*DixonFit*)


(*iDEAL fit for amplitude matrix matA and the selected phases s, output is parameters first and the fat shift last*)
DixonFit[complex_, phi_, mask_, vec_, matA_, s_, {eta_, maxItt_}, {shift_, mode_, lim_, con_}, par_] := Block[{matC, mat, matAi, matS, angS},
	matC = N@Transpose[{1, I, I, I, I} vec][[All, s]];
	mat = N@Transpose[Join[{1, -1, -1, -1, -1} vec, vec, 2]][[All, s]];
	matAi = PseudoInverse@matA;
	matS = DixonShiftMatrix[matA, con];
	angS = N@Join[vec[[2]], vec[[2]]];

	RotateDimensionsRight@ToPackedArray@N@Chop@If[par,
		DistributeDefinitions[DixonFitC, matC, mat, matAi, matS, angS];
		ParallelMap[DixonFitC[#[[1]], #[[2]], #[[3]], #[[4]], matC, matA, matAi, mat, matS, angS, eta, lim, maxItt, mode, s]&, 
			Transpose[{complex, phi, mask, shift}]],
		DixonFitC[complex, phi, mask, shift, matC, matA, matAi, mat, matS, angS, eta, lim, maxItt, mode, s]
	]
]


TotalPhase[result_, n_] := Arg[Total[result[[1 ;; 2]] + I result[[n/2 + 1 ;; n/2 + 2]]]] / (2 Pi)


(* ::Subsubsection::Closed:: *)
(*InOutPhase*)


InOutPhase = Compile[{{sig, _Complex, 1}, {matA, _Complex, 2}},
	Abs[matA . sig]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*DixonFit*)


DixonFitC = Compile[{
		{ydat, _Complex, 1}, {phi, _Real, 1}, {mask, _Real, 0}, {shift, _Real, 0},
		{matC, _Complex, 2}, {matA, _Real, 2}, {matAi, _Real, 2}, {mat, _Real, 2}, {matS, _Real, 3}, {angS, _Real, 1},
		{eta, _Real, 0}, {lim, _Real, 0}, {maxItt, _Integer, 0}, {mode, _Integer, 0}, {sel, _Integer, 1}
	}, Block[{i, continue, phiEst, dPhi, sig, rho, sol, res, solR, mB, w, rms, l, sftEst, dSol, matF, matV, solF, nSel},

	(*initialize variables such that compile does not complain, all real valued*)
	l = Length[ydat];
	phiEst = phi[[sel]];
	dPhi = 0. phiEst;
	rho = 0. matA[[1]];
	res = Re[0. Join[ydat, ydat]];
	w = {1, 1, 100, 100, 100}[[sel]];
	rms = 0.;
	sftEst = shift;
	matF = matA;
	matV = matA;
	nSel = Length[sel];
	i = 0;
	continue = True;

	(*The IDEAL algorhithm, itterative linear fitting, skip if in background mask*)
	If[mask > 0, 
		While[continue,	i++;
			(*define complex field map P(-phi) or (E D)^-1 and phase demodulate signal*)
			sig = Exp[-matC . phiEst] ydat;
			sig = Chop[Re[Join[Re@sig, Im@sig]]];

			(*perform A.2 form 10.1002/jmri.21090, the water fat fraction, force Re valued results*)
			(*with a fat frequency shift the fat columns are rotated per voxel, mode 1 is a fixed and 2 a fitted shift*)
			If[mode > 0,
				matF = DixonShiftFat[matS, angS sftEst];
				matV = matS[[1]] + matF;
				rho = CholeskySolve[Re[sig], matV, 1. + 0. Re[sig]];
				,
				rho = Re[matAi . sig];
			];

			(*A.rho is needed for Matrix B eq A.4 and eq A.5, calculat the fitted demodulated signal*)
			sol = Re[matV . rho];
			res = Re[sig - sol];

			(*Define the matrix B including bipolar 10.1002/mrm.24657 and initial phase 10.1016/J.MRI.2010.08.011*)
			(*Obtain the error terms eq A.5 by a least squares solve of B, again force results to be Re*)
			solR = Join[sol[[l + 1 ;; -1]], sol[[1 ;; l]]];
			mB = Re@Join[mat Transpose[{sol, solR, solR, solR, solR}[[sel]]], matV, 2];
			(*error term of the shift, only the fat signal*)
			If[mode > 1,
				solF = matF . rho;
				mB = Join[mB, Transpose[{angS Join[-solF[[l + 1 ;; -1]], solF[[1 ;; l]]]}], 2];
			];
			dSol = CholeskySolve[res, mB, 1. + 0. res];
			dPhi = dSol[[;; nSel]];

			(*check for continue, only then update the field map so the output rho and res belong to phiEst*)
			continue = ! ((Total[w Abs[dPhi]] < eta) || i >= maxItt);
			If[continue,
				phiEst += dPhi;
				If[mode > 1, sftEst = Min[Max[sftEst + dSol[[-1]], -lim], lim]];
			];
		];
		rms = Sqrt[Mean[Abs[res[[1 ;; l]] + res[[l + 1 ;; -1]] I]^2]];
	];

	(*output*)
	Re[Join[rho, {rms, i}, phiEst, {sftEst}]]

], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}, 
	CompilationOptions -> {"InlineExternalDefinitions" -> True}]


(* ::Subsubsection::Closed:: *)
(*DixonFitF*)


DixonFitFC = Compile[{
		{ydat, _Complex, 1}, {phi, _Real, 1}, {mask, _Real, 0}, {shift, _Real, 0},
		{matC, _Complex, 2}, {matA, _Real, 2}, {matAi, _Real, 2}, {matS, _Real, 3}, {angS, _Real, 1}, {mode, _Integer, 0}
	}, Block[{sig, rho, res, rms, l, matV},

		(*initialize variables such that compile does not complain*)
		l = Length[ydat];
		rho = 0. matA[[1]];
		rms = 0.;

		(*skip if in background mask*)
		If[mask > 0,
			(*demodulate signal and find water fat fraction*)
			sig = Exp[-matC . phi] ydat;
			sig = Re[Join[Re@sig, Im@sig]];
			matV = matA;
			(*with a fat frequency shift the fat columns are rotated per voxel*)
			If[mode > 0,
				matV = matS[[1]] + DixonShiftFat[matS, angS shift];
				rho = CholeskySolve[Re[sig], matV, 1. + 0. Re[sig]];
				,
				rho = Re[matAi . sig];
			];

			(*calculate the residuals*)
			res = Re[sig - (matV . rho)];
			rms = Sqrt[Mean[Abs[res[[1 ;; l]] + res[[l + 1 ;; -1]] I]^2]];
		];

		(*output*)
		Join[rho, {rms}]
	]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}, 
	CompilationOptions -> {"InlineExternalDefinitions" -> True}]


(* ::Subsection::Closed:: *)
(*GenerateAmps*)


GenerateAmps[ampi_] := Block[{mout, modC, mod, amp, amps, cl, db, idb},
	With[{
		modApply = Expand[#1 /. Thread[{cl, db, idb} -> #2]] &,
		modPar = Switch[#, cl, {1, 0, 0}, db, {0, 1, 0}, idb, {0, 0, 1}] &
	},

	(*general model definition*)
	mod = Expand[{9, 6 (cl - 4) - 8 db + 2 idb, 6, 4 (db - idb), 6, 2 idb, 2, 2, 1, 2 db}];
	mout = modC = None;

	(*convert string in predifined models*)
	amp = If[StringQ[ampi], Switch[ampi,
		"Full", {cl, db, idb},

		(*models based on  https://doi.org/10.1002/mrm.28300, trinh et al.*)	
		"Fixed", {17.31, 2.62, 0.46},
		"FitCL", {cl, 2.62, 0.46},
		"FitDB", {17.31, db, 0.46},
		"FitIDB", {17.31, 2.62, idb},
		"CallCL", {cl, -30.31 + 1.9 cl, -13.64 + 0.81 cl},
		"CallDB", {16.29 + 0.39 db, db, -0.73 + 0.45 db},
		"CallIDB", {17.06 + 0.56 idb, 1.93 + 1.52 idb, idb},
		_, {17.5, 3.0, 0.65}
	], ampi];

	(*Either model based or traditional PD*)
	amps = If[StringQ[ampi],
		(*use the model but with specified {cl, ndb, nmidb}*)
		modC = modApply[mod, amp];
		mout = Sort[DeleteDuplicates[Flatten[Variables /@ modC]]];
		amp = modApply[modC, {0, 0, 0}];
		Join[{{Round[100/(Length[mout]+1)]}, amp}, (modApply[modC, modPar[#]] - amp) & /@ mout]
		,
		(*use the given amplitudes*)
		#/Total[#] & /@ amp
	];

	(*give the output*)
	{amps, {Expand[Total[modC]], mout}}
]]


(* ::Subsection::Closed:: *)
(*DixonToPercent*)


SyntaxInformation[DixonToPercent] = {"ArgumentsPattern" -> {_, _, _.}};

DixonToPercent[water_, fat_]:=DixonToPercent[water, fat, True]

DixonToPercent[water_, fat_, clip_?BooleanQ] := Block[{
		atot, fatMap, waterMap, fMask, wMask, tMask
	},

	(*define water and fat fraction maps*)
	atot = Abs[water + fat];
	waterMap = ToPackedArray@N@Chop[DivideNoZero[Abs[water], atot]];
	fatMap = ToPackedArray@N@Chop[DivideNoZero[Abs[fat], atot]];

	(*find where water > fat*)
	wMask = Mask[waterMap, .5, MaskSmoothing->False];
	fMask = (1 - wMask) Mask[fatMap, .5, MaskSmoothing->False];
	tMask= wMask + fMask;

	(*magnitude discrimination noise bias correction doi:10.1002/mrm.21301*)
	(*small component is derived from the dominant one, noise can make it slightly negative*)
	waterMap = wMask waterMap + fMask (1 - fatMap);
	fatMap = tMask - waterMap;

	(*clip to the physical range or keep small negative values*)
	If[clip,
		Clip[{waterMap, fatMap}, {0, 1}],
		Clip[{waterMap, fatMap}, {-0.1, 1.1}, {-0.1, 1.1}]
	]
]


(* ::Subsection::Closed:: *)
(*DixonPrecessionCheck*)


Options[DixonPrecessionCheck] = {
	DixonPrecessions -> 1,
	DixonFieldStrength -> 3,
	DixonNucleus -> "1H",
	DixonFrequencies -> dixFreq,
	DixonAmplitudes -> dixAmp
};

SyntaxInformation[DixonPrecessionCheck] = {"ArgumentsPattern" -> {_, _, _, _, OptionsPattern[]}};

DixonPrecessionCheck[{real_, imag_}, echos_, ff_, phib_, OptionsPattern[]] := Block[{
		pre, freqs, amps, ne, bip, ffv, idx, thr, sig, ph, mat, proj, res, ratio, result
	},

	(*fat peak frequencies without precession sense, which is tested for both signs*)
	pre = OptionValue[DixonPrecessions];
	freqs = OptionValue[DixonFieldStrength] OptionValue[DixonFrequencies][[2]] GyromagneticRatio[OptionValue[DixonNucleus]];
	amps = #/Total[#] & /@ OptionValue[DixonAmplitudes];
	ne = Length[echos];

	(*fixed random sample of the voxels with the highest fat fraction, fat holds the information on the precession sense*)
	ffv = Flatten[ff];
	idx = Flatten[Position[Unitize[ffv], 1]];
	If[idx === {}, Return[{1., "undecided"}, Block]];
	thr = Quantile[ffv[[idx]], 0.9];
	idx = Pick[idx, UnitStep[ffv[[idx]] - thr], 1];
	idx = BlockRandom[SeedRandom[1]; RandomSample[idx, Min[20000, Length[idx]]]];

	(*signal of the sample per echo {echo, voxel} with the bipolar phase removed*)
	sig = Table[Flatten[real[[All, e]]][[idx]] + I Flatten[imag[[All, e]]][[idx]], {e, ne}];
	ph = If[ArrayQ[phib], Flatten[phib][[idx]], 0. idx];
	bip = (-1)^Range[ne];
	sig = sig Exp[-2 Pi I Outer[Times, bip, ph]];

	(*lowest residual over a b0 and r2 grid of a water fat model with complex amplitudes, for both precession senses*)
	res = Table[
		mat = Transpose[{ConstantArray[1., ne], Total[amps[[2]] Exp[2 Pi I s freqs #]] & /@ echos}];
		proj = IdentityMatrix[ne] - mat . PseudoInverse[mat];
		Total[Min /@ Transpose[Flatten[Table[
			Total[Abs[proj . (Exp[-(2 Pi I b - r) echos] sig)]^2]
		, {b, -800., 800., 10.}, {r, {0., 40., 80.}}], 1]]]
	, {s, {pre, -pre}}];

	(*ratio below 1 means the current sense fits better*)
	ratio = res[[1]] / res[[2]];
	result = Which[ratio < 0.9, "ok", ratio > 1.1, "opposite precession fits better", True, "undecided"];
	If[ratio > 1.1, Message[DixonPrecessionCheck::sign, pre, ratio]];

	{ratio, result}
]


(* ::Subsection::Closed:: *)
(*SimulateDixonSignal*)


Options[SimulateDixonSignal] = {
	DixonNucleus -> "1H", 
	DixonPrecessions -> 1, 
	DixonFieldStrength -> 3, 
	DixonFrequencies -> dixFreq, 
	DixonAmplitudes -> dixAmp
}

SyntaxInformation[SimulateDixonSignal] = {"ArgumentsPattern" -> {_, _, _, _, OptionsPattern[]}};

SimulateDixonSignal[echo_, fr_, b0_, t2_, OptionsPattern[]] := Block[{precession,field,freqs,amps, Amat, phi, sig},
	precession = OptionValue[DixonPrecessions](*-1,1*);
	field = OptionValue[DixonFieldStrength];
	freqs = precession field GyromagneticRatio[OptionValue[DixonNucleus]] OptionValue[DixonFrequencies];
	amps = #/Total[#] & /@ OptionValue[DixonAmplitudes];

	Amat = (Total /@ (amps Exp[freqs (2 Pi I) #])) & /@ echo;
	phi = N@2 Pi b0 I - 1./t2;
	sig = Exp[If[Length[t2] === 2, Transpose[echo # & /@ phi], phi echo]] Amat;

	sig = sig . {fr, 1 - fr};
	{Re[sig], Im[sig]}
]


(* ::Subsection::Closed:: *)
(*FindInPhaseEchos*)


Options[FindInPhaseEchos] = {DixonBipolar -> False}

SyntaxInformation[FindInPhaseEchos] = {"ArgumentsPattern" -> {_, _, OptionsPattern[]}};

FindInPhaseEchos[echos_, iop_, OptionsPattern[]]:=Block[{phase, bip, sel, list},
	phase = Arg@Exp[-I 2 Pi echos/iop];
	phase = Flatten[Table[{
		Abs@Nearest[phase[[{i, j}]], 0, 2],
		Abs[phase[[i]] - phase[[j]]], 
		Abs[i - j],
		Min[echos[[{i, j}]]]
		,{i, j}
	}, {i, 1, Length@echos}, {j, i + 1, Length@echos}], 1];

	bip = OptionValue[DixonBipolar];
	(*step 1 select all echos pairs where first is more inphase then out phase*)
	sel = Select[phase, (#[[1, 1]] < 0.5 Pi && #[[1, 2]] < 0.75 Pi) &];
	(*step 2 select all echo pairs that are less than 0.5 out phase*)
	sel = Select[sel, (#[[2]] < 0.5 Pi) &];
	(*step 3 If bipolar only select pairs with even difference*)
	If[bip, sel = Select[sel, EvenQ[#[[3]]] &]];

	If[sel=!={},
		(*get ranking for each of the values, smallest phase, phase diff, echo diff, first echo*)
		list = Range[Length@sel];
		sel = sel[[Ordering[Total /@ Transpose[(list /. Thread[Ordering[#] -> list]) & /@ Transpose[sel[[All, 1 ;; 4]]]]]]];
		sel[[1, -1]],
		{1,Length@echos}
	]

	(*phase=If[#>0.5 ,#-1,#]&/@FractionalPart[echos/iop];
	ord=Flatten[Position[phase,#]&/@Nearest[phase,0,Length[phase]]];
	Sort[If[OptionValue[DixonBipolar],
		Select[ord,If[OddQ[First@ord],OddQ,EvenQ]][[1;;2]],
	ord[[;;2]]]]*)
]


(* ::Subsection::Closed:: *)
(*Wrap*)


SyntaxInformation[Wrap] = {"ArgumentsPattern" -> {_}};

Wrap[dat_]:= Mod[dat + Pi, 2 Pi] - Pi


(* ::Subsection::Closed:: *)
(*UnwrapList*)


SyntaxInformation[UnwrapList] = {"ArgumentsPattern" -> {_}};

UnwrapList[list_]:=Block[{jumps, lst, diff, out},
	lst = If[Head[First@list] === Complex, Arg@list, list] / Pi;
	diff = Differences[lst];
	jumps = 2 Prepend[Accumulate[(-Sign[diff]) Round[Chop[Abs[diff], 1.25]/2]], 0];
	out = jumps + lst;
	Pi (Round[Subtract[Mean[list],Mean[out]],2] + out)
]


(* ::Subsection:: *)
(*Phase unwrap*)


(* ::Subsubsection::Closed:: *)
(*Unwrap*)


Options[Unwrap]={MonitorUnwrap->False, UnwrapDimension->"2D", UnwrapThresh->0.5};

SyntaxInformation[Unwrap] = {"ArgumentsPattern" -> {_, OptionsPattern[]}};

Unwrap[dat_,OptionsPattern[]]:= Block[{data, undim, out, mon, thresh, len},
	(* Phase unwrapping algorithm based on *)
	(*M.A. Herraez et al 2002 - 2D phase unwrapping using noncontinuous path -  DOI: 10.1364/ao.41.007437*)
	(*H.S. Abdul-Rahman et al 2007 - 3D phase unwrapping using a best-path algorithm - DOI: 10.1364/ao.46.006623*)

	(*get options*)
	undim = OptionValue[UnwrapDimension];
	mon = OptionValue[MonitorUnwrap];
	thresh = Clip[OptionValue[UnwrapThresh],{0.3, 0.9}];

	(*swithc between 2D and 3D methods*)
	Switch[undim,

		(*2D using noncontinuous path*)
		"2D",
		data = ToPackedArray@Wrap[N[dat]];
		Which[
			MatrixQ[data],
			If[mon,PrintTemporary["Unwrapping one image using 2D algorithm."]];
			out = Unwrapi[data, thresh];
			,
			ArrayQ[data,3],
			len = Length[data];
			If[mon, PrintTemporary["Unwrapping ", len," images using 2D algorithm"]];
			out = Map[Unwrapi[#1, thresh]&, data, {ArrayDepth[data]-2}];
			out = UnwrapZi[out, thresh];
		],

		(*3D using noncontinuous path*)
		"3D",
		data = ToPackedArray@ArrayPad[Wrap[N[dat]], 1, 0.];
		If[ArrayQ[data,3],
			If[mon,PrintTemporary["Unwrapping 3D data using 3D algorithm"]];
			out = ArrayPad[Unwrapi[data, thresh],-1];
			,
			Message[Unwrap::data3D,ArrayDepth[data]]
		],

		(*Unknown option*)
		_,
		Message[Unwrap::dim,undim]
	];

	(*center around 0*)
	ToPackedArray@N@out
]


(* ::Subsubsection::Closed:: *)
(*UnwrapSplit*)


Options[UnwrapSplit] = Options[Unwrap]

SyntaxInformation[UnwrapSplit] = {"ArgumentsPattern" -> {_, _, OptionsPattern[]}};

UnwrapSplit[phase_, mag_, opts:OptionsPattern[]] := Block[{cutVal, phaseSplit, B0split},
	cutVal = CutData[mag][[3]];
	phaseSplit = CutData[phase, cutVal][[1 ;; 2]];
	B0split = Unwrap[#, opts] & /@ phaseSplit;
	StichData @@ B0split
]


(* ::Subsubsection::Closed:: *)
(*UnwrapZi*)


UnwrapZi[data_, thresh_]:= Block[{mask,slice,diff,meandiff,steps,off,unwrap,dat,num2,Roundi},
	Roundi = If[Negative[#], 
		num2=#-Ceiling[#]; If[-1<num2<-thresh,Floor[#],Ceiling[#]],
		num2=#-Floor[#]; If[1>num2>thresh,Ceiling[#],Floor[#]]
	]&;

	mask = Unitize[data];
	slice = Round[0.5Length[data]];
	diff = (#[[1]]-#[[2]]&/@ Partition[data/(2Pi),2,1]);

	meandiff = Median[#]&/@ Map[DeleteCases[Flatten[N[#]],0.]&,diff];
	steps = FoldList[Plus,0,Map[Roundi[#]&,meandiff]];
	off = Round[Median[DeleteCases[Flatten[N[data[[slice]]/(2Pi)]],0.]]];

	unwrap = steps-(steps[[slice]]+off);
	dat = (2Pi unwrap+data)mask//N;
	(dat - mask Round[MeanNoZero[Flatten[dat]],2Pi])
]


(* ::Subsubsection::Closed:: *)
(*Unwrapi*)


Unwrapi[dat_, thresh_] := Block[{data, mask, crp, dimi, sorted, groups, groupsize},
	If[MinMax[dat]==={0.,0.},
		dat,

		(*rescale the data to 2Pi = 1, makes it easyer to process, removes needs for 2 PI checks*)
		data = dat / (2. Pi);
		dimi = Dimensions[data];

		(*remove zeros in back ground to reduce datasize in 3D*)
		data = If[ArrayDepth[data] == 3, crp = FindCrop[data]; ApplyCrop[data, crp], data];

		(*make mask to pervent unwrapping in 0 values*)
		mask = Mask[Ceiling[Abs@data], 1, MaskSmoothing ->False];

		(*Get the edges sotrted for reliability and precluster groups*)
		sorted = GetEdgeList[data, True, mask];
		{groups, groupsize} = MakeGroups[data, mask];

		(*make 2D data 3D and define shifts in add*)
		If[ArrayDepth[data] == 2,
			groups = {groups}; data = {data};
			sorted = Transpose[{#[[1]] + 1, 0 #[[1]] + 1, #[[2]], #[[3]]} &[Transpose[sorted]]];
		];

		(*Unwrap the data*)
		data = UnWrapC[sorted, data, groups, groupsize, thresh];

		(*make output in rad*)	
		If[ArrayDepth[dat] == 2, 
			(*output the 2D in rad*)
			2 Pi data[[1]],
			(*align to zero and ouput 3D in rad*)
			data = 2 Pi (data - mask Round[MeanNoZero[Flatten[data]]]);
			ReverseCrop[data, dimi, crp]
		]
	]
]


UnWrapC = Compile[{{sorted, _Integer, 2}, {datai, _Real, 3}, {groupsi, _Integer, 3}, {groupsizei, _Integer, 1}, {thresh,_Real,0}},
	Block[{data, dim, groups, group1, group2, groupsize, groupnr, len, 
		z1, z2, x1, x2, y1, y2, wrap, wrapT, pos, g1, g2, out, adds,add, diff},

		data = datai;
		groups = groupsi;
		groupsize = groupsizei;

		(*initialize parameters*)
		dim = Dimensions[data];
		groupnr = Max[groups];
		adds = {{1, 0, 0}, {0, 0, 1}, {0, 1, 0}};
		len = Length[groupsize];
		z1=x1=y1=z2=x2=y2=group1=group2=g1=g2=0;

		(*loop over all edges*)
		out = Map[(

			(*Get the voxel corrdinates and the neighbour, constrain to dimensions*)
			add = adds[[#[[1]]]];
			z1=#[[2]]; z2 = If[z1==dim[[1]], dim[[1]], z1+add[[1]]];
			x1=#[[3]]; x2 = If[x1==dim[[2]], dim[[2]], x1+add[[2]]];
			y1=#[[4]]; y2 = If[y1==dim[[3]], dim[[3]], y1+add[[3]]];

			(*Get the group numbers*)
			group1 = groups[[z1, x1, y1]];
			group2 = groups[[z2, x2, y2]];

			(*Unwrapping logic*)
			(*0. Only process if both are not in background*)
			If[group1 > 0 && group2 > 0,

				(*1. Only process if both are not in same group or no group*)
				If[group1 != group2 || group1 == group2 == 1,

				(*Determine the wrap of the edge*)
				diff = data[[z1, x1, y1]] - data[[z2, x2, y2]];
				wrap = Sign[diff] Ceiling[Abs[diff] - thresh];
				wrapT = (wrap != 0);

				(*2. both already in a group*)
				If[group1 > 1 && group2 > 1,
					g1 = groupsize[[group1]];
					g2 = groupsize[[group2]];
					If[g1 >= g2,
						(*2A. group 1 is larger, add group 2 to group 1*)
						pos = BitXor[1, Unitize[groups - group2]];
						groups += ((group1 - group2) pos);
						groupsize[[group1]] = g1 + g2;
						groupsize[[group2]] = 0;
						If[wrapT, data += wrap pos];
						,
						(*2B. group 2 larger, add group 1 to group 2*)
						pos = BitXor[1, Unitize[groups - group1]];
						groups += ((group2 - group1) pos);
						groupsize[[group1]] = 0;
						groupsize[[group2]] = g1 + g2;
						If[wrapT, data -= wrap pos];
					],

					(*3. one of two pixels not in group*)
					Which[
						(*3A. only group 1 existst, add group 2 to group 1*)
						group1 > 1,
						groups[[z2, x2, y2]] = group1;
						groupsize[[group1]] += 1;
						If[wrapT, data[[z2, x2, y2]] += wrap];
						,
						(*3B. only group 2 existst, add group 1 to group 2*)
						group2 > 1,
						groups[[z1, x1, y1]] = group2;
						groupsize[[group2]] += 1;
						If[wrapT, data[[z1, x1, y1]] -= wrap];
						,
						(*3C. both belong to no group, make new group*)
						True,
						groupnr++;
						If[groupnr > len,
							len = 2 len;
							groupsize = PadRight[groupsize, len, 0]
						];
						groups[[z1, x1, y1]] = groups[[z2, x2, y2]] = groupnr;
						groupsize[[groupnr]] = 2;
						If[wrapT, data[[z2, x2, y2]] += wrap];
					]
				]
			]
		];
		(*close the map fucntion*)
		1) &, sorted];

	(*output the unwraped data*)
	data],

RuntimeOptions -> {"Speed", "WarningMessages" -> False}, Parallelization -> True];


(* ::Subsubsection::Closed:: *)
(*GetEdgeList*)


GetEdgeList[data_, met_] := GetEdgeList[data, met, 1]

GetEdgeList[data_, met_, maski_] := Block[{dep, diff, ker, mask, edge, coor, fedge, ord, pos},
	dep = ArrayDepth[data];
	(*maske a mask if needed*)
	mask = If[maski === 1, Mask[Ceiling[Abs@data], 1, MaskSmoothing -> False], maski];

	(*calculate the second order diff*)
	ker = Switch[dep,
		2, {{0, 1}, {1, 0}, {1, 1}, {1, -1}}[[If[met, {1, 2}, All]]],
		3, {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 0}, {-1, 1, 0}, {1, 0, 1}, {-1, 0, 1}, {0, 1, 1}, {0, -1, 1}, {1, 1, 1}, {-1, 1, 1}, {1, -1, 1}, {1, 1, -1}}
	][[If[met, Range[dep], All]]];
	diff = Total[(DiffU[(data - RotateLeft[data, #]) & /@ ker] + DiffU[(data - RotateLeft[data, -#]) & /@ ker])^2];

	(*get the edge reliability*)
	edge = (RotateLeft[diff, #] + diff) & /@ Switch[dep, 2, {{0, 1}, {1, 0}}, 3, {{1, 0, 0}, {0, 0, 1}, {0, 1, 0}}];
	edge = MaskData[edge, mask];

	(*sort the edges for reliability*)
	coor = MapIndexed[#2 &, edge, {dep + 1}];
	fedge = Flatten[edge, dep];
	ord = Ordering[fedge];
	pos = Position[Unitize[fedge[[ord]]], 1, 1, 1];
	pos=If[pos==={},1,pos[[1,1]]];

	Flatten[coor, dep][[ord]][[pos ;;]]
]


DiffU = Compile[{{diff, _Real, 0}}, 
	If[-0.5 <= diff <= 0.5, diff, diff - Sign[diff] Ceiling[Abs[diff] - 0.5]]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*MakeGroups*)


MakeGroups[data_] := MakeGroups[data, 1]

MakeGroups[data_, maski_]:=Block[{min, max, part, dat, nclus, clus, groupsize, groups, mask},

	(*maske a mask if needed*)
	mask = If[maski === 1, Mask[Ceiling[Abs@data], 1, MaskSmoothing -> False], maski];
	dat = (mask data) - 2 (1 - mask);

	(*find mask ranges*)
	{min, max} = MinMax[data];
	part = {#[[1]] + 0.001, #[[2]] - 0.001} & /@ Partition[Range[min, max, (max - min) / 5.], 2, 1];

	(*make groups from masks*)
	clus = MorphologicalComponents[DeleteSmallComponents[
		If[ArrayDepth[data] === 3, Image3D, Image][Mask[dat, #, MaskSmoothing -> False], "Bit"],
		If[ArrayDepth[data] === 3, 15, 3], CornerNeighbors -> False]
	] & /@ part;

	nclus = Prepend[Drop[Accumulate[Max /@ clus], -1], 0];
	groups = Total[MapThread[#2 Unitize[#1] + #1 &, {clus, nclus}]] + mask;

	(*create outputs, the size vector and group nrs*)
	groupsize = PadRight[Sort[Tally[Flatten[groups]]][[All, 2]], 2 Max[groups], 0];
	{groups, groupsize}
]


(* ::Subsection:: *)
(*UnwrapDCT*)


(* ::Subsubsection::Closed:: *)
(*UnwrapDCT*)


SyntaxInformation[UnwrapDCT] = {"ArgumentsPattern" -> {_, _.}};

UnwrapDCT[psi_]:=UnwrapDCT[psi, None]

UnwrapDCT[psii_, wi_]:=Block[{psi, d},
	(*Phase unwrapping algorithm based on Ghiglia,Dennis C.,and Louis A.Romero. 10.1364/JOSAA.11.000107.*)

	(*prepare data*)
	psi = ToPackedArray@N@psii;
	d = Dimensions[psi];
	If[ArrayQ[wi] && Dimensions[wi] =!= d, Return[Message[UnwrapDCT::dim, d, Dimensions[wi]]; $Failed]];

	(*make weights, w is min of weights in each direction eq 36 paper*)
	UnwrapDCTi[psi, If[wi===None, 1., MakeWeights[psi, wi, d, ArrayDepth[psi]]]]
]


UnwrapDCTi[psi_, w_]:=Block[{
		alpha, rhoi, tol, res, phi, phii, Qphii, kmax, k, soli, num, dena, denb
	},
	(*core with precomputed weights, w = 1. is the unweighted direct solve*)

	(*no wraps present, the least squares solution is the zero mean phase*)
	If[Max[Max@Abs@DifferenceAt[psi, #]& /@ Range[ArrayDepth[psi]]] < Pi, 
		Return[psi - Mean@Flatten@psi, Block]
	];

	(*initialize values*)
	rhoi = GetDifference[psi, w, True];

	(*no weigths do instant solve has weigts defined to itterative solver*)
	If[w === 1.,
		(*instan solve*)
		SolvePoisson[rhoi],

		(*step 1: initialize parameters for loop*)
		k = 0;
		phi = 0.psi;
		tol = 10^-2 Norm@Flatten@rhoi;(*converges in ~4 itterations, tighter tolerance diverges*)
		kmax = 20 (*Round[0.1 Times@@d]*);

		(*run loop*)
		(*If[a===3, PrintTemporary[Dynamic[k]," / ", kmax, "   ", tol, " < ", Dynamic[res]]];*)

		While[True,(*should check for rhoi is all zero*)

			(*step 2: find solution calculate the phi update*)
			soli = SolvePoisson[rhoi];

			(*step 3: update k*)
			k += 1;

			(*step 4 or 5: define initial phi or update phi*)
			num = Flatten[rhoi] . Flatten[soli];(*Total[rhoi soli, -1];*)
			phii = If[k===1, soli, soli + (num / denb) phii];

			(*store current value as k-1 value*)
			denb = num; If[denb===0., Break[]];

			(*step 6: perform one scalar and two vectors update*)
			Qphii = GetDifference[phii, w, False];
			dena = Flatten[phii] . Flatten[Qphii]; If[dena===0., Break[]];
			(*dena = Total[phii Qphii, -1];*) 
			alpha = num / dena;
			rhoi -= alpha Qphii;
			phi += alpha phii;

			(*step 7: check for continue*)
			(*calculate norm*)
			res = Norm@Flatten@rhoi;

			If[k > kmax || res < tol, Break[]]
		];

		(*Print[k," / ",kmax,"   ", tol," < ",res,"   "];*)

		phi
	]
]


(* ::Subsubsection::Closed:: *)
(*MakeWeights*)


MakeWeights[psi_, wi_, d_, a_]:=Block[{w},
	(*weighting for unwrapping which can be None, Automatic or predifined*)
	w = ToPackedArray@N@Switch[wi,
		None, ConstantArray[1., d],
		Automatic, Clip[Sqrt[GaussianFilter[Sin[psi], 2]^2 + GaussianFilter[Cos[psi], 2]^2], {0.01, 1.}],
		_, wi
	];

	(*calculates the min of w of paired voxels in all dimensions*)
	MinAt[w^2, #]& /@ Range[a]
]


MaskWeights[msk_]:=If[Min[msk] == 0, MakeWeights[msk, msk + 0.001 (1 - msk), Dimensions[msk], ArrayDepth[msk]], 1.](*full mask needs no weights*)


MinAt[arr_, lev_]:=Block[{k},
	k = UnitStep[DifferenceAt[arr, lev]];
	ToPackedArray@N@Switch[lev,
		1, k arr[[2;;]] + (1-k) arr[[;;-2]],
		2, k arr[[All, 2;;]] + (1-k) arr[[All, ;;-2]],
		3, k arr[[All, All, 2;;]] + (1-k) arr[[All, All, ;;-2]]
	]
]


(* ::Subsubsection::Closed:: *)
(*GetDifference*)


GetDifference[psi_, w_, True]:=GetDifference[psi, w, Wrap[#]&]

GetDifference[psi_, w_, False]:=GetDifference[psi, w, #&]

GetDifference[psi_, w_, wrap_]:=Block[{pad, a, out},
	(*calculate the difference in all dimensions apply wrapping and weigtheing and calculate rho*)
	a = ArrayDepth[psi];
	pad = {{{1,1},0,0}, {0,{1,1},0}, {0,0,{1,1}}};
	out = w(wrap[DifferenceAt[psi, #]&/@Range[a]]);
	Total[DifferenceAt[ArrayPad[out[[#]], pad[[#,;;a]], 0.], #]&/@Range[a]]
]


DifferenceAt[arr_, lv_]:= -RotateDimensionsRight[Differences[RotateDimensionsLeft[arr, lv-1]], lv-1]


(* ::Subsubsection::Closed:: *)
(*SolvePoisson*)


SolvePoisson[rho_]:=FourierDCT[FourierDCT[rho] GetDevInv[Dimensions[rho]], 3](*DCT, divide by eigenvalues, inverse DCT, eq 13 paper*)


GetDevInv[d_]:=If[devDim === d, devInv, devDim = d; devInv = Block[{dev, dc},
	(*laplacian eigenvalues of the DCT basis, eq 13 paper, only the last dimensions are cached*)
	dev = ToPackedArray[2 (Outer[Plus, Sequence @@ (Cos[Pi Range[0., # - 1] / #]& /@ d)] - Length[d])];

	(*constant term is undetermined, set to 0*)
	dc = ConstantArray[1, Length[d]];
	dev[[Sequence @@ dc]] = 1.;
	dev = 1. / dev;
	dev[[Sequence @@ dc]] = 0.;
	dev
]]


(* ::Subsection:: *)
(*OptimizeDixonEcho*)


Options[OptimizeDixonEcho]={
	DixonNucleus->"1H",
	DixonFrequencies->dixFreq,
	DixonAmplitudes->dixAmp
};


OptimizeDixonEcho[ops:OptionsPattern[]]:=With[{
		plotContour = Grid[{{ListContourPlot[Flatten[#1,1],PlotRange->{{0.0,#2},{0.0,#2},{1.0,2.6}},Contours->Range[1.0,2.6,.1],
			Frame->{{True,True},{True,True}},FrameStyle->Directive[{Thick,Black}],LabelStyle->{Bold,16,Black},
			PerformanceGoal->"Speed",MaxPlotPoints->Infinity,ClippingStyle->Automatic,ImageSize->500,
			PlotLegends->Placed[Automatic,Right],ColorFunction->ColorData[{"RedGreenSplit","Reverse"}],
			InterpolationOrder->2,MaxPlotPoints->50,ContourStyle->Thick,FrameLabel->{"initial TE [ms]","delta TE [ms]"},
			PlotLabel->"Nr. echos: "<>ToString[#3]<>" - field: "<>ToString[ToString[#4]]]
			}}, Background -> White]&
		,
		plotSignal = Block[{time,sigF,tes,sigA},
			{time, sigF}=#1;
			{tes, sigA}=#2;
			Show[
				ListLinePlot[Transpose[{1000 time, #}]& /@ {Re[sigF], Im[sigF]}, PlotStyle->(Directive[Opacity[.4],Dashed,#]&/@{Red,Black}),PerformanceGoal->"Speed"],
				ListLinePlot[Transpose[{1000 tes, #}]& /@ {Re[sigA], Im[sigA]}, Mesh->All,PlotStyle->{Red,Black},PerformanceGoal->"Speed"],
				PlotRange->{1000{0,1.1 Max[tes]},Full}, PlotLabel->"initial TE: "<>ToString[Round[First[1000tes],.01]]<>" / delta TE: "<>ToString[Round[First@Differences[1000tes[[1;;2]]],.01]],
				ImageSize->400, AspectRatio->.6, Frame->{{True,False},{True,False}}, FrameStyle->Directive[{Thick,Black}], LabelStyle->{Bold,16,Black}, 
				PerformanceGoal->"Speed",MaxPlotPoints->Infinity,ClippingStyle->Automatic,
				FrameLabel->{"echo time [ms]","signal"}, Background -> White
			]
		]&
		,
		plotPhase = Block[{pts=#1},
			Show[
				Graphics[{Black,PointSize[.02],Point[pts]}, PlotRange->{{-1.5,1.5},{-1.5,1.5}}, AspectRatio->1, Axes->True, Ticks->None, ImageSize->250],
				ListLinePlot[Table[Callout[pts[[i]],i,1.02pts[[i]], LabelStyle->{FontSize->20,Bold}, CalloutStyle->None], {i,Length[pts]}], PlotRange->{{-1.5,1.5},{-1.5,1.5}}, PlotStyle->Black, Mesh->All],
				Graphics[{{Green,PointSize[.04],Point@First@pts},{Red,PointSize[.04],Point@Last@pts}}],
				Graphics[{Gray,Dashed,Opacity[.75],Circle[],Line[{{0,0},RotationMatrix[# Degree] . {0,1}}]&/@Range[0,360,60]}], 
				Background -> White]]&
	},

	Manipulate[
		tes = makeEcho[tei, dte, ne];
		time = Range[0, 1.1Max[tes], 0.05/(10 qual)];

		sigA = makeA[tes];
		sigF = makeA[time];

		pt = Clip[pt, {0, fr}, {0, fr}];
		{tei, dte} = pt;
		phases = Normalize[Reverse[#]] & /@ Transpose[Through[{Re, Im}[#]]] & /@ Transpose[sigA];

		Grid[{{
				Column[{
					Style["Condition Nr.: "<>ToString[ToString[ConditionNumberCalc[makeA[makeEcho[tei,dte,ne]]]]],
					Black, Bold, 24, FontFamily->"Helvetica"],
					"", LocatorPane[Dynamic[pt], condPl, Appearance->Graphics[{Black,Disk[]},ImageSize->10]]
				}, Alignment->Center],
				plotSignal[{time, Mean[Transpose[sigF]]}, {tes, Mean[Transpose[sigA]]}]
			},{
				SpanFromAbove,
				TabView[Table[i -> plotPhase[phases[[i]]], {i, 1, Length@phases}]]
		}}, Alignment->{Center,Center}, Background->White]

		,
		{{nech, 10, "number of echos"}, 2, 15, 1},
		{{ran, 1, "number of rotations"},{1, 2}},
		{{fld, 3, "field strength"}, {0.5, 1, 1.5, 3, 7, 9.4}, ControlType->Setter},
		{{qual, 50, "plot quality"}, {50 -> "Low", 100 -> "Medium", 200 -> "High"}},

		Delimiter,
		Button["Set experiment",
			gyro = (fld GyromagneticRatio[OptionValue[DixonNucleus]]);

			(*define the water and fat frequencies and amplitudes to calcluate the condition number*)
			freqs = OptionValue[DixonFrequencies] gyro;
			amp = OptionValue[DixonAmplitudes];
			amps = GenerateAmps[amp][[1]];
			makeA = (Total/@(amps Exp[freqs (2 Pi I) #]))&/@#&;
			makeEcho = (#1+#2 Range[0,#3-1])/1000.&;

			ne = nech;
			fr = ran Ceiling[297.466/gyro,.1];
			cond = Table[{iecho,decho,ConditionNumberCalc[makeA[makeEcho[iecho,decho,ne]]]},
				{iecho, 0, fr, fr/qual}, {decho, 0, fr, fr/qual}];
			condPl = plotContour[cond,fr,ne,fld];
		, Method->"Queued"],

		
		{tes,ControlType->None},
		{time,ControlType->None},
		{sigA,ControlType->None},
		{sigF,ControlType->None},
		{phases,ControlType->None},

		{tei,0,fr,0.01,ControlType->None},
		{dte,0,fr,0.01,ControlType->None},

		{pt,ControlType->None},
		{ne,ControlType->None},
		{fr,ControlType->None},
		{gyro,ControlType->None},
		{cond,ControlType->None},
		{condPl,ControlType->None},

		{freqs,ControlType->None},
		{amp,ControlType->None},
		{amps,ControlType->None},
		{makeA,ControlType->None},
		{makeEcho,ControlType->None},

		Initialization:>(
			pt={1.237, 1.237};
			gyro=(3 GyromagneticRatio[OptionValue[DixonNucleus]]);

			(*define the water and fat frequencies and amplitudes to calcluate the condition number*)
			freqs = OptionValue[DixonFrequencies] gyro;
			amp = OptionValue[DixonAmplitudes];
			amps = If[VectorQ[amp]&&Length[amp]===3, GenerateAmps[amp][[1]], # / Total[#]& /@ amp];
			makeA = (Total /@ (amps Exp[freqs (2 Pi I) #]))& /@ #&;
			makeEcho = (#1 + #2 Range[0, #3-1]) / 1000.&;

			ne = 10;
			fr = Ceiling[297.466/gyro,.1];

			cond = Table[{iecho, decho, ConditionNumberCalc[makeA[makeEcho[iecho, decho, ne]]]},
				{iecho, 0, fr, fr/50}, {decho, 0, fr, fr/50}];
			condPl = plotContour[cond, fr, ne, fld];
		),

		SaveDefinitions->True,
		SynchronousInitialization -> False
	]
]


(* ::Section:: *)
(*End Package*)


End[]

EndPackage[]
