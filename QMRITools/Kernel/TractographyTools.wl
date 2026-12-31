(* ::Package:: *)

(* ::Title:: *)
(*QMRITools TractographyTools*)


(* ::Subtitle:: *)
(*Written by: Martijn Froeling, PhD*)
(*m.froeling@gmail.com*)


(* ::Section:: *)
(*Begin Package*)


BeginPackage["QMRITools`TractographyTools`", Join[{"Developer`"}, Complement[QMRITools`$Contexts, {"QMRITools`TractographyTools`"}]]];


(* ::Section:: *)
(*Usage Notes*)


(* ::Subsection::Closed:: *)
(*Functions*)


FiberTractography::usage =
"FiberTractography[tensor, vox] performs fiber tractography on the tensor with voxel dimensions vox.
FiberTractography[tensor, vox, {par, {min, max}}] performs fiber tractography on the tensor with voxel dimensions vox with additional stopping criteria
par, where tracts are only generated between values of par min and max.
FiberTractography[tensor, vox, {{par, {min, max}}, ..}] performs fiber tractography on the tensor with voxel dimensions vox with 
multiple additional stopping criteria."

FitTracts::usage = 
"FitTracts[tract] fits a tract or a list of tracts, each defined as a list of {x, y, z} coordinates with a polynomial function.
FitTracts[tract, vox, dim] does the same but constrains all the tract coordinates to the volume defined by dim."

ResampleTracts::usage = 
"ResampleTracts[tracts, n] resample each Tract to exactly n vertices."

MoveTracts::usage = 
"MoveTracts[tracts, off] moves the tract coordinates by off, which is {x, y, z}."

RescaleTracts::usage = 
"RescaleTracts[tracts, sc] scales the tract coordinates by 1/sc, which is {x, y, z} or single number."

GetTractValues::usage = 
"GetTractValues[tracts, parameter, vox] gets the value of the parameter map at each tract coordinate."


FilterTracts::usage = 
"FilterTracts[tracts, vox, {select.. }] filters the tracts based on the list of select criteria.
Select criteria are defined as {\"logic\",{\"how\", criteria}}.
The \"logic\" parameter can be \"and\", \"or\" and \"not\".
The \"how\" parameter can be:
	- \"x\", \"y\", or \"z\" for slice selection, here criteria is a slice number
	- \"through\" for selecting tract that go through a roi, here criteria is a 3D mask.
	- \"within\" for selecting tract that fit fully within the roi, here criteria is a 3D mask.
	- \"partWithin\" for selecting the part of the tracts that fall within the roi, here criteria is a 3D mask.
Any number of select criteria can be listed."

SegmentTracts::usage = 
"SegmentTracts[tracts, segments, vox, dim] segments the tracts based on segments."

FilterTractLength::usage =
"FilterTractLength[tracts, {min, max}] filters the tracts based on the length of the tracts."


SeedDensityMap::usage = 
"SeedDensityMap[seeds, vox, dim] makes a seed density map based on the seed locations."

EndpointDensityMap::usage = 
"EndpointDensityMap[tracts, vox, dim] makes an endpoint density map based on the tracts endpoints."

TractDensityMap::usage = 
"TractDensityMap[tracts, vox, dim] makes a tract density map based on the tracts vertices."

TractLengthMap::usage = 
"TractLengthMap[tracts, vox, dim] makes a tract length map based on the tracts lengths, the median per voxel. Voxels without tracts are -1."

TractLength::usage = 
"TractLength[tracts] calculates the length of each tract."

TractAngleMap::usage = 
"TractAngleMap[tracts, vox, dim] makes a tract angle map based on the tracts angles with the z-plane.
TractAngleMap[tracts, v1, vox, dim] makes a tract angle map based on the tracts angles with the plane normal to v1.
TractAngleMap[tracts, {v1, v2}, vox, dim] makes a tract angle map based on the tracts elevation angles with the plane normal to v1 and the azimuth angle in that plane relative to v2.
The map is the median per voxel and voxels without tracts are -1."

TractAngle ::usage =
"TractAngle[tracts] calculates the angle of each tract segment with the z-plane.
TractAngle[tracts, v1] calculates the angle of each tract segment with the plane normal to v1.
TractAngle[tracts, {v1, v2}] calculates the elevation and azimuth angle of each tract segment with the plane normal to v1 and the azimuth angle in that plane relative to v2."

TractCurvatureMap::usage =
"TractCurvatureMap[tracts, vox, dim] makes a tract curvature map based on the tracts curvature, the median per voxel in 1/m. Voxels without tracts are -1."

TractCurvature::usage =
"TractCurvature[tracts] calculates the curvature of each tract segment."


PlotTracts::usage = 
"PlotTracts[tracts, vox] plots the tracts assuming a BoxRatio based on vox.
PlotTracts[tracts, vox, dim] plots the tracts assuming a BoxRatio based on vox with a PlotRange spanning the full dim."

PlotSegmentedTracts::usage = 
"PlotSegmentedTracts[tracts, segments, dim, vox] plots the tracts after segmenting each segment.
PlotSegmentedTracts[tracts, segments, bones, dim, vox] plots the tracts after segmenting each segment also rendering a bone volume."


FindTensorPermutation::usage = 
"FindTensorPermutation[tensor, vox] performs tractography for all tensor permutations and gives back the one that has the longest tracts.
FindTensorPermutation[tensor, vox, {par, {min, max}}] same but with additional stopping criteria par, where tracts are only generated between values of par min and max.
FindTensorPermutation[tensor, vox, {{par, {min, max}}, ..}] same but with multiple additional stopping criteria.

Output = {permutations, flips, plot}

FindTensorPermutation[] is based on DOI: 10.1016/j.media.2014.05.012."


ImportTracts::usage = 
"ImportTracts[file] imports a *.trk file. It can contain {tracts, vox, dim, seeds}."

ExportTracts::usage = 
"ExportTracts[file, tracts, vox, dim, seeds] exports the tracts, vox, dim and seeds to *.trk file."


ExportTCK::usage =
"ExportTCK[file, tracts, vox, dim] exports the tracts to the given *.tck file in world coordinates of the default ExportNii header (GeometryDefault) and automatically generates the header.
ExportTCK[file, tracts, vox, dim, aff] does the same in the world coordinates of the affine aff, as given by ImportNii with NiiMethod \"geometry\" or NiiFileGeometry. With aff None the default is used.
ExportTCK[file, tracts, header] exports the tracts to the given *.tck file with the voxel_sizes and dimensions of the header and the default ExportNii header, the reverse of ImportTCK[file]. Without them only {z, y, x} is changed to {x, y, z}. The header can be the header string or the header association as given by ImportTCK."

ImportTCK::usage =
"ImportTCK[file] imports a *.tck file and converts the tracts with the voxel_sizes and dimensions of its header and the default ExportNii header (GeometryDefault). The output is {tracts, vox, header}.
ImportTCK[file, vox, dim] does the same with the given vox and dim.
ImportTCK[file, vox, dim, aff] converts with the affine aff, as given by ImportNii with NiiMethod \"geometry\" or NiiFileGeometry."

ExportTrackVis::usage =
"ExportTrackVis[file, tracts, vox, dim] exports the tracts to a TrackVis *.trk file (version 2) with the vox_to_ras of the default ExportNii header (GeometryDefault).
ExportTrackVis[file, tracts, vox, dim, aff] does the same with the affine aff, as given by ImportNii with NiiMethod \"geometry\" or NiiFileGeometry. With aff None the default is used."

ImportTrackVis::usage =
"ImportTrackVis[file] imports a TrackVis *.trk file (version 1 or 2). The output is {tracts, vox, dim, aff}, aff is the affine as given by ImportNii with NiiMethod \"geometry\" or None when the file has no vox_to_ras."


(* ::Subsection::Closed:: *)
(*Options*)


FittingOrder::usage = 
"FittingOrder is an option for FitTracts. It specifies the polynomial order of the function to fit the tract."

FitTractSegments::usage =
"FitTractSegments is an option for SegmentTracts. If set True the segmented tracts are fitted with FitTracts."

TractMonitor::usage = 
"TractMonitor is an option for FiberTractography. When set True it prints the progress."

FiberLengthRange::usage = 
"FiberLengthRange is an option for FiberTractography and specifies the allowed tract range."

FiberAngle::usage = 
"FiberAngle is an option for FiberTractography and specifies the allowed angle change per tract step."

TensorFlips::usage =
"TensorFlips is an option for FiberTractography and specifies if the tensor orientation is flipped, see FlipTensorOrientation."

TensorPermutations::usage = 
"TensorPermutations is an option for FiberTractography and specifies if the tensor orientation is permuted, see FlipTensorOrientation."

StopThreshold::usage = 
"StopThreshold is an option for FiberTractography and defines the stop threshold which is a value between 0 and 1."

StepSize::usage =
"StepSize is an option for FiberTractography and defines the tractography step size."

TractMethod::usage =
"TractMethod is an option for FiberTractography and FindTensorPermutation and defines the integration method of each tract step.
Values can be \"Euler\", \"RK2\" (midpoint, also \"RK\" or \"RungeKutta\"), \"Heun\" (also \"RK2T\"), \"RK3\" (strong stability preserving,
also \"SSPRK3\" or \"RungeKutta3\"), \"Heun3\" (also \"RK3Heun\") and \"RK4\" (also \"RungeKutta4\")."

MaxSeedPoints::usage = 
"MaxSeedPoints is an option for FiberTractography and defines the maximum number of seed points to be used."


MaxTracts::usage = 
"MaxTracts is an option for PlotTracts. It specifies how many tracts are plotted."

TractSize::usage = 
"TractSize is an option for PlotTracts. When tubes are used it specifies the tube width."

TractColoring::usage = 
"TractColoring is an option for PlotTracts and sets how the tracts are colored. Values can be \"Direction\", \"Length\", \"Angle\", {par}, or RGBColor[].
For \"Length\", \"Angle\", {par} it can be defined in the form {..., {min, max}} where the {min, max} specifies the range of the color function."

TractReduction::usage = 
"TractReduction is an option for PlotTracts. Value can be an Integer > 0, which determines with which factor the tract coordinates are sub sampled."

TractScaling::usage = 
"TractScaling is an option for PlotTracts. The value can be \"World\" or \"Voxel\", if the value is \"World\" the tracts are in mm else in voxel coordinates."

NormalizeDensity::usage = 
"NormalizeDensity is an option for TractDensityMap. If set True the tract density is normalized, if False then it is the true tract count."


(* ::Subsection:: *)
(*Error Messages*)


ImportTCK::geo = "The tck header has no voxel_sizes and dimensions, the tracts are given in world coordinates {z, y, x}. Use ImportTCK[file, vox, dim, aff]."

ImportTrackVis::hdr = "`1` is not a TrackVis file."


(* ::Section:: *)
(*Functions*)


Begin["`Private`"] 


(* ::Subsection:: *)
(*Tract Operations*)


(* ::Subsubsection::Closed:: *)
(*FitTracts*)


Options[FitTracts] = {FittingOrder -> 5};

SyntaxInformation[FitTracts] = {"ArgumentsPattern" -> {_, _., _., OptionsPattern[]}};

FitTracts[tract_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, dim_, OptionsPattern[]]:= SelectValidCoor[FitTractsC[tract, Round@OptionValue[FittingOrder]], vox, dim]

FitTracts[tract_, OptionsPattern[]] := ToPackedArray/@FitTractsC[tract, Round@OptionValue[FittingOrder]]


FitTractsC = Compile[{{trf, _Real, 2}, {ord, _Real, 0}}, Block[{mat, r},
	r = Range[Length[trf]];
	mat = Transpose[r^# & /@ Range[0., ord]];
	mat . (PseudoInverse[mat] . trf)]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}]


(* ::Subsubsection::Closed:: *)
(*SelectValidCoor*)


SyntaxInformation[SelectValidCoor] = {"ArgumentsPattern" -> {_, _, _.}};

SelectValidCoor[trF_, dim_]:=Pick[trF, SelectValidCoorC[trF, dim], 1]

SelectValidCoor[trF_, vox_, dim_]:=Pick[trF, SelectValidCoorV[trF, vox, dim], 1]


SelectValidCoorC = Compile[{{tr, _Real, 2}, {dim, _Integer, 1}}, Block[{x, y, z},
	{x, y, z} = Transpose[tr];
	UnitStep[x - 1] UnitStep[dim[[1]] - x] UnitStep[y - 1] UnitStep[dim[[2]] - y] UnitStep[z - 1] UnitStep[dim[[3]] - z]
], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}]


SelectValidCoorV = Compile[{{tr, _Real, 2}, {vox, _Real, 1}, {dim, _Integer, 1}}, Block[{x, y, z},
	{x, y, z} = Ceiling[Transpose[tr]/vox];
	UnitStep[x - 1] UnitStep[dim[[1]] - x] UnitStep[y - 1] UnitStep[dim[[2]] - y] UnitStep[z - 1] UnitStep[dim[[3]] - z]
], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}]


(* ::Subsubsection::Closed:: *)
(*ResampleTracts*)


SyntaxInformation[ResampleTracts] = {"ArgumentsPattern" -> {_, _}};

ResampleTracts[tracts_, len_?IntegerQ] := Block[{int, r},
	r = Rescale[N@Range[len]];
	ToPackedArray@Map[(int = ListInterpolation[Transpose[{#}], {{0, 1}}, InterpolationOrder -> 1]; int /@ r) &, tracts]
]

ResampleTracts[tracts_, len_?ListQ] := Block[{int, r},
	ToPackedArray@MapThread[(
		int = ListInterpolation[Transpose[{#1}], {{0, 1}}, InterpolationOrder -> 1];
		r = Rescale[N@Range[#2]];
		ToPackedArray[int /@ r]
	) &, {tracts, len}]
]


(* ::Subsubsection::Closed:: *)
(*MoveTracts*)


SyntaxInformation[MoveTracts] = {"ArgumentsPattern" -> {_, _}};

MoveTracts[tracts_, off:{_?NumberQ,_?NumberQ,_?NumberQ}]:=MoveTractsC[tracts, off]


MoveTractsC = Compile[{{tr, _Real, 2}, {off, _Real, 1}},
	# + off & /@ tr
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}]


(* ::Subsubsection::Closed:: *)
(*RescaleTracts*)


SyntaxInformation[RescaleTracts] = {"ArgumentsPattern" -> {_, _}};

RescaleTracts[tracts_, sc_?NumberQ]:= RescaleTracts[tracts, {sc, sc, sc}]

RescaleTracts[tracts_, sc:{_?NumberQ,_?NumberQ,_?NumberQ}]:=ToPackedArray[ToPackedArray/@RescaleTractsI[tracts, sc]]

(*rescale to accurate values*)
RescaleTractsI = Compile[{{tr, _Real, 2}, {sc, _Real, 1}},
	Transpose[Transpose[tr] / sc]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}]

(*rescale to coordinates, for length*)
RescaleTractsC = Compile[{{tr, _Real, 2}, {sc, _Real, 1}},
	Transpose[Ceiling[Transpose[tr] / sc]]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}]


(* ::Subsubsection::Closed:: *)
(*FilterTractLength*)


SyntaxInformation[FilterTractLength] = {"ArgumentsPattern" -> {_, _, _.}};

FilterTractLength[tractsI_, {minLength_, maxLength_}] := FilterTractLength[tractsI, {minLength, maxLength}, "tracts"]

FilterTractLength[tractsI_, {minLength_, maxLength_}, what_] := Block[{len, sel, drop, tracts},
	len = FLengthC[tractsI];
	sel = UnitStep[len - minLength];
	tracts = Pick[tractsI, sel, 1];
	len = Pick[len, sel, 1];
	tracts = MapThread[If[#1 >= maxLength, drop = Ceiling[((#1 - maxLength)/Mean[Norm /@ Differences[#2]])/2] + 1; #2[[drop ;; -drop]], #2] &, {len, tracts}];
	Switch[what, "tracts", tracts, "sel", sel, "both", {tracts, sel}]
]


(* ::Subsection::Closed:: *)
(*GetTractValues*)


Options[GetTractValues]= {InterpolationOrder->1}

SyntaxInformation[GetTractValues] = {"ArgumentsPattern" -> {_, _, _., OptionsPattern[]}};

GetTractValues[tracts_, val_, opts : OptionsPattern[]] := GetTractValues[tracts, val, {1., 1., 1.}, opts]

GetTractValues[tracts_, val_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, OptionsPattern[]]:=Block[{fun, tractsSc, int},
	int = OptionValue[InterpolationOrder];

	Which[IntegerQ[int] && int >= 1,
		fun = MakeIntFunction[val, vox, OptionValue[InterpolationOrder]];
		ToPackedArray[fun @@@ #] & /@ tracts,
		True,
		tractsSc = SelectValidCoor[If[vox === {1., 1., 1.}, tracts, RescaleTractsC[tracts, vox]], Dimensions[val]];
		If[IntegerQ[int] && int === 0,
			SelectTractVal[val, tractsSc],
			SelectTractValD[val, tractsSc]
		]
	]
]


SelectTractVal = Compile[{{roi, _Real, 3}, {tract, _Integer, 2}}, 
	Part[roi, #[[1]], #[[2]], #[[3]]] & /@ tract
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];

SelectTractValD = Compile[{{roi, _Real, 3}, {tract, _Integer, 2}}, 
	Part[roi, #[[1]], #[[2]], #[[3]]] & /@ DeleteDuplicates[tract]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsection::Closed:: *)
(*SegmentTracts*)


Options[SegmentTracts] = {
	FiberLengthRange -> {15, 500}, 
	OutputForm -> "Joined", 
	FitTractSegments -> False,
	FittingOrder -> 3,
	Method->"Fast"
}

SyntaxInformation[SegmentTracts] = {"ArgumentsPattern" -> {_, _, _, _, OptionsPattern[]}};

SegmentTracts[tracts_, segments_, vox_, dim_, OptionsPattern[]] := Block[{
		tractsOut, segs, labs, pairs, groups, tractNr
	},
	If[OptionValue[Method]==="Fast",
		(*fast is intended for large datasets with many tracts and volumes*)
		(*make one map with the segment numbers and get the segment number of each tract point*)
		segs = Transpose[segments];
		labs = SelectTractPartInVol[tracts, Total[Range[Length[segs]] segs], vox];

		(*list the tracts that pass through each segment*)
		pairs = Flatten[MapThread[
			Thread[{DeleteCases[Union[#1], 0], #2}]&
		, {labs, Range[Length[tracts]]}], 1];
		groups = GroupBy[pairs, First -> Last];

		(*get the parts of those tracts within each segment and filter on length*)
		tractsOut = Table[
			tractNr = Lookup[groups, segNr, {}];
			FilterTractLength[
				SelectTracts[tracts[[tractNr]], 1 - Unitize[labs[[tractNr]] - segNr]],
				OptionValue[FiberLengthRange]
			]
		, {segNr, Length[segs]}];
		,
		(*normals way is slightly faster for small datasets*)
		tractsOut = RescaleTractsC[tracts, vox];
		tractsOut = FilterTracts[
			tracts, tractsOut, {{"and", {"partWithin", #}}}, FiberLengthRange -> OptionValue[FiberLengthRange]
			] & /@ Transpose[segments]
	];

	If[OptionValue[FitTractSegments] === True, 
		tractsOut = If[Length[#] > 0, FitTracts[#, vox, dim, FittingOrder -> OptionValue[FittingOrder]], #] & /@ tractsOut
	];

	Switch[OptionValue[OutputForm],
		"Joined", Flatten[tractsOut, 1],
		"Individual", tractsOut
	]
]


(* ::Subsection:: *)
(*Tract Properties Maps*)


(* ::Subsubsection::Closed:: *)
(*SeedDensityMap*)


SyntaxInformation[SeedDensityMap] = {"ArgumentsPattern" -> {_, _, _}};

SeedDensityMap[seeds_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, dim_] := CountMap[First@VoxelIndex[RescaleTractsC[seeds, vox], dim], dim];


(* ::Subsubsection::Closed:: *)
(*TractDensityMap*)


Options[TractDensityMap] = {NormalizeDensity -> True}

SyntaxInformation[TractDensityMap] = {"ArgumentsPattern" -> {_, _, _, OptionsPattern[]}};

TractDensityMap[tracts_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, dim_,  OptionsPattern[]] := Block[{dens},
	(*each tract counts once per voxel*)
	dens = CountMap[Flatten[DeleteDuplicates[First@VoxelIndex[#, dim]] & /@ RescaleTractsC[tracts, vox]], dim];

	ToPackedArray@If[OptionValue[NormalizeDensity], dens/MedianNoZero[Flatten[dens]], dens]
]


(* ::Subsubsection::Closed:: *)
(*EndpointDensityMap*)


SyntaxInformation[EndpointDensityMap] = {"ArgumentsPattern" -> {_, _, _}};

EndpointDensityMap[tracts_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, dim_] := CountMap[
	Flatten[DeleteDuplicates[First@VoxelIndex[#, dim]] & /@ RescaleTractsC[tracts[[All, {1, -1}]], vox]], dim]


(* ::Subsubsection::Closed:: *)
(*VoxelIndex*)


(*linear voxel index of voxel coordinates, points outside the volume are dropped for all maps*)
VoxelIndex[{}, dim_] := {{}, {}}

VoxelIndex[pts_, dim_] := Block[{sel, pt},
	sel = SelectValidCoorC[N@pts, dim];
	pt = Pick[pts, sel, 1];
	{If[pt === {}, {}, pt . {dim[[2]] dim[[3]], dim[[3]], 1} - dim[[2]] dim[[3]] - dim[[3]]], sel}
]


(*number of indices per voxel*)
CountMap[li_, dim_] := ToPackedArray@N@ArrayReshape[Normal@BinCounts[li, {1, Times @@ dim + 1, 1}], dim]


(* ::Subsubsection::Closed:: *)
(*TractLengthMap*)


SyntaxInformation[TractLengthMap] = {"ArgumentsPattern" -> {_, _, _}};

TractLengthMap[tracts_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, dim_] := GatherThread[
	RescaleTractsC[tracts, vox], 
	TractLength[tracts]
, dim]


(* ::Subsubsection::Closed:: *)
(*TractLength*)


SyntaxInformation[TractLength] = {"ArgumentsPattern" -> {_}};

TractLength[tracts_]:=FLengthC[tracts]


FLengthC = Compile[{{trc, _Real, 2}},
	Total[Norm /@ Differences[trc]]
, RuntimeAttributes->{Listable},RuntimeOptions -> {"Speed", "WarningMessages" -> False}]


(* ::Subsubsection::Closed:: *)
(*TractAngleMap*)


SyntaxInformation[TractAngleMap] = {"ArgumentsPattern" -> {_, _, _, _.}};

TractAngleMap[tracts_, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, dim_] := TractAngleMap[tracts, {1, 0, 0}, vox, dim]

TractAngleMap[tracts_, v1_?VectorQ, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, dim_] := GatherThread[
	RescaleTractsC[(tracts[[All, 2 ;;]] + tracts[[All, ;; -2]])/2, vox], 
	TractAngle[tracts, v1]
, dim]

TractAngleMap[tracts_, {v1_?VectorQ, v2_?VectorQ}, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, dim_] := TractAngleMap[tracts, {v1, v2, Cross[v1,v2]}, vox, dim]

TractAngleMap[tracts_, {v1_?VectorQ, v2_?VectorQ, v3_?VectorQ}, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, dim_] := Block[{elevation, azimuth, tractsR},
	{elevation, azimuth} = Transpose[TractAngle[tracts, {v1, v2}]];
	tractsR = RescaleTractsC[(tracts[[All, 2 ;;]] + tracts[[All, ;; -2]])/2, vox];
	{GatherThread[tractsR, elevation, dim], GatherThread[tractsR, azimuth, dim]}
]


(* ::Subsubsection::Closed:: *)
(*TractAngle*)


SyntaxInformation[TractAngle] = {"ArgumentsPattern" -> {_, _.}};

TractAngle[tracts_]:= TractAngle[tracts, {1, 0, 0}]

TractAngle[tracts_, v1_?VectorQ]:= VecAngC[tracts, v1]

TractAngle[tracts_, {v1_?VectorQ, v2_?VectorQ}]:= VecAngC2[tracts, v1, v2]

TractAngle[tracts_, {v1_?VectorQ, v2_?VectorQ, v3_?VectorQ}]:= VecAngC2[tracts, v1, v2]


VecAngC = Compile[{{tr, _Real, 2}, {v1, _Real, 1}}, Block[{angles},
	angles = ArcSin[Abs[Dot[#, v1] / Norm[#]]] & /@ (tr[[2 ;; -1]] - tr[[1 ;; -2]]);
	(180./Pi) angles
	], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];

VecAngC2 = Compile[{{tr, _Real, 2}, {v1, _Real, 1}, {v2, _Real, 1}}, Block[{vec, dotV, proj, dotP, nr, angles},
	angles = (
		(*normalize and align with plane normal*)
		vec = # / Norm[#];
		dotV = Dot[vec, v1];
		(*project, normalize and align with v2*)
		proj = vec - dotV v1;
		nr = Norm[proj];
		dotP = Dot[If[nr <= 0., v2, proj/nr], v2];
		(*calculate angles*)
		{ArcSin[Abs[dotV]], ArcCos[Abs[dotP]]}
	) & /@ (tr[[2 ;; -1]] - tr[[1 ;; -2]]);
	Transpose[(180./Pi) angles]
], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*TractCurvatureMap*)


SyntaxInformation[TractCurvatureMap] = {"ArgumentsPattern" -> {_, _, _}};

TractCurvatureMap[tracts_, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, dim_] := GatherThread[
	RescaleTractsC[tracts[[All, 2 ;; -2]], vox],  
	TractCurvature[tracts]
, dim]


(* ::Subsubsection::Closed:: *)
(*TractCurvature*)


SyntaxInformation[TractCurvature] = {"ArgumentsPattern" -> {_}};

TractCurvature[tracts_]:= CurvatureC[tracts]


CurvatureC = Compile[{{tract, _Real, 2}}, Block[{diff, ds, d1, d2},
	diff = tract[[2 ;; -1]] - tract[[1 ;; -2]];
	ds = Norm /@ diff;
	d1 = diff / ds;
	d2 = (d1[[2 ;; -1]] - d1[[1 ;; -2]]) / Mean[{ds[[2 ;; -1]], ds[[1 ;; -2]]}];
	1000. Norm[Cross[#[[1]], #[[2]]]] & /@ Transpose[{d1[[;; -2]], d2}]
], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}]


(* ::Subsubsection::Closed:: *)
(*GatherThread*)


GatherThread[coor_?ListQ, val_?ListQ, dim_?VectorQ] := Block[{vals, li, sel, ord, lens, out},
	(*one value per tract is given to all its points*)
	vals = If[VectorQ[val, NumericQ], Join @@ MapThread[ConstantArray, {val, Length /@ coor}], Flatten[val]];
	{li, sel} = VoxelIndex[Flatten[coor, 1], dim];
	vals = Pick[vals, sel, 1];

	(*median per voxel after sorting on the voxel index, voxels without tracts are -1*)
	out = ConstantArray[-1., Times @@ dim];
	If[Length[li] > 0,
		ord = Ordering[li];
		li = li[[ord]];
		lens = Length /@ Split[li];
		out[[li[[Accumulate[lens]]]]] = N[Median /@ DynamicPartition[vals[[ord]], lens]]
	];
	ToPackedArray@N@ArrayReshape[out, dim]
]


(* ::Subsection:: *)
(*FiberTractography*)


(* ::Subsubsection::Closed:: *)
(*FiberTractography*)


Options[FiberTractography] = {
	FiberLengthRange -> {20, 500},
	FiberAngle -> 30,
	TensorFlips -> {1, 1, 1},
	TensorPermutations -> {"x", "y", "z"},
	InterpolationOrder -> 0,
	StopThreshold -> 0.5,
	StepSize -> Automatic,
	TractMethod -> "RK4",
	MaxSeedPoints -> Automatic,
	TractMonitor -> True,
	Parallelization -> False
};

SyntaxInformation[FiberTractography] = {"ArgumentsPattern" -> {_, _, _., OptionsPattern[]}};

FiberTractography[tensor_, voxI_, opts : OptionsPattern[]] := FiberTractography[tensor, voxI, {0. First@tensor, {0., 1.}}, opts]

FiberTractography[tensor_, voxI_, {par_?ArrayQ, {min_?NumberQ, max_?NumberQ}}, opts : OptionsPattern[]] := FiberTractography[tensor, voxI, {{par, {min, max}}}, opts]

FiberTractography[tensor_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, inp : {{_, {_, _}} ...}, OptionsPattern[]] := Block[{
		minLength, maxLength, maxAng, maxSeed, flip, per, int, stopT, step, tractF, vecF, trFunc,
		tens, stop, vecInt, stopInt, crp, vecIntI,
		seedN, seeds, t1, tracts, maxStep, sel, mon, tp, met, ind
	},

	(*get the options*)
	{{minLength, maxLength}, maxAng, maxSeed, flip, per, int, stopT, step, mon, met} = OptionValue[{
		FiberLengthRange, FiberAngle, MaxSeedPoints, TensorFlips, TensorPermutations, 
		InterpolationOrder, StopThreshold, StepSize, TractMonitor, TractMethod}];
	SeedRandom[1234];
	mon = If[mon, MonitorFunction, List];

	step = N@If[NumberQ[step], step, Min[0.75 vox]];
	maxStep = Ceiling[(maxLength/step)];
	tractF = Switch[met, 
		"RungeKutta" | "RK" | "RK2", RK2,
		"Heun" | "RK2T", RK2T,
		"RungeKutta3" | "RK3" | "SSPRK3", SSPRK3,
		"Heun3" | "RK3Heun", RK3,
		"RungeKutta4" | "RK4", RK4,
		_, Euler
	];
	
	(*prepare tensor and stop data, remove background for performance and make int functions*)
	{stop, crp} = AutoCropData[Unitize[First@tensor] Mask[inp], CropPadding -> 0];
	stop = ToPackedArray@N@Normal@stop;

	(*for 0th order interpolation tensor interpolation is not needed, vector field can be precalculated*)
	tens = ApplyCrop[#, crp]& /@ FlipTensorOrientation[tensor, per, flip];
	{vecF, tens} = If[int>=1, 
		{EigVec, ToPackedArray@N@RotateDimensionsLeft[{tens}, 2]},
		mon["Interpolation order 0, precalculating vector field"];
		{AlignVec, ToPackedArray@N@RotateDimensionsLeft[{RotateDimensionsRight[EigVec[RotateDimensionsLeft@tens, {1, 0, 0}]]}, 2]}
	];

	(*make the random seed points*)
	maxSeed = Round@Which[
		Head[maxSeed]===Scaled, First[maxSeed] seedN,
		maxSeed === Automatic, 0.3 seedN,
		NumberQ[maxSeed], maxSeed, 
		maxSeed === All, seedN];
	seeds = SparseArray[stop]["NonzeroPositions"];
	seedN = Length@seeds;
	(*for randomization where maxSeeds > seeds be sure to fill homogeneously*)
	seeds = Flatten[RandomSample[seeds, #] & /@ Join[ConstantArray[seedN, Quotient[maxSeed, seedN]], {Mod[maxSeed, seedN]}], 1];
	seeds = # vox & /@ ToPackedArray@N[seeds + RandomReal[{-0.999, 0}, {maxSeed, 3}]];
	seedN = Length@seeds;

	(*start the tractography*)
	mon["Starting with "<>ToString[seedN]<>" seed points and step size "<>ToString[step]<>" mm"];

	(*check if parallel or normal computing is needed*)
	If[!OptionValue[Parallelization],
		(*normal tractography*)
		vecInt = MakeInt[tens, vox, int];
		stopInt = MakeInt[stop, vox, int];
		trFunc = TractFunc[#, step, {maxAng, maxStep, stopT}, {vecInt, stopInt, tractF, vecF}]&;

		{t1, tracts} = AbsoluteTiming@If[mon=!=List,
			ind = 0; Monitor[(ind++; trFunc[#]) & /@ seeds, ProgressIndicator[ind, {0, seedN}]],
			trFunc/@seeds];

		, (*parallel tractography*)
		mon["Starting parallel preparation"];
		tp = First@AbsoluteTiming[
			tens = RotateDimensionsRight[tens[[All, All, All, 1]]];
			DistributeDefinitions[tens, stop, vox, int, step, maxAng, maxStep, stopT, tractF, vecF]; 
			DistributeDefinitions[TractFunc, TractFuncI, MakeInt, EigVec, AlignVec, VecAng, Euler, RK2, RK2T, RK3, SSPRK3, RK4];

			(*Define int function on parallel kernels, see help distributeDefinitions*)
			(*vecInt = MakeInt[tens, vox, int];*)
			ParallelEvaluate[vecIntI = MakeInt[#, vox, int] & /@ tens];
			ParallelEvaluate[vecInt = Through[vecIntI[##]] &];
			ParallelEvaluate[stopInt = MakeInt[stop, vox, int]];
			ParallelEvaluate[trFunc = TractFunc[#, step, {maxAng, maxStep, stopT}, {vecInt, stopInt, tractF, vecF}]&];
		];
		mon["Parallel preparation took "<>ToString[Round[tp, .1]]];

		{t1, tracts} = AbsoluteTiming@ParallelMap[trFunc, seeds, ProgressReporting -> mon];
		ParallelEvaluate[Clear[vecInt, stopInt, trFunc, tens, stop]];
		ClearDistributedDefinitions[];
	];
	mon["Tractography took "<>ToString[Round[t1,.1]]<>" seconds ("<>ToString[Round[seedN/t1]]<>" tracts/s)"];
	mon["Checking tract lengths"];

	(*select only tracts within correct range and clip tracts that are longer*)
	{tracts, sel} = FilterTractLength[tracts, {minLength, maxLength}, "both"];
	seeds = Pick[seeds, sel, 1];

	(*output tracts move them to coordinates before cropping*)
	mon[ToString[Length[tracts]]<>" valid tracts with length "<>ToString[Round[step Mean[Length /@ tracts], 0.1]]<>"\[PlusMinus]"<>ToString[Round[step StandardDeviation[Length /@ tracts], 0.1]]<>" mm"];	
	MoveTracts[#, vox (crp[[;; ;; 2]] - 1)]& /@ {tracts, seeds}
]


(* ::Subsubsection::Closed:: *)
(*MakeInt*)


MakeInt[datI_, vox_, int_?IntegerQ] := Block[{dim, def, range, p, dat},
	p = {Floor[int/2] + 1, Ceiling[int/2]};
	dat = ArrayPad[datI, PadRight[{p, p, p}, ArrayDepth[datI], {0, 0}], 0];
	dim = Dimensions[dat][[;; 3]];
	range = Thread[{vox, vox (dim)}] - If[int === 0, 1, p[[1]] + .5] vox;
	def = 0. dat[[1, 1, 1]];
	def = If[ListQ[def], Flatten@def, def];
	With[{ex = def, flatDat = Flatten[dat, 3]}, 
		InterpolatingFunction[
			range, {5, If[ArrayDepth[dat] === 3, 6, 2], 0, 
			dim, {int, int, int} + 1, 0, 0, 0, 0, ex &, {}, {}, False}, 
			Range[range[[#, 1]], range[[#, 2]], vox[[#]]] & /@ {1, 2, 3}, 
			If[ArrayDepth[dat] === 3 && $VersionNumber >= 13.3, 
				{PackedArrayForm, Range[0, Length[flatDat]], flatDat}, 
				ToPackedArray@N@dat
			],
			{Automatic, Automatic, Automatic}
		]
	]
]


(* ::Subsubsection::Closed:: *)
(*TractFunc*)


TractFunc[loc0_?VectorQ, h_, stp_, fun_] := Block[{dir0, out},
	(*direction at start point in random direction*)
	dir0 = h Last[fun][First[fun]@@loc0, {0,0,1}];
	(*tracts go bi-directional from start with half step offset*)
	out = ToPackedArray@Join[
		Reverse@TractFuncI[{loc0 + dir0/2, dir0, h}, stp, fun], 
		TractFuncI[{loc0 - dir0/2, -dir0, h}, stp, fun]
	];
	(*make sure each tract has at least one point*)
	If[out === {}, {loc0}, out]
]


TractFuncI[{loci_, stepI_, h_}, {maxAng_, maxStep_, stop_}, {vecInt_, stopInt_, tractF_, vecF_}] := Block[{
		loc1 = loci, step0 = stepI, step1
	},
	step1 = tractF[loc1, step0, h, vecInt, vecF];
	Flatten[Last@Reap[Do[
		(*check for stop*)
		If[stopInt @@ loc1 < stop || VecAng[step0, step1] > maxAng || Norm[step1] < 0.8 h, 
			Break[], Sow[loc1]];
		(*Update location*)
		loc1 = loc1 + step1;
		step0 = step1;
		step1 = tractF[loc1, step0, h, vecInt, vecF];
	, maxStep]], 1]
];


(* ::Subsubsection::Closed:: *)
(*VecAng*)


VecAng = Compile[{{v1, _Real, 1}, {v2, _Real, 1}}, Block[{n1 = Norm[v1], n2 = Norm[v2]},
	If[n1 === 0. || n2 === 0.,90., 180./Pi ArcCos[Min[1., Max[-1., Dot[v1, v2] / (n1 n2)]]]]
], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*Euler*)


Euler[y_, v_, h_, int_, vec_] := Block[{k1},
	k1 = h vec[int@@(y), v];
	k1
]


(* ::Subsubsection::Closed:: *)
(*RK2*)


RK2[y_, v_, h_, int_, vec_] := Block[{k1, k2},
	k1 = h vec[int@@(y), v];
	k2 = h vec[int@@(y + k1/2), v];
	k2
]


(* ::Subsubsection::Closed:: *)
(*RK2T*)


RK2T[y_, v_, h_, int_, vec_] := Block[{k1, k2},
	k1 = h vec[int@@(y), v];
	k2 = h vec[int@@(y + k1), v];
	k1/2 + k2/2
]


(* ::Subsubsection::Closed:: *)
(*RK3*)


RK3[y_, v_, h_, int_, vec_] := Block[{k1, k2, k3},
	k1 = h vec[int@@(y), v];
	k2 = h vec[int@@(y + k1/3), v];
	k3 = h vec[int@@(y + 2/3 k2), v];
	k1/4 + 3/4 k3
]


SSPRK3[y_, v_, h_, int_, vec_] := Block[{k1, k2, k3},
    k1 = h vec[int@@(y), v];
    k2 = h vec[int@@(y + k1), v];
    k3 = h vec[int@@(y + k1/4 + k2/4), v];
    k1/6 + k2/6 + 2/3 k3
]


(* ::Subsubsection::Closed:: *)
(*RK4*)


RK4[y_, v_, h_, int_, vec_] := Block[{k1, k2, k3, k4},
	k1 = h vec[int@@(y), v];
	k2 = h vec[int@@(y + k1/2), v];
	k3 = h vec[int@@(y + k2/2), v];
	k4 = h vec[int@@(y + k3), v];
	k1/6 + k2/3 + k3/3 + k4/6
]


(* ::Subsubsection:: *)
(*EigVec*)


(*Solves the cubic equation analytically using the characteristic polynomial. This is an exact method.*)
(*other possible methods could have been power iterations or newtons methods, both are iterative and are not faster than the analytical*)
EigVec = Compile[{{tens, _Real, 1}, {vDir, _Real, 1}}, Block[{
		dxx, dyy, dzz, dxy, dxz, dyz, dxy2, dxz2, dyz2, 
		i1, i2, i3, i, v, s, v2, l1, m11,
		m22, m33, c12, c13, c23, n12, n13, n23, 
		norm, vec
	},

	(*method https://doi.org/10.1016/j.mri.2009.10.001*)
	(*Extract tensor components*)
	{dxx, dyy, dzz, dxy, dxz, dyz} = 1000. tens;
	(*only negative eigenvalues or zero tensor*)
	If[Total[{dxx, dyy, dzz}] < 10.^-16, Return[{0., 0., 0.}]];
	
	(*tensor invariants*)
	{dxy2, dxz2, dyz2} = {dxy, dxz, dyz}^2;
	i1 = dxx + dyy + dzz;
	i2 = dxx dyy + dxx dzz + dyy dzz - dxy2 - dxz2 - dyz2;
	i3 = dxx dyy dzz + 2 dxy dxz dyz - dzz dxy2 - dyy dxz2 - dxx dyz2;

	(*Use trigonometric solution for the largest eigenvalue only if v > 0*)
	i = i1/3;
	v = i^2 - i2/3;
	If[v <= 10.^-16, Return[{0., 0., 0.}]];
	v2 = Sqrt[v];
	s = i^3 - (i1 i2)/6 + i3/2;
	l1 = i + 2 v2 Cos[ArcCos[Min[1., Max[-1., s/(v v2)]]]/3];

	(*rows of (tensor-l1 I):{m11,dxy,dxz},{dxy,m22,dyz},{dxz,dyz,m33}*)
	{m11, m22, m33} = {dxx, dyy, dzz} - l1;
	(*cross products of each row pair; pick the largest norm one for robustness*)
	c12 = {dxy dyz - dxz m22, dxz dxy - m11 dyz, m11 m22 - dxy2};
	c13 = {dxy m33 - dxz dyz, dxz2 - m11 m33, m11 dyz - dxy dxz};
	c23 = {m22 m33 - dyz2, dyz dxz - dxy m33, dxy dyz - m22 dxz};
	n12 = c12 . c12; n13 = c13 . c13; n23 = c23 . c23;
	vec = Which[n12 >= n13 && n12 >= n23, c12, n13 >= n23, c13, True, c23];

	(*normalize the vector and align with the incoming direction*)
	norm = Norm[vec];
	If[norm < 2 10.^-16, Return[{0., 0., 0.}]];
	vec = vec / norm;
	Sign[Sign[Dot[vDir, vec]] + 0.01] vec
], RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection:: *)
(*AlignVec*)


AlignVec = Compile[{{vec, _Real, 1}, {vDir, _Real, 1}},
	Sign[Sign[Dot[vDir, vec]] + 0.01] vec
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsection::Closed:: *)
(*FindTensorPermutation*)


Options[FindTensorPermutation] = {
	FiberLengthRange -> {20, 500},
	FiberAngle -> 30,
	InterpolationOrder -> 0,
	StopThreshold -> 0.5,
	StepSize -> Automatic,
	TractMethod -> "Euler",
	MaxSeedPoints -> 500
};

SyntaxInformation[FindTensorPermutation] = {"ArgumentsPattern" -> {_, _, _., OptionsPattern[]}};

FindTensorPermutation[tensor_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, opts : OptionsPattern[]] := FindTensorPermutation[tensor, vox, {0. First@tensor, {0., 1.}}, opts]

FindTensorPermutation[tensor_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, {par_?ArrayQ, {min_?NumberQ, max_?NumberQ}}, opts : OptionsPattern[]] := FindTensorPermutation[tensor, vox, {{par, {min, max}}}, opts]

FindTensorPermutation[tens_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, stop_, opts : OptionsPattern[]] := Block[{
		tracts, perms, flips, lengths, i, j, pl
	},
	perms = {{"x", "y", "z"}, {"x", "z", "y"}, {"y", "x", "z"}, {"y","z", "x"}, {"z", "x", "y"}, {"z", "y", "x"}};
	flips = {{1, 1, 1}, {-1, 1, 1}, {1, -1, 1}, {1, 1, -1}};

	Module[{ind = {1, 1}},
	PrintTemporary[Dynamic[{ind, flips[[ ind[[1]] ]], perms[[ ind[[2]] ]] } ]];
	lengths = Table[
		ind = {i, j};
		tracts = First@FiberTractography[tens, vox, stop, 
			TractMonitor -> False, TensorFlips -> flips[[i]], TensorPermutations -> perms[[j]], 
			Parallelization -> False,
			(Sequence[# -> OptionValue[#] & /@ FilterRules[Options[FiberTractography], 
				Options[FindTensorPermutation]][[All, 1]]])
		];
		N@Mean[Length /@ tracts]
	, {i, 1, 4}, {j, 1, 6}]
	];

	pl = ArrayPlot[lengths, ColorFunction -> "Rainbow", ImageSize -> 150, Frame -> True, 
		FrameTicks -> {{Thread[{Range[4], flips}], None},{None, Thread[{Range[6], Rotate[#, 90 Degree] & /@ perms}]}}];

	{i, j} = FirstPosition[lengths, Max[lengths]];
	{perms[[j]], flips[[i]], pl}
]


(* ::Subsection:: *)
(*Filter Tracts*)


(* ::Subsubsection::Closed:: *)
(*FilterTracts*)


Options[FilterTracts] = {FiberLengthRange -> {20, 500}}

SyntaxInformation[FilterTracts] = {"ArgumentsPattern" -> {_, _, _, _., OptionsPattern[]}};

FilterTracts[tracts_, tractsI_, select_, opts:OptionsPattern[]]:=FilterTracts[tracts, tractsI, None, select, opts]

FilterTracts[tracts_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, select_, opts:OptionsPattern[]]:= FilterTracts[tracts, tracts, vox, select, opts]

FilterTracts[tracts_, tractsI_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}|None, select_, opts:OptionsPattern[]] := FilterTractLength[
	SelectTracts[tracts,
		CombineROIs[{#[[1]], Switch[ToLowerCase[#[[2, 1]]],
			"through", SelectTractTroughVol,
			"within", SelectTractInVol,
			"partwithin", SelectTractPartInVol,
			"x" | "y" | "z", SelectTractTroughPlane
		][tractsI, If[StringLength[#[[2, 1]]] == 1, #[[2]], #[[2, 2]]], vox]} & /@ select]
	]
	, OptionValue[FiberLengthRange]
]


(* ::Subsubsection::Closed:: *)
(*SelectTracts*)


SelectTracts[tracts_, sel_] := ToPackedArray/@PartTracts[DeleteCases[Pick[tracts, Clip[Round@sel, {0, 1}], 1], {}]]


(* ::Subsubsection::Closed:: *)
(*PartTracts*)


PartTracts[tracts_] := Block[{tmp, sts, st}, 
	Select[Flatten[(
		tmp = #;
		sts = 1.25 Min[st = Norm /@ Differences[tmp]];
		tmp[[#[[1]] + 1 ;; #[[2]]]] & /@ Partition[Flatten[{0, Position[UnitStep[st - sts], 1], Length[tmp]}], 2, 1]
	) & /@ tracts, 1], Length[#] > 3 &]
]


(* ::Subsubsection::Closed:: *)
(*CombineROIs*)


CombineROIs[rois : {{_?StringQ, _?ListQ} ..}] := Block[{or, and, not},
	or = Select[rois, (ToLowerCase[#[[1]]]==="or") &][[All, 2]];
	or = If[or === {}, 1, Clip[Total[or], {0, 1}]];

	not = Select[rois, (ToLowerCase[#[[1]]]==="not") &][[All, 2]];
	not = 1 - If[not === {}, 0, Clip[Total[not], {0, 1}]];

	and = Select[rois, (ToLowerCase[#[[1]]]==="and") &][[All, 2]];
	and = If[and === {}, 1, Clip[Times @@ and, {0, 1}]];

	Times @@ {or, and, not}
]


(* ::Subsubsection::Closed:: *)
(*SelectTractTroughPlane*)


SelectTractTroughPlane[tracts_, {dir_, slice_}, None]:= SelectTractTroughPlane[tracts, {dir, slice}, {1, 1, 1}]

SelectTractTroughPlane[tracts_, {dir_, slice_}, vox:{_?NumberQ,_?NumberQ,_?NumberQ}]:= SelectTractTroughPlaneV@@Switch[ToLowerCase[dir],
	"x", {tracts[[All, All, 3]], slice vox[[3]] - 0.5},
	"y", {tracts[[All, All, 2]], slice vox[[2]] - 0.5},
	"z", {tracts[[All, All, 1]], slice vox[[1]] - 0.5}
];


SelectTractTroughPlaneV = Compile[{{tract, _Real, 1}, {val, _Real, 0}},
	Boole[0 < Total[UnitStep[tract - val]] < Length[tract]], 
RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*SelectTractTroughVol*)


SelectTractTroughVol[tracts_, roi_, None]:= SelectTractTroughVolC[PadROI[roi], tracts]

SelectTractTroughVol[tracts_, roi_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}]:= SelectTractTroughVolV[PadROI[roi], tracts, vox]


SelectTractTroughVolC = Compile[{{roi, _Integer, 3}, {tract, _Integer, 2}},
	Max[Part[roi, #[[1]], #[[2]], #[[3]]] & /@ tract], 
RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


SelectTractTroughVolV = Compile[{{roi, _Integer, 3}, {tract, _Real, 2}, {vox, _Real, 1}},
	Max[Part[roi, #[[1]], #[[2]], #[[3]]] & /@ Transpose[Ceiling[Transpose[tract]/vox]]], 
RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*SelectTractInVol*)


SelectTractInVol[tracts_, roi_, None]:= SelectTractInVolC[PadROI[roi], tracts]

SelectTractInVol[tracts_, roi_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}]:= SelectTractInVolV[PadROI[roi], tracts, vox]


SelectTractInVolC = Compile[{{roi, _Integer, 3}, {tract, _Integer, 2}},
	Floor[Total[Part[roi, #[[1]], #[[2]], #[[3]]] & /@ tract] / Length[tract]]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


SelectTractInVolV = Compile[{{roi, _Integer, 3}, {tract, _Real, 2}, {vox, _Real, 1}},
	Floor[Total[Part[roi, #[[1]], #[[2]], #[[3]]] & /@ Transpose[Ceiling[Transpose[tract]/vox]]]/Length[tract]]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*SelectTractPartInVol*)


SelectTractPartInVol[tracts_, roi_]:= SelectTractPartInVolC[PadROI[roi], tracts]

SelectTractPartInVol[tracts_, roi_, None]:= SelectTractPartInVolC[PadROI[roi], tracts]

SelectTractPartInVol[tracts_, roi_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}]:= SelectTractPartInVolV[PadROI[roi], tracts, vox]


SelectTractPartInVolC = Compile[{{roi, _Integer, 3}, {tract, _Integer, 2}},
	Part[roi, #[[1]], #[[2]], #[[3]]] & /@ tract
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


SelectTractPartInVolV = Compile[{{roi, _Integer, 3}, {tract, _Real, 2}, {vox, _Real, 1}},
	Part[roi, #[[1]], #[[2]], #[[3]]] & /@ Transpose[Ceiling[Transpose[tract]/vox]]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*PadROI*)


(*make sure tracts always fall withing roi			*)
PadROI[roi_] := Normal@PadRight[roi, Dimensions[roi] + 1, 0]


(* ::Subsection:: *)
(*PlotTracts*)


(* ::Subsubsection::Closed:: *)
(*PlotTracts*)


Options[PlotTracts] = {
	MaxTracts -> 2000, 
	ImageSize -> 600, 
	Method -> "line", 
	TractColoring -> "Direction",
	ColorFunction -> "SouthwestColors",
	Boxed -> True,
	TractSize -> 1,
	TractReduction -> 3,
	TractScaling -> "World",
	PerformanceGoal -> "Speed"
}

SyntaxInformation[PlotTracts] = {"ArgumentsPattern" -> {_, _., _., OptionsPattern[]}};

PlotTracts[file_String, opts : OptionsPattern[]] := PlotTracts[##, opts] & @@ ImportTracts[file][[1 ;; 3]]

PlotTracts[tracts_, voxI_, opts : OptionsPattern[]] := PlotTracts[tracts, voxI, 0, opts]

PlotTracts[tracts_, voxI_, dimI_, OptionsPattern[]] := Block[{
		range, vox, size, select, opts, col, plot, colOpt,
		met, plotRange, max, colFunction, colArray, scale, red, qual, scaleF, prim, prims
	},

	(*Graphics`RenderTiming*)
	SeedRandom[1234];

	(*select correct number of tracts and reduce coordinates*)
	{max, met, red} = OptionValue[{MaxTracts, Method, TractReduction}];
	If[met==="tube", max = Min[10000, max]];
	select = ToPackedArray/@RandomSample[tracts, Min[max, Length[tracts]]];
	If[IntegerQ[red], select = ResampleTracts[select, Max[{#, 3}]&/@Ceiling[Length/@select / red]]];

	(*calculated needed sizes ranges and scales*)
	scale = OptionValue[TractScaling];
	vox = Switch[scale, "World", {1,1,1}, _, Reverse@voxI];
	range = If[dimI === 0,
		Round[Reverse[MinMax /@ Transpose@Flatten[tracts, 1]]/vox],
		Reverse@Thread[{{0, 0, 0}, Switch[scale, "World", voxI dimI, _, dimI]}]];
	size = vox Flatten[Differences /@ range];

	(*get the tract vertex colors based on color function*)
	colOpt = OptionValue[TractColoring];
	{met, plotRange} = Which[
		Head[colOpt]===MaterialShading, {"Material", colOpt},
		StringQ[colOpt]||ArrayQ[colOpt], {colOpt, Automatic}, 
		Length[colOpt]===2, colOpt, 
		MemberQ[{Hue, RGBColor, GrayLevel, CMYKColor, LABColor, LCHColor, LUVColor, XYZColor}, Head[colOpt]], {"Color", RGBColor@colOpt},
		True, {"Direction", Automatic}
	];
	If[ArrayQ[met], colArray=met; met="Array"];

	colFunction = OptionValue[ColorFunction];
	col = Switch[met,
		"Direction", MakeDirectionColor[select],
		"Length", MakeLengthColor[select, {plotRange, colFunction}],
		"Angle", MakeAngleColor[select, {plotRange, colFunction}],
		"Array", MakeArrayColor[select, {plotRange, colFunction}, {colArray, voxI}],
		"Color", MakeConstantColor[select, plotRange],
		"Material",	None,
		_, White
	];

	(*make the plot*)
	qual = OptionValue[PerformanceGoal];
	opts = Sequence[{
		Method -> {"TubePoints" -> {Which[qual==="Quality", 7, qual==="Speed", 5, IntegerQ[qual], qual, True, 5], 2}}, 
		ImageSize -> OptionValue[ImageSize], Boxed -> OptionValue[Boxed], Axes -> OptionValue[Boxed],
		BoxRatios -> size, PlotRange -> range,
		SphericalRegion -> True, Lighting -> "ThreePoint", 
		Background -> Lighter@Gray,  LabelStyle -> Directive[{Bold, 16, White}]
	}];

	select = Reverse[select, 3];
	scaleF = Switch[scale, "World", # &, _, Scale[#, 1/vox, {0, 0, 0}] &];
	prim = Switch[OptionValue[Method], "tube", Tube[#1, OptionValue[TractSize], ##2] &, _, Line];
	(*tracts with one colour each are drawn as one primitive per colour, vertex colours render slowly*)
	prims = If[MemberQ[{"Color", "Length"}, met],
		KeyValueMap[{RGBColor @@ #1, prim[#2]} &, GroupBy[Transpose[{select, col[[All, 1]]}], Last -> First]],
		prim[select, VertexColors -> col]
	];
	plot = Graphics3D[Switch[OptionValue[Method],
		"tube", {If[met==="Material", plotRange, Nothing], CapForm["Butt"], JoinForm["Miter"], scaleF@prims},
		"line", scaleF@prims,
		_, $Failed
	], opts]
]


(* ::Subsubsection::Closed:: *)
(*MakeDirectionColor*)


MakeDirectionColor[tract : {{_?NumberQ, _?NumberQ, _?NumberQ} ..}] := Block[{dirs},
	dirs = Abs[Differences[tract]];
	ToPackedArray[Reverse[Normalize[#]]] & /@ Mean[{Prepend[dirs, dirs[[1]]], Append[dirs, dirs[[-1]]]}]
]

MakeDirectionColor[tracts : {_?ListQ ..}] := ToPackedArray[MakeDirectionColor /@ tracts]


(* ::Subsubsection::Closed:: *)
(*MakeLengthColor*)


MakeLengthColor[tracts_, {plotRange_, colFunction_}]:=Block[{len, col},
	len = FLengthC[tracts];
	len = Rescale[len, If[plotRange === Automatic, Quantile[len, {.05, 0.95}], plotRange]];
	col = ColorData[colFunction];

	ToPackedArray@MapThread[ToPackedArray[ConstantArray[#2 /. RGBColor -> List, Length@#1]]&, {tracts, col /@ len}]
];


(* ::Subsubsection::Closed:: *)
(*MakeAngleColor*)


MakeAngleColor[tracts_, {plotRange_, colFunction_}] := Block[{ang, col},
	ang = (Mean[{Prepend[#, #[[1]]], Append[#, #[[-1]]]}]) & /@TractAngle[tracts];
	ang = Rescale[ang, If[plotRange === Automatic, {0, 90}, plotRange]];
	col = ColorData[colFunction];

	ToPackedArray[ToPackedArray[(col /@ #) /. RGBColor -> List] & /@ ang]
];


(* ::Subsubsection::Closed:: *)
(*MakeArrayColor*)


MakeArrayColor[tract_, {plotRange_, colFunction_}, {dat_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}}] := Block[{vals, col},
	vals = GetTractValues[tract, dat, vox, InterpolationOrder -> 0];
	vals = Rescale[vals, If[plotRange === Automatic, Quantile[Flatten[vals], {.05, 0.95}], plotRange]];
	col = ColorData[colFunction];

	ToPackedArray[ToPackedArray[(col /@ #) /. RGBColor -> List] & /@ vals]
]


(* ::Subsubsection::Closed:: *)
(*MakeConstantColor*)


MakeConstantColor[tract_, plotRange_] := MakeConstantColor[tract, plotRange, True]

MakeConstantColor[tract_, plotRange_, rand_] := Block[{col},
	ToPackedArray[If[rand,
		col = Table[Blend[{Darker[plotRange,.2], plotRange, Lighter[plotRange,.2]}, x], {x, 0., 1., 1./10}] /. RGBColor -> List;
		ToPackedArray[ConstantArray[RandomChoice[col], Length@#1]] & /@ tract
		,
		col = plotRange /. RGBColor -> List;
		ToPackedArray[ConstantArray[col, Length@#1]] & /@ tract
	]]
]


(* ::Subsection::Closed:: *)
(*PlotSegmentedTracts*)


Options[PlotSegmentedTracts] := {
	MaxTracts -> 5000,
	FiberLengthRange -> {20, 500},
	Method -> "line",
	OutputForm -> "All",
	ImageSize->400,
	Monitor -> False,
	TractSize -> 1,
	ColorFunction -> "RomaO",
	PerformanceGoal -> "Quality",
	ContourOpacity -> 0.3,
	FittingOrder -> 3
}

SyntaxInformation[PlotSegmentedTracts] = {"ArgumentsPattern" -> {_, _, _, _, _., OptionsPattern[]}};

PlotSegmentedTracts[tracts_, segments_, dim_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, opts : OptionsPattern[]] := PlotSegmentedTracts[tracts, segments, None, dim, vox, opts]

PlotSegmentedTracts[tracts_, segmentIn_, bonesN_, dim_, vox:{_?NumberQ,_?NumberQ,_?NumberQ}, opts : OptionsPattern[]] := Block[{
		ntr, fran, type, segments, tractsF, tractsFI, ran, colListT, colListC, showF,
		ref, bone, muscle, tract, tracksSel, lengths, nTracts, sel, mon, size, output, colFunc,
		sizeT, qual, opa, ord
	},

	(*get options*)
	{ntr, fran, type, mon, size, output, colFunc, sizeT, qual, opa, ord} = OptionValue[{
		MaxTracts, FiberLengthRange, Method, Monitor, ImageSize, OutputForm, 
		ColorFunction, TractSize, PerformanceGoal, ContourOpacity, FittingOrder}];
	mon = If[mon, MonitorFunction, List];

	(*prepare data*)
	segments = Transpose@segmentIn;
	mon["Fitting tracts"];
	SeedRandom[1234];
	tractsF = RandomSample[tracts, Min[{5 ntr, Length@tracts}]];

	(*make colors*)
	ran = Range[Length@segments];
	Which[
		Head[colFunc] === MaterialShading,
		colListC = White;
		colListT = If[ListQ[colFunc[[1]]]&&AllTrue[colFunc[[1]], StringQ], 
			MaterialShading/@RandomChoice[colFunc[[1]], Length@segments], 
			ConstantArray[colFunc, Length@segments]
		];
		qual = "Speed";
		,
		Head[colFunc]===Function,
		SeedRandom[46578];
		colListT = colListC = Reverse[colFunc /@ Rescale[ran]][[RandomSample[ran]]];
		,
		True,
		SeedRandom[1234];
		colListT = colListC = Reverse[ColorData[colFunc] /@ Rescale[ran]][[RandomSample[ran]]];
	];

	(*reference environment*)
	mon["Making muscle iso volumes"];
	ref = PlotTracts[tractsF, vox, dim, MaxTracts -> 1, Method -> "line", TractColoring -> RGBColor[0, 0, 0, 0]];
	ref[[1]] = {};

	(*make the muscle contours*)
	muscle = If[colListC =!= None, Table[PlotContour[segments[[i]], vox, ContourOpacity -> opa, 
		ContourColor -> If[ColorQ[colListC], colListC, colListC[[i]]], 
		ContourSmoothRadius -> 2, ContourResolution -> 2], {i, ran}], Graphics3D[]];
	bone = If[bonesN =!= None, PlotContour[bonesN, vox, ContourOpacity -> 1, ContourColor -> Lighter@Gray, 
		ContourSmoothRadius -> 2, ContourResolution -> 2], Graphics3D[]];

	mon["Making per muscle tracts"];
	(*select the tracts per muscle and make fiber plots*)
	tractsFI = RescaleTractsC[tractsF, vox];
	tracksSel = FilterTracts[tractsF, tractsFI, {{"and", {"partwithin", #}}}, FiberLengthRange -> fran] & /@ segments;
	(*only fit if order is greater than 1*)
	If[ord > 0, tracksSel = If[#=!={} && ord>0, FitTracts[#, vox, dim, FittingOrder -> ord], {}]& /@ tracksSel];

	lengths = Length /@ tracksSel;
	nTracts = Round[ntr lengths/Total[lengths]];
	sel = UnitStep[nTracts - 11];
	tract = MapThread[If[#4 =!= 1, Graphics3D[],
		PlotTracts[#1, vox, dim, MaxTracts -> #2, Method -> type, TractSize -> sizeT, TractColoring -> #3, 
		TractReduction -> 5, PerformanceGoal -> "Speed"]
	] &, {tracksSel, nTracts, colListT, sel}];

	mon["Finalizing scenes"];
	showF = Show[ref, ##, ImageSize -> size, Axes -> False, Boxed -> False, ViewPoint -> {0., -1.5, 0.5}, 
		BaseStyle -> RenderingOptions -> {"3DRenderingMethod" -> If[qual==="Speed",  "HardwareDepthBuffer", Automatic]}
	] & @@ # &;

	Switch[output,
		"All", showF[{bone, tract, muscle}],
		"Groups", showF[{#}] & /@ {bone, tract, muscle},
		"Joined", showF[{bone, #}] & /@ Thread[{tract, muscle}],
		"Individual", {showF[{bone}], showF[{#}] & /@ tract, showF[{#}] & /@ muscle}
	]
]


(* ::Subsection::Closed:: *)
(*ImportTracts*)


(* ::Subsubsection::Closed:: *)
(*RegisterImport*)


ImportExport`RegisterImport["trk", 
	ImportTractsDefault, {}, 
	"AvailableElements" -> {"Tracts", "VoxelSize", "Dimensions", "Seeds"}, 
	"OriginalChannel" -> True
];


(* ::Subsubsection::Closed:: *)
(*ImportTracts*)


SyntaxInformation[ImportTracts] = {"ArgumentsPattern" -> {_}};

ImportTracts[] := ImportTracts[""]

ImportTracts[file_] := Block[{fileI},
	fileI = If[file == "",
		FileSelect["FileOpen", {"*.trk"}, "trk", WindowTitle -> "Select the trk file to import"],
		If[FileExistsQ[file], file, $Failed]
	];
	Import[fileI, "trk"]
]


(* ::Subsubsection::Closed:: *)
(*ImportTractsDefault*)


ImportTractsDefault[file_, ___] := Block[{stream, all, nTr, nTrLength, dim, vox, seeds, tracts},

	stream = OpenRead[file, BinaryFormat -> True];

	(*nDim, nVox, nSeed, nTrCoor*)
	all = BinaryReadList[stream, "Integer32", 4];

	(*the number of tracts and each tracts length*)
	nTr = First@BinaryReadList[stream, "Integer32", 1];
	nTrLength = BinaryReadList[stream, "Integer32", nTr];

	(*read the data*)
	{dim, vox, seeds, tracts} = DynamicPartition[BinaryReadList[stream, "Real32", Total[all]], all];

	(*partition the seeds*)
	seeds = Partition[seeds, 3];
	tracts = DynamicPartition[Partition[tracts, 3], nTrLength];
	Close[stream];

	(*give the output*)
	{tracts, vox, Round[dim], seeds}
]


(* ::Subsection::Closed:: *)
(*ExportTracts*)


(* ::Subsubsection::Closed:: *)
(*RegisterExport*)


ImportExport`RegisterExport["trk",
	ExportTractsDefault,
	"DefaultElement" -> {"Tracts", "VoxelSize", "Dimensions", "Seeds"},
	"AvailableElements" -> {"Tracts", "VoxelSize", "Dimensions", "Seeds"},
	"OriginalChannel" -> True
];


(* ::Subsubsection::Closed:: *)
(*ExportTracts*)


SyntaxInformation[ExportTracts] = {"ArgumentsPattern" -> {_, _., _., _., _.}};

ExportTracts[tracts : {_?ListQ ..}] := ExportTracts["", tracts, {0, 0, 0}, {0, 0, 0}, {}]

ExportTracts[tracts : {_?ListQ ..}] := ExportTracts["", tracts, {0, 0, 0}, {0, 0, 0}, {}]

ExportTracts[tracts : {_?ListQ ..}, vox : {_?NumberQ, _?NumberQ, _?NumberQ}] := ExportTracts["", tracts, vox, {0, 0, 0}, {}]

ExportTracts[tracts : {_?ListQ ..}, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, dim : {_?NumberQ, _?NumberQ, _?NumberQ}] := ExportTracts["", tracts, vox, dim, {}]

ExportTracts[tracts : {_?ListQ ..}, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, dim : {_?NumberQ, _?NumberQ, _?NumberQ}, seeds_?ListQ] := ExportTracts["", tracts, vox, dim, seeds]

ExportTracts[file_?StringQ, tracts : {_?ListQ ..}] := ExportTracts[file, tracts, {0, 0, 0}, {0, 0, 0}, {}]

ExportTracts[file_?StringQ, tracts : {_?ListQ ..}, vox : {_?NumberQ, _?NumberQ, _?NumberQ}] := ExportTracts[file, tracts, vox, {0, 0, 0}, {}]

ExportTracts[file_?StringQ, tracts : {_?ListQ ..}, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, dim : {_?NumberQ, _?NumberQ, _?NumberQ}] := ExportTracts[file, tracts, vox, dim, {}]

ExportTracts[file_?StringQ, tracts : {_?ListQ ..}, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, dim : {_?NumberQ, _?NumberQ, _?NumberQ}, seeds_?ListQ] := Block[{fileOut},
	fileOut = If[file == "",
		FileSelect["FileSave", {"*.trk"}, "trk", WindowTitle -> "Select the destination file"],
		ConvertExtension[file, ".trk"]
	];

	Export[fileOut, {tracts, vox, dim, seeds}, {"trk", {"Tracts", "VoxelSize", "Dimensions", "Seeds"}}]
]


(* ::Subsubsection::Closed:: *)
(*ExportTractsDefault*)


ExportTractsDefault[file_, rule_, ___] := Block[{
		tracts, vox, dim, seeds, stream, nDim, nVox, nSeed, nTr, nTrCoor, nTrLength
	},

	{tracts, vox, dim, seeds} = {"Tracts", "VoxelSize", "Dimensions", "Seeds"} /. rule;

	(*voxel size and dimensions*)
	nDim = If[dim =!= {0, 0, 0}, 3, 0];
	nVox = If[vox =!= {0, 0, 0}, 3, 0];
	(*Number of seed coordinates*)
	nSeed = 3 Length[seeds];
	(*number of tracts tracts coordinates and tract lengths*)
	nTr = Length[tracts];
	nTrLength = Length /@ tracts;
	nTrCoor = 3 Total[nTrLength];

	(*open the stream*)
	stream = OpenWrite[file, BinaryFormat -> True];
	(*how to partition the stream*)
	BinaryWrite[stream, Flatten@{nDim, nVox, nSeed, nTrCoor, nTr, nTrLength}, "Integer32"];
	(*Write the data*)
	BinaryWrite[stream, Flatten@{dim, vox, seeds, tracts}, "Real32"];
	(*close the stream*)
	Close[stream];
]


(* ::Subsection::Closed:: *)
(*ExportTCK*)


SyntaxInformation[ExportTCK] = {"ArgumentsPattern" -> {_, _, _, _., _.}};

ExportTCK[file_, tractsI_, vox_, dim_] := ExportTCK[file, tractsI, vox, dim, None]

ExportTCK[file_, tractsI_, vox_, dim_, aff_] := Block[{wlType, bo, count, hdr, off, header, offI, mat},
	{wlType, bo} = {"Real32", -1};

	(*from the tract coordinates to the world*)
	mat = TractWorldMatrix[vox, dim, aff];
	count = Length@tractsI;

	hdr = StringJoin[
		"mrtrix tracks\n",
		"count: ", ToString[count], "\n",
		"datatype: ", ToTCKDatatype[wlType, bo], "\n",
		"voxel_sizes: (" <> StringRiffle[ToString /@ vox, " "] <> ")\n",
		"voxel_order: RAS\n",
		"dimensions: [" <> StringRiffle[ToString /@ dim, " "] <> "]\n",
		"file: . ", ToString[#], "\n",
		"END\n"
	] &;

	off = 0;
	While[True,
		header = hdr[off];
		offI = StringLength[header];
		If[offI === off, Break[], off = offI]
	];

	WriteTCK[file, TransformTracts[tractsI, mat], header]
]


ExportTCK[file_, tractsI_, headerI_?AssociationQ] := Block[{header},
	header = StringJoin["mrtrix tracks\n", StringRiffle[
		StringRiffle[{#[[1]], #[[2]]}, ": "] & /@ Thread[{Keys[headerI], Values[headerI]}], "\n"
	], "\nEND\n"];

	ExportTCK[file, tractsI, header]
]


ExportTCK[file_, tractsI_, header_?StringQ] := Block[{hdr, mat},
	(*from the tract coordinates to the world with vox and dim of the header*)
	hdr = TCKHeader[header];
	mat = TCKMatrix[TCKHeaderList[hdr, "voxel_sizes"], TCKHeaderList[hdr, "dimensions"], None];
	WriteTCK[file, TransformTracts[tractsI, mat], header]
]


(* ::Subsubsection::Closed:: *)
(*WriteTCK*)


WriteTCK[file_, tracts_, header_] := Block[{tractsOut, wlType, bo, stream},
	(*tracts separated by NaN and closed by Inf*)
	tractsOut = Flatten[Append[Riffle[tracts, ConstantArray[{{Indeterminate, Indeterminate, Indeterminate}}, Length[tracts] - 1]],
		{{Indeterminate, Indeterminate, Indeterminate}, {Infinity, Infinity, Infinity}}], 1];

	(*write header and points*)
	{wlType, bo} = FromTCKDatatype@Last@StringSplit[First@StringCases[header, "datatype: " ~~ WordCharacter ..]];
	stream = OpenWrite[file, BinaryFormat -> True];
	WriteString[stream, header];
	BinaryWrite[stream, N@Flatten@tractsOut, wlType, ByteOrdering -> bo];
	Close[stream];
]


(* ::Subsection::Closed:: *)
(*ImportTCK*)


SyntaxInformation[ImportTCK] = {"ArgumentsPattern" -> {_, _., _., _.}};

ImportTCK[file_] := ImportTCK[file, Automatic, Automatic, None]

ImportTCK[file_, vox_, dim_] := ImportTCK[file, vox, dim, None]

ImportTCK[file_, voxI_, dimI_, aff_] := Block[{stream, header, type, bo, tracts, parts, vox, dim, off, mat},

	(*read the file*)
	stream = OpenRead[file, BinaryFormat -> True];

	(*import header*)
	header = TCKHeader@NestWhile[StringJoin[#, Read[stream, Character]] &, "", StringFreeQ[#, "END\n"] &];

	(*get data type, start of the data and read binary*)
	{type, bo} = FromTCKDatatype[header["datatype"]];
	off = ToExpression[Last@StringSplit[Lookup[header, "file", ". 0"]]];
	If[IntegerQ[off] && off > 0, SetStreamPosition[stream, off]];
	tracts = BinaryReadList[stream, type, ByteOrdering -> bo];
	Close[stream];

	(*partition data into tracts of world {x, y, z}*)
	tracts = Partition[tracts, 3];
	parts = Flatten[Position[tracts, {Indeterminate, Indeterminate, Indeterminate}]];
	tracts = Drop[#, -1] & /@ DynamicPartition[tracts, Prepend[Differences[parts], First@parts]];

	(*vox and dim from the input or the header*)
	{vox, dim} = MapThread[If[#1 === Automatic, TCKHeaderList[header, #2], #1] &, {{voxI, dimI}, {"voxel_sizes", "dimensions"}}];

	(*from the world to the tract coordinates, else only {x, y, z} to {z, y, x}*)
	mat = TCKMatrix[vox, dim, aff];
	If[mat === tckSwap, Message[ImportTCK::geo]];

	{TransformTracts[tracts, Inverse[mat]], vox, header}
]


(* ::Subsubsection::Closed:: *)
(*TCKMatrix*)


tckSwap = N@{{0, 0, 1, 0}, {0, 1, 0, 0}, {1, 0, 0, 0}, {0, 0, 0, 1}};

TCKMatrix[vox_, dim_, aff_] := If[MatrixQ[aff] || (VectorQ[vox, NumericQ] && VectorQ[dim, NumericQ]),
	TractWorldMatrix[vox, dim, aff],
	tckSwap
]


(* ::Subsubsection::Closed:: *)
(*TCKHeader*)


TCKHeader[str_] := Association[Rule @@ StringSplit[#, ": ", 2] & /@ StringSplit[str, "\n"][[2 ;; -2]]]


(* ::Subsubsection::Closed:: *)
(*TCKHeaderList*)


TCKHeaderList[header_, key_] := If[KeyExistsQ[header, key],
	ToExpression[StringReplace[header[key], {"[" -> "{", "]" -> "}", " " -> ",", "(" -> "{", ")" -> "}"}]],
	None
]


FromTCKDatatype[str_String] := Block[{s = ToLowerCase[str]}, 
	Which[
		StringContainsQ[s, "float32"] && StringContainsQ[s, "le"], {"Real32", -1}, 
		StringContainsQ[s, "float32"] && StringContainsQ[s, "be"], {"Real32", 1}, 
		StringContainsQ[s, "float64"] && StringContainsQ[s, "le"], {"Real64", -1}, 
		StringContainsQ[s, "float64"] && StringContainsQ[s, "be"], {"Real64", 1}, 
		True, {"Real32", -1}
	]
];


ToTCKDatatype[type_String, byteOrder_Integer : -1] := Which[
	type === "Real32" && byteOrder == -1, "Float32LE", 
	type === "Real32" && byteOrder == 1, "Float32BE", 
	type === "Real64" && byteOrder == -1, "Float64LE", 
	type === "Real64" && byteOrder == 1, "Float64BE",
	True, "Float32LE"
];


(* ::Subsection::Closed:: *)
(*ExportTrackVis*)


SyntaxInformation[ExportTrackVis] = {"ArgumentsPattern" -> {_, _, _, _, _.}};

ExportTrackVis[file_, tracts_, vox_, dim_] := ExportTrackVis[file, tracts, vox, dim, None]

ExportTrackVis[file_, tracts_, vox_, dim_, aff_] := Block[{n, voxN, ind, ras, mat, ord, ax, stream, wr},
	(*nii order {x, y, z} and its voxel index*)
	n = {dim[[-1]], dim[[-2]], dim[[1]]};
	voxN = Reverse[vox];
	ind = QMRITools`NiftiTools`Private`NiiIndexMatrix[n[[1 ;; 2]], True];

	(*voxel to world as in the nii header*)
	ras = TractAffine[vox, dim, aff] . Inverse[ind];

	(*from the tract coordinates to voxmm, the corner of the first voxel at 0*)
	mat = DiagonalMatrix[Append[voxN, 1]];
	mat[[1 ;; 3, 4]] = voxN/2;
	mat = mat . ind . TractIndexMatrix[vox];

	(*voxel order from the largest world component of each axis*)
	ord = StringJoin@Table[
		ax = Last@Ordering[Abs[ras[[1 ;; 3, i]]]];
		{{"R", "L"}, {"A", "P"}, {"S", "I"}}[[ax, If[ras[[ax, i]] > 0, 1, 2]]]
	, {i, 3}];

	(*write the 1000 byte header, little endian*)
	stream = OpenWrite[ConvertExtension[file, ".trk"], BinaryFormat -> True];
	wr = BinaryWrite[stream, #1, #2, ByteOrdering -> -1] &;
	wr[Append[ToCharacterCode["TRACK"], 0], "Integer8"];
	wr[n, "Integer16"];
	wr[voxN, "Real32"];
	wr[{0, 0, 0}, "Real32"];
	wr[0, "Integer16"];
	wr[ConstantArray[0, 200], "Integer8"];
	wr[0, "Integer16"];
	wr[ConstantArray[0, 200], "Integer8"];
	wr[Flatten[ras], "Real32"];
	wr[ConstantArray[0, 444], "Integer8"];
	wr[Append[ToCharacterCode[ord], 0], "Integer8"];
	wr[ConstantArray[0, 4], "Integer8"];
	wr[ConstantArray[0, 6], "Real32"];
	wr[ConstantArray[0, 8], "Integer8"];
	wr[{Length[tracts], 2, 1000}, "Integer32"];

	(*write each tract as number of points and voxmm points*)
	(
		wr[Length[#], "Integer32"];
		wr[Flatten[#], "Real32"]
	) & /@ TransformTracts[tracts, mat];
	Close[stream];
]


(* ::Subsection::Closed:: *)
(*ImportTrackVis*)


SyntaxInformation[ImportTrackVis] = {"ArgumentsPattern" -> {_}};

ImportTrackVis[file_] := Block[{stream, rd, id, n, voxN, nSc, nPr, ras, hdr, ints, flts, str, starts, fx, ind, mat, aff, tracts},
	stream = OpenRead[file, BinaryFormat -> True];
	rd = BinaryReadList[stream, #1, #2, ByteOrdering -> -1] &;

	(*check the file*)
	id = FromCharacterCode[rd["Integer8", 5]];
	SetStreamPosition[stream, 996];
	hdr = rd["Integer32", 1];
	If[id =!= "TRACK" || hdr =!= {1000},
		Close[stream];
		Message[ImportTrackVis::hdr, file];
		Return[$Failed, Block]
	];

	(*read the header*)
	SetStreamPosition[stream, 6];
	n = rd["Integer16", 3];
	voxN = rd["Real32", 3];
	SetStreamPosition[stream, 36];
	nSc = First@rd["Integer16", 1];
	SetStreamPosition[stream, 238];
	nPr = First@rd["Integer16", 1];
	SetStreamPosition[stream, 440];
	ras = Partition[rd["Real32", 16], 4];

	(*read the tracts as integers and reals*)
	SetStreamPosition[stream, 1000];
	ints = BinaryReadList[stream, "Integer32", ByteOrdering -> -1];
	SetStreamPosition[stream, 1000];
	flts = BinaryReadList[stream, "Real32", ByteOrdering -> -1];
	Close[stream];

	(*start of each tract, points with scalars and properties*)
	str = 3 + nSc;
	starts = Most@NestWhileList[# + 1 + str ints[[#]] + nPr &, 1, # <= Length[ints] &];
	tracts = Partition[flts[[# + 1 ;; # + str ints[[#]]]], str][[All, 1 ;; 3]] & /@ starts;

	(*voxel order of the imported data, x flipped as ImportNii*)
	fx = If[ras[[4, 4]] == 0, True, ras[[1, 1]] > -10^-10];
	ind = QMRITools`NiftiTools`Private`NiiIndexMatrix[n[[1 ;; 2]], fx];
	aff = If[ras[[4, 4]] == 0, None, N[ras . ind]];

	(*from voxmm to the tract coordinates*)
	mat = DiagonalMatrix[Append[voxN, 1]];
	mat[[1 ;; 3, 4]] = voxN/2;
	mat = Inverse[mat . ind . TractIndexMatrix[Reverse[voxN]]];

	{TransformTracts[tracts, mat], Reverse[voxN], Reverse[n], aff}
]


(* ::Subsection::Closed:: *)
(*Tract coordinates*)


(* ::Subsubsection::Closed:: *)
(*TractIndexMatrix*)


TractIndexMatrix[vox_] := Block[{mat},
	(*tract mm to the array index, voxel k centred at (k - 1/2) vox*)
	mat = DiagonalMatrix[Append[1/vox, 1]];
	mat[[1 ;; 3, 4]] = 1/2;
	N[mat]
]


(* ::Subsubsection::Closed:: *)
(*TractWorldMatrix*)


TractWorldMatrix[vox_, dim_, aff_] := TractAffine[vox, dim, aff] . TractIndexMatrix[vox]


(* ::Subsubsection::Closed:: *)
(*TractAffine*)


TractAffine[vox_, dim_, aff_] := If[aff === None, GeometryDefault[dim, vox], aff]


(* ::Subsubsection::Closed:: *)
(*TransformTracts*)


TransformTracts[tracts_, mat_] := Block[{rot, off},
	(*affine transform of all tract points*)
	rot = Transpose[mat[[1 ;; 3, 1 ;; 3]]];
	off = mat[[1 ;; 3, 4]];
	ToPackedArray[N[# . rot + ConstantArray[off, Length[#]]]] & /@ tracts
]


(* ::Section:: *)
(*End Package*)


End[]

EndPackage[]
