(* ::Package:: *)

(* ::Title:: *)
(*QMRITools MuscleBidsTools*)


(* ::Subtitle:: *)
(*Written by: Martijn Froeling, PhD*)
(*m.froeling@gmail.com*)


(* ::Section:: *)
(*Begin Package*)


BeginPackage["QMRITools`MuscleBidsTools`", Join[{"Developer`"}, 
	Complement[QMRITools`$Contexts, {"QMRITools`MuscleBidsTools`"}]]];


(* ::Section:: *)
(*Usage Notes*)


(* ::Subsection::Closed:: *)
(*Functions*)


ImportJSON::usage = 
"ImportJSON[file] imports a JSON file as rawJSON."

GetJSONPosition::usage = 
"GetJSONPosition[{json..}, {{key, value}..}] gets the position from a list of JSON association lists where keys have the given value.
GetJSONPosition[{json..}, {{key, value}..}, sortKey] same but finally sorts the positions for the value of the sortKey."

MergeJSON::usage = 
"MergeJSON[{json..}] merges a list of JSON association lists where duplicate keys with the same values are removed and duplicate keys with different values are merged."


SelectSubjects::usage = 
"SelectSubjects[dir] selects the subjects in the given data directory which has a config file.
SelectSubjects[dir, Dynamic[sel]] does the same but stores the selected subjects in the variable sel.
A click selects or deselects a subject, shift click selects all subjects from the last clicked one to this one."

ViewConfig::usage =
"ViewConfig[config] shows a config file for Muscle Bids processing.
ViewConfig[folder] same but imports the config file from the given folder.
ViewConfig[\"default\"] shows the default config."

ViewProtocolNames::usage =
"ViewProtocolNames[folder] shows the protocol names in the radData folder specified by the config file with
the series number and protocol name from the json files in the raw folders for each subject and session.
Duplicate protocol names are highlighted and can be shown only using the checkbox. The config file only needs to define the folders."

GetProtocolNames::usage =
"GetProtocolNames[config, subs] gets the list of protocol names in the specified subject folder."

CheckConfigLabels::usage =
"CheckConfigLabels[dir] checks for each subject and session if the protocol names that are defined as Label in the config
file in dir are present. Missing labels are highlighted and can be shown only using the checkbox.
Only subjects in the rawData folder are shown, so run it after BidsDcmToNii.
CheckConfigLabels[dir, subs] does the same for the subjects subs."

CheckCustomConfigs::usage =
"CheckCustomConfigs[dir] lists for each subject that has a custom config, the settings that differ from the config file in dir, one row per setting.
It also checks that the custom config was carried along by the steps: the copy in a later stage that is missing, unreadable or different from the first copy is highlighted.
The stages are checked from the source folder via rawData and derivedData to mergeData. Subjects without a custom config are not shown.
The option ProcessSubjects limits the subjects."

CheckBidsOutput::usage =
"CheckBidsOutput[dir, step] checks for each subject if the output expected from the config file in dir is present after the given step.
Currently step can be \"Convert\", which checks for each Label if the json and nii files are present in the rawData folder.
Missing files are highlighted and can be shown only using the checkbox."

MuscleBidsConfig::usage =
"MuscleBidsConfig[dir] shows the config of the config file in dir and its checks as tabs: ViewConfig, CheckCustomConfigs, CheckConfigLabels and ViewProtocolNames.
The data is scanned when the function is called, the Reload buttons scan again. The option ProcessSubjects is passed on."

MuscleBidsCheck::usage =
"MuscleBidsCheck[dir] shows CheckBidsOutput and ManageCheckFiles for the config file in dir as tabs, the checks of the processing steps.
The Report tab exports the problems of a step, or of all steps, as md or pdf report.
The data is scanned when the function is called, the Reload buttons scan again. The options ProcessSubjects and BidsOutputImages are passed on."

MuscleBidsReport::usage =
"MuscleBidsReport[dir, step, file] writes the problem report of the config file in dir to file, for the step or for all steps when step is \"All\".
The steps are \"Protocol names\", \"Config labels\", \"Convert\", \"Custom configs\", \"Process\", \"Merge\", \"Segment\", \"Tractography\" and \"Analysis\".
Problems are grouped by class: error, unreadable, missing, duplicate and outdated. The extension of file selects the format, \".md\" or \".pdf\".
The options are ProcessSubjects to limit the subjects and BidsOutputImages to define the expected Analysis images. Returns the full path of file."

MuscleBidsSummary::usage =
"MuscleBidsSummary[dir, step] gives the number of problems per class of the config file in dir, for the step or for all steps when step is \"All\", without writing a report.
The steps and classes are those of MuscleBidsReport. Returns an association with \"ConfigOK\", \"Subjects\", \"Checked\", the steps that could be checked, \"Files\", per step the number of expected check files, and \"Counts\", per step the number of problems per class.
The options are ProcessSubjects to limit the subjects and BidsOutputImages to define the expected Analysis images."

CheckBidsSubjects::usage =
"CheckBidsSubjects[dir, subs] gives for each subject name in subs the sessions it selects in the dicom folders and the rawData folder of the config file in dir, as sub-x_ses-y names, or an empty list when it selects none.
The names are those of ProcessSubjects, for example the dicom folder name 001_1 or sub-001_ses-1. A name without session selects session 001.
CheckBidsSubjects[dir, All] gives all sessions with the key All."

ManageCheckFiles::usage =
"ManageCheckFiles[dir] shows per processing step the check files expected from the config file in dir and their status.
Selected check files can be deleted such that the next run of that step processes the data again. Reload scans again.
The options are ProcessSubjects to limit the subjects and BidsOutputImages to define the expected Analysis images."

MuscleBidsGUI::usage =
"MuscleBidsGUI[] opens a window to select a study folder and run the Muscle Bids processing steps for the config file in it, with the options of each step and the subjects to process.
MuscleBidsGUI[dir] same but opens the study in dir.
The window has its own kernel, with BidsNewWindow -> False the GUI is shown in the notebook.
The ticked steps run one after the other in pipeline order, after a confirm dialog. A crash, a failed step or Stop ends the queue.
Two runs with different subjects can be active at the same time, each with its own status and Stop button.
On Windows a run is an independent process that continues when the window is closed, open the study again to follow or stop it.
The first tab Subjects selects the subjects, the tabs Config and Check show MuscleBidsConfig and MuscleBidsCheck."


GetConfig::usage =
"GetConfig[folder] imports a Muscle Bids config file from the given folder.
GetConfig[folder, name] same but for a config file with the given name."

MergeConfig::usage =
"MergeConfig[assoc, replace] merges the replace association with the assoc association."


PartitionBidsName::usage = 
"PartitionBidsName[name] converts a Bids name to the Bids labels as an association, i.e. 
{\"sub\",\"ses\",\"vol\",\"stk\",\"rep\",\"chunk\",\"acq\",\"part\",\"type\",\"suf\"}."

PartitionBidsFolderName::usage = 
"PartitionBidsFolderName[fol] partitions the Bids folder and file name. It returns the bids root folder and the 
label parts using PartitionBidsName."

GenerateBidsName::usage = 
"GenerateBidsName[parts] generates a Bids file name from the Bids labels association which can be generated by
PartitionBidsName. The labels are joined in the order {\"sub\",\"ses\",\"vol\",\"stk\",\"rep\",\"chunk\",\"acq\",\"part\",\"type\",\"suf\"}."

GenerateBidsFolderName::usage =
"GenerateBidsFolderName[parts] generates a Bids folder name from the Bids labels association which can be
generated by PartitionBidsFolderName.
GenerateBidsFolderName[fol, parts] the same but with a custom root folder."

GenerateBidsFileName::usage = 
"GenerateBidsFileName[parts] generates a Bids file name from the Bids labels association which can be generated 
by PartitionBidsName.
GenerateBidsFileName[fol, parts] the same but with a custom root folder."

SelectBidsFolders::usage =
"SelectBidsFolders[fol, tag] selects all folders in the fol with the name tag."

SelectBidsSubjects::usage =
"SelectBidsSubjects[fol] selects all subjects in the bids folder."

SelectBidsSessions::usage =
"SelectBidsSessions[fol] selects all sessions in the bids subject folder."


BidsDcmToNii::usage =
"BidsDcmToNii[dir] converts the bids sourceFolder with dicom files to raw nii files based on the config file."

MuscleBidsConvert::usage =
"MuscleBidsConvert[dir] converts all raw nii data in the to Muscle-Bids named nii based on the config 
file in the bids sourceFolder dir."

MuscleBidsProcess::usage = 
"MuscleBidsProcess[dir] processes all Muscle-Bids named nii based on the config file in the bids sourceFolder dir."

MuscleBidsMerge::usage = 
"MuscleBidsMerge[dir] merges multiple stack data for all Muscle-Bids named nii based on the config file in the 
bids sourceFolder dir."

MuscleBidsSegment::usage = 
"MuscleBidsSegment[dir] segments the data of Muscle-Bids named nii based on the config file in the bids 
sourceFolder dir. The segmentations are generated by the function SegmentData."

MuscleBidsTractography::usage =
"MuscleBidsTractography[dir] performs tractography on the Muscle-Bids named nii based on the config 
file in the bids sourceFolder dir. If a segmentation is present it is used as a mask for per muscle segmentation."

MuscleBidsAnalysis::usage = 
"MuscleBidsAnalysis[dir] performs analysis on the Muscle-Bids named nii based on the config file in the bids 
sourceFolder dir. If a segmentation is present it is used to calculate the mean per segmentation."

CheckDataDescription::usage =
"CheckDataDescription[description, method] checks the data description config file used in BidsDcmToNii,
MuscleBidsConvert, MuscleBidsProcess, and MuscleBidsMerge."



(* ::Subsection::Closed:: *)
(*Options*)


BidsIncludeSession::usage = 
"BidsIncludeSession is an option for BidsDcmToNii. If True session folders will be used in output even if 
they are not specified."

DeleteAfterConversion::usage = 
"DeleteAfterConversion is an option for MuscleBidsConvert. If set True all files that have been converted 
will be deleted."

BidsTractographyMethod::usage =
"BidsTractographyMethod is an option for MuscleBidsTractography and can be \"Full\", \"Tractography\" 
or \"Segmentation\". With \"Tractography\" the tractography is performed without segmentation.
With \"Segmentation\" only the segmentation is performed without tractography. With Full both are performed."

BidsOutputImages::usage = 
"BidsOutputImages is an option for MuscleBidsAnalysis and ManageCheckFiles. It sets which images are saved in the output folder,
one of \"All\", \"Quantitative\", \"Segmentation\", \"Tractography\" or \"None\"."

BidsDateCheck::usage =
"BidsDateCheck is an option for MuscleBidsMerge, MuscleBidsSegment, MuscleBidsTractography and MuscleBidsAnalysis. If True (default) a result is redone when one of its inputs was redone after it,
and a step is skipped when its input is older than the input's own inputs. If False only the check status and version are used, as before version 5.4."

BidsShowLog::usage =
"BidsShowLog is an option for all Bids processing functions. If set True the log window pops up during processing."

BidsNewWindow::usage =
"BidsNewWindow is an option for MuscleBidsGUI. If True (default) the GUI opens in a new window with its own kernel, if False it is shown in the notebook."

ProcessSubjects::usage =
"ProcessSubjects is an option for Bids functions. Can be a list of bids subject names else it is All."

VersionCheck::usage = 
"VersionCheck is an option for all Bids functions. If set True data processed with an old version is reprocessed."


(* ::Subsection::Closed:: *)
(*Error Messages*)


CheckDataDescription::key = "Datasets have duplicate names which is not allowed."

CheckDataDescription::type = "Unknown Muscle-BIDS type: `1`, using folder \"miss\"."

CheckDataDescription::class = "Unknown Muscle-BIDS Class: `1`. Must be \"Volume\", \"Stacks\", 
\"Repetitions\", \"Chunks\", \"Acquisitions\"."

CheckDataDescription::lab = "Invalid combination of Class and Label: `1` with `2` is not allowed."

CheckDataDescription::man = "Mandatory values `1` are not in the data description."

CheckDataDescription::stk = "Class \"stacks\" or \"Chunk\" is used but overlap is not defined, assuming overlap 0."

GetConfig::conf = "Could not find config file in given folder."

MuscleBidsReport::dir = "The study folder `1` does not exist."

MuscleBidsReport::step = "Unknown step: `1`. Use a Muscle-BIDS step name or \"All\"."

MuscleBidsReport::format = "Unsupported file format, use .md or .pdf."

MuscleBidsSummary::dir = "The study folder `1` does not exist."

MuscleBidsSummary::step = "Unknown step: `1`. Use a Muscle-BIDS step name or \"All\"."


(* ::Section:: *)
(*Functions*)


Begin["`Private`"] 


(* ::Subsection:: *)
(*General Definitions*)


(* ::Subsubsection::Closed:: *)
(*Debug and logging*)


debugBids[x___] := DebugPrint["Bids", x];


dataToLog[data_] := If[KeyExistsQ[data, $Failed], 
    "Wrong data description: " <> data[$Failed], 
    StringRiffle[KeyValueMap[ToString[#1] <> ": " <> ToString[#2] &, 
        KeyDrop[data, {"Process", "Merging", "Segment", "Tractography"}]], "; "]
]


compress = ($OperatingSystem === "Windows");
bidsImageKernels = 6;


(* ::Subsubsection::Closed:: *)
(*Bids Definitions*)


bidsTypes = <|
	(*anatomy types*)
	"T1w"->"anat", "T1w-FS"->"anat", "T2w"->"anat", "T2w-FS"->"anat",
	(*dixon*)
	"megre"->"dix", "tse"->"dix",
	(*quant types*)
	"mese"->"quant",
	"T1"->"quant", "T2"->"quant", "wT2"->"quant",
	(*diff types*)
	"dwi"->"dwi",
	(*seg types*)
	"seg"->"seg"
|>;


bidsClass = {"Volume", "Volumes", "Stacks", "Repetitions", "Chunks", "Acquisitions", "Mixed"};

(*file name part per class, Stacks is the old name of Chunks*)
(*to do: Mixed is a mix of Chunks and Volumes and has no file name part yet*)
bidsClassKey = <|
	"Volume" -> "vol",
	"Volumes" -> "vol",
	"Stacks" -> "stk",
	"Chunks" -> "chunk",
	"Repetitions" -> "rep",
	"Acquisitions" -> "acq"
|>;


(* ::Subsubsection::Closed:: *)
(*Helper Functions*)


WipStrip = StringDelete[#, {"WIP ", "WIP_", "wip ", "wip_"}, IgnoreCase -> True] &;


StringStrip = StringDelete[#, {"-", "_", ".", " "}] &;


(* ::Subsubsection::Closed:: *)
(*BidsType*)


BidsType[type_?StringQ] := Lookup[bidsTypes, type, "miss"]

BidsType[parts_?AssociationQ] := Lookup[bidsTypes, parts["type"], "miss"]


(* ::Subsubsection::Closed:: *)
(*BidsValue*)


BidsValue[parts_, val_?ListQ] := Flatten[BidsValue[parts, #] &/@ val]

BidsValue[parts_, val_?StringQ] := Lookup[parts, val, Nothing]


(* ::Subsubsection::Closed:: *)
(*BidsString*)


BidsString[parts_, val_?ListQ] := BidsString[parts, #] &/@ val

BidsString[parts_, val_?StringQ] := Block[{str},
	str = BidsValue[parts, val];
	If[StringQ[str], val<>"-"<>str, str]
]


(* ::Subsubsection::Closed:: *)
(*GetClassName*)


GetClassName[class_, nameIn_] := If[KeyExistsQ[bidsClassKey, class], bidsClassKey[class] -> StringStrip[nameIn], Null]


(* ::Subsubsection::Closed:: *)
(*BidsKeyName*)


(*file name part of the dataset key, stk for the old Stacks class*)
BidsKeyName[class_] := If[class === "Stacks", "stk", "chunk"]


(* ::Subsubsection::Closed:: *)
(*BidsStackLabel*)


(*stack label of a file, the base name when it has none*)
BidsStackLabel[file_] := First[Lookup[PartitionBidsName[FileBaseName[ConvertExtension[file, ".nii"]]], {"stk", "chunk"}, Nothing], FileBaseName[file]]


(* ::Subsubsection::Closed:: *)
(*BidsExportNii*)


BidsExportNii[file_, data_, vox_, aff_, json_] := (
	(*every bids nii with its json, the nii first, aff Automatic gives the default header*)
	ExportNii[data, vox, ConvertExtension[file, ".nii"], CompressNii -> compress, NiiOffset -> aff];
	Export[ConvertExtension[file, ".json"], json]
)

BidsExportNii[maps:{_List...}] := Block[{large},
	(*make the output folder before the kernels write to it*)
	Quiet[CreateDirectory /@ DeleteDuplicates[DirectoryName /@ maps[[All, 1]]]];
	(*maps that are too large to copy to another kernel are exported by this kernel*)
	large = ByteCount[#[[2]]] > 2^28& /@ maps;
	BidsExportNii @@@ Pick[maps, large];
	BidsParallelMap[Apply[BidsExportNii], Pick[maps, large, False]];
]


(* ::Subsubsection::Closed:: *)
(*BidsParallelMap*)


BidsParallelMap[func_, list_] := If[Length[list] < 2 || $KernelID =!= 0,
	func /@ list,
	(*full toolbox functions need the toolbox on the parallel kernels*)
	QMRITools`GeneralTools`Private`PackageLoadParallel[];
	ParallelMap[func, list, Method -> "FinestGrained", DistributedContexts -> None, ProgressReporting -> False]
]


(* ::Subsubsection::Closed:: *)
(*BidsStackIndex*)


BidsStackIndex[labels_] := Block[{lab, cnt},
	lab = Flatten[{labels}];
	cnt = Counts[lab];
	(*occurrence number of a repeated label, 0 for a label that is used once*)
	Table[If[cnt[lab[[i]]] > 1, Count[Take[lab, i], lab[[i]]], 0], {i, Length[lab]}]
]


(* ::Subsubsection::Closed:: *)
(*BidsStackNames*)


BidsStackNames[labels_, "Volumes"] := StringStrip /@ Flatten[{labels}]

BidsStackNames[labels_, _] := BidsStackNames[labels]

BidsStackNames[labels_] := Block[{lab, ind},
	lab = Flatten[{labels}];
	ind = BidsStackIndex[lab];
	(*a repeated label gets its occurrence number, a label used once keeps its name*)
	Table[StringStrip[lab[[i]]] <> If[ind[[i]] > 0, ToString[ind[[i]]], ""], {i, Length[lab]}]
]


(* ::Subsubsection::Closed:: *)
(*BidsSeriesFiles*)


BidsSeriesFiles[fol_, name_] := Block[{files, json, pos, ser},
	(*json files with this protocol name*)
	files = FileNames["*" <> StringReplace[name, " " -> "_"] <> "*.json", fol];
	json = ImportJSON /@ files;
	pos = GetJSONPosition[json, {{"ProtocolName", name}}];
	ser = Lookup[#, "SeriesNumber", 0]& /@ json[[pos]];
	(*the files grouped per series, sorted by series number*)
	Values@KeySort@GroupBy[Transpose[{ser, files[[pos]]}], First -> Last]
]


(* ::Subsubsection::Closed:: *)
(*SubNameToBids*)


Options[SubNameToBids] = {BidsIncludeSession -> True};

SubNameToBids[nameIn_?ListQ, opts : OptionsPattern[]] := SubNameToBids[#, "", opts] & /@ nameIn

SubNameToBids[nameIn_?ListQ, met_, opts : OptionsPattern[]] := SubNameToBids[#, met, opts] & /@ nameIn

SubNameToBids[nameIn_?StringQ, opts : OptionsPattern[]] := SubNameToBids[nameIn, "", opts]

SubNameToBids[nameIn_?StringQ, met_, OptionsPattern[]] := Block[{ass, keys, name, ses},
	(*get the names*)
	ass = Switch[met, 
		"Sub", PartitionBidsName, 
		"BidsDcmToNii", PartitionBidsName[FileNameTake[#, {2, -1}]]&, 
		_, PartitionBidsFolderName[#][[-1]]&
	]@nameIn;
	keys = Keys[ass];

	(*if bids take sub key else assume first suf is name*)
	name = "sub" -> If[MemberQ[keys, "sub"], ass["sub"], First[ass["suf"]]];

	(*if bids take ses key else assume last suf is session*)
	ses = "ses" -> If[MemberQ[keys, "ses"],
		(*session is present take session*)
		ass["ses"],
		(*more than one suf last is session*)
		If[Length[ass["suf"]] > 1, Last[ass["suf"]],
			(*no session,see if need to be forced*)
			If[OptionValue[BidsIncludeSession], "001", ""]]];
	Association[{name, ses, "suf" -> {}}]
]


(* ::Subsection:: *)
(*BIDS name and select*)


(* ::Subsubsection::Closed:: *)
(*PartitionBidsName*)


SyntaxInformation[PartitionBidsName] = {"ArgumentsPattern" -> {_}};

PartitionBidsName[list:{_?StringQ ..}] := PartitionBidsName/@list

PartitionBidsName[string_?StringQ] := Block[{parts, entity, suf},
	(*split entities and suffixes*)
	parts = StringSplit[string, "_"];
	entity = StringCases[#, k__ ~~ "-" ~~ v__ :> k -> v] & /@ parts;
	suf = Select[parts, ! StringContainsQ[#, Flatten@Keys@entity] &];

	(*see if type is part of suffixes*)
	suf = Which[
		suf==={}, {"parts"->{}},
		MemberQ[Keys[bidsTypes], First@suf], {"type"->First@suf,"suf"->Rest@suf},
		True, {"suf"->suf}
	];

	(*give as association*)
	Association[Join[entity, suf]]
]


(* ::Subsubsection::Closed:: *)
(*PartitionBidsFolderName*)


SyntaxInformation[PartitionBidsFolderName] = {"ArgumentsPattern" -> {_}};

PartitionBidsFolderName[fol:{_?StringQ ..}] := PartitionBidsFolderName/@fol

PartitionBidsFolderName[fol_?StringQ] := {
	First@StringSplit[fol, "sub-"], 
	PartitionBidsName@StringJoin@Riffle[Select[FileNameSplit[fol],StringContainsQ[#,"-"]&],"_"]
}


(* ::Subsubsection::Closed:: *)
(*GenerateBidsName*)


SyntaxInformation[GenerateBidsName] = {"ArgumentsPattern" -> {_}};

GenerateBidsName[list:{_?AssociationQ ..}] := GenerateBidsName/@list

GenerateBidsName[parts_?AssociationQ] := StringRiffle[Join[
	BidsString[parts, {"sub", "ses", "vol", "stk", "rep", "chunk", "acq", "part"}], 
	DeleteCases[BidsValue[parts, {"type", "suf"}],""]
], "_"]


(* ::Subsubsection::Closed:: *)
(*GenerateBidsFolderName*)


SyntaxInformation[GenerateBidsFolderName] = {"ArgumentsPattern" -> {_, _.}};

GenerateBidsFolderName[parts_?AssociationQ]:=GenerateBidsFolderName["", parts]

GenerateBidsFolderName[fol_?StringQ, list:{_?AssociationQ ..}] := GenerateBidsFolderName[fol,#]& /@ list

GenerateBidsFolderName[{fol_?StringQ, parts_?AssociationQ}] := GenerateBidsFolderName[fol, parts]

GenerateBidsFolderName[fol_?StringQ, parts_?AssociationQ] := FileNameJoin[{
	fol, BidsString[parts, "sub"], BidsString[parts, "ses"]
}]


(* ::Subsubsection::Closed:: *)
(*GenerateBidsFileName*)


SyntaxInformation[GenerateBidsFileName] = {"ArgumentsPattern" -> {_, _.}};

GenerateBidsFileName[list:{_?AssociationQ ..}] := GenerateBidsFileName["", #]& /@ list

GenerateBidsFileName[fol_?StringQ, list:{_?AssociationQ ..}] := GenerateBidsFileName[fol, #]& /@ list

GenerateBidsFileName[parts_?AssociationQ] := GenerateBidsFileName["", parts]

GenerateBidsFileName[{fol_?StringQ, parts_?AssociationQ}] := GenerateBidsFileName[fol, parts]

GenerateBidsFileName[fol_?StringQ, parts_?AssociationQ] := FileNameJoin[{
	GenerateBidsFolderName[fol, parts], BidsType[parts], GenerateBidsName[parts]
}]


(* ::Subsection:: *)
(*SelectBids*)


(* ::Subsubsection::Closed:: *)
(*SelectBids*)


SelectBids[folder_?ListQ, entity_?StringQ] := Catenate[SelectBids[#, entity]& /@ folder]

SelectBids[folder_?StringQ, entity_?StringQ] := Block[{
		baseName, start, end, what
	},
	(*see if the folder is a sub- or ses- folder*)
	baseName = StringStartsQ[FileNameTake[folder], #]&;

	(*levels below the folder that are still to be searched: sub-, ses-, entity*)
	start = Which[baseName["ses-"], 3, baseName["sub-"], 2, True, 1];
	end = Switch[entity, "sub", 1, "ses", 2, _, 3];
	what = {"sub-", "ses-", entity}[[start;;end]];

	(*step down level by level and keep the folders*)
	Select[Catenate[{Fold[FileNames[#2 <> "*", #1, {1}] &, folder, what]}], DirectoryQ]
]


(* ::Subsubsection::Closed:: *)
(*FilterBidsSubjects*)


FilterBidsSubjects[fols_, subs_] := FilterBidsSubjects[fols, subs, ""]

(*a Dynamic selection (GUI) is read when the scan runs*)
FilterBidsSubjects[fols_, subs_Dynamic, met_] := FilterBidsSubjects[fols, Setting[subs], met]

FilterBidsSubjects[fols_, subs_, met_] := If[subs === All || subs === "All", fols,
	Select[fols, MemberQ[SubNameToBids[Flatten[{subs}], "Sub"], SubNameToBids[#, met]]&]
]


(* ::Subsubsection::Closed:: *)
(*SelectBidsFolders*)


SyntaxInformation[SelectBidsFolders] = {"ArgumentsPattern" -> {_, _}};

SelectBidsFolders[fol_, tag_] := SelectBids[fol, tag]


(* ::Subsubsection::Closed:: *)
(*SelectBidsSubjects*)


SyntaxInformation[SelectBidsSubjects] = {"ArgumentsPattern" -> {_}};

SelectBidsSubjects[fol_] := SelectBids[fol, "sub"]


(* ::Subsubsection::Closed:: *)
(*SelectBidsSessions*)


SyntaxInformation[SelectBidsSessions] = {"ArgumentsPattern" -> {_}};

SelectBidsSessions[fol_] := SelectBids[fol, "ses"]


(* ::Subsection:: *)
(*Config*)


(* ::Subsubsection::Closed:: *)
(*Default config values*)


defaultConfig = <|
	"folders" -> <|
		"dicomData" -> "01_sourcedata", 
		"rawData" -> "02_rawdata", 
		"derivedData" -> "03_derivatives",
		"mergeData" -> "04_merged", 
		"analysis" -> "05_analysis"
	|>,
	"conversion"-> <|
		"Version"-> If[$OperatingSystem === "MacOSX", 1, "Own"],
		"MergeEchos"-> True
	|>,
	"Process" -> <|
		(*masking, all data types*)
		"Masking" -> 5,
		"MaskComponents" -> 2,
		(*DTI preparation*)
		"FlipPermute" -> {{1, 1, 1}, {"x", "y", "z"}},
		"RicianCorrection" -> True,
		"RegistrationDimension" -> "3D",
		"RegistrationMethod" -> "bspline",
		"SplitRegistration" -> False,
		"AnisotropicFilter" -> True,
		(*DTI fit*)
		"IVIMCorrection" -> True,
		"GradientCorrection" -> False,
		"FasciculationDetection" -> False,
		"FasciculationBvalue" -> 0,
		(*Dixon*)
		"DixonFixT2" -> True,
		"DixonGraphCut" -> 3,
		"DixonBipolar" -> True,
		"DixonPrecessions" -> 1,
		"DixonUnwrapSplit" -> True,
		"DixonPhaseCorrection" -> False,
		"DixonFixBonds" -> False,
		"DixonFatShift" -> False,
		(*EPG T2*)
		"EPGFatModel" -> "EPG",
		"EPGCalibrate" -> True,
		"EPGFatT2" -> Automatic,
		"EPGB1Range" -> {0.3, 1.0},
		"EPGExchange" -> False,
		"EPGPulseRelaxation" -> False
	|>,
	"Merging" -> <|
		"Overlap" -> 0,
		"Padding" -> 0,
		"Motion" -> True,
		"Reverse" -> False,
		"SplitRegistration" -> True
	|>,
	"Segment" -> <|
		"Device" -> "CPU",
		"VoxSize" -> Automatic,
		"Dimensions" -> "3D",
		"Location" -> "Body",
		"Method" -> Automatic,
		"MirrorInference" -> True,
		"MuscleMapEnvironment" -> Automatic
	|>,
	"Tractography" -><|
		"FlipPermute" -> {{1, 1, 1}, {"x", "y", "z"}},
		"TractLength"-> {15, 500},
		"TractAngle" -> 25,
		"TractSeed" -> 0.66,
		"TractStep" -> "Automatic",
		"TractMethod" -> "RK4",
		"TractInterpolation" -> 0,
		"SegmentLength" -> {15, 500},
		"BoneLabel" -> "Body",
		"HarmonicDenoise" -> False
	|>,
	"Analysis" -> <|
		"MaskErosion" -> True,
		"TractWeighting" -> False,
		"UseFilter" -> "None"
	|>
|>;


(* ::Subsubsection::Closed:: *)
(*ConfigLookup*)


ConfigLookup[config_?StringQ, key_?StringQ] := ConfigLookup[GetConfig[config], key]

ConfigLookup[config_?AssociationQ, key_?StringQ] := Lookup[config, key, defaultConfig[key]]

ConfigLookup[config_?StringQ, key_?StringQ, def_?StringQ] := ConfigLookup[GetConfig[config], key, def]

ConfigLookup[config_?AssociationQ, key_?StringQ, def_?StringQ] := Lookup[ConfigLookup[config, key], def, defaultConfig[key, def]];


(* ::Subsubsection::Closed:: *)
(*CheckConfig*)


CheckConfig[fol_?StringQ] := CheckConfig[fol, fol, False]

CheckConfig[inFol_?StringQ, outFol_?StringQ] := CheckConfig[inFol, outFol, True]

CheckConfig[inFol_?StringQ, outFol_?StringQ, export_?BooleanQ] := Block[{conf, nam, path},
	(*subject-session name and the config file name made from it*)
	nam = GenerateBidsName[Last@PartitionBidsFolderName[outFol]];
	path = FileNameJoin[{outFol, nam<>"_config.json"}];
	(*find the config for this subject, a general or a subject specific one*)
	conf = Quiet@GetConfig[inFol, nam];

	debugBids[path];

	(*optionally write the config to the output folder, return if it was found*)
	If[conf =!= $Failed,
		If[export, Export[path, conf]]; {True, conf},
		{False, <||>}
	]
]


(* ::Subsubsection::Closed:: *)
(*BidsConfigFile*)


BidsConfigFile[folder_, name_] := SelectFirst[{
	folder,
	FileNameJoin[{folder, "config.json"}],
	FileNameJoin[{folder, name <> "_config.json"}]
}, FileExistsQ[#] && ! DirectoryQ[#] &, Missing[]]


(* ::Subsubsection::Closed:: *)
(*GetConfig*)


GetConfig[folder_?StringQ] := GetConfig[folder, ""]

GetConfig[folder_?StringQ, name_?StringQ] := Block[{file},
	(*find the config file in the folder*)
	file = BidsConfigFile[folder, name];
	(*import it or give a message*)
	If[!MissingQ[file],
		Import[file, "RawJSON"],
		Message[GetConfig::conf]; $Failed
	]
]


(* ::Subsubsection::Closed:: *)
(*BidsFolder*)


BidsFolder[dir_?StringQ, key_?StringQ] := BidsFolder[Replace[Quiet@GetConfig[dir], Except[_Association] -> <||>], dir, key]

BidsFolder[config_?AssociationQ, dir_?StringQ, key_?StringQ] := FileNameJoin[{dir, ConfigLookup[config, "folders", key]}]

BidsConfigQ[dir_] := AssociationQ[dir] || AssociationQ[Quiet@GetConfig[dir]]


(* ::Subsubsection::Closed:: *)
(*MergeConfig*)


MergeConfig[assoc_?ListQ, replace_?AssociationQ] := Normal@MergeConfig[Association@assoc, replace]

MergeConfig[assoc_?AssociationQ, replace_?ListQ] := MergeConfig[assoc, Association@replace]

MergeConfig[assoc_?AssociationQ, replace_?AssociationQ] := Merge[{assoc, replace}, 
	Replace[{
		(*Both are Association, go deeper*)
		{b_Association, p_Association} :> MergeConfig[b, p],
		(*Overwrite with patch if not both Associations*)
		{_, p_} :> p,
		(*Key exists in only one Association*)
		{v_} :> v 
	}]
]


(*the datasets of a subject, a custom config only changes the datasets of the main config*)
BidsSubjectDatasets[main_, custom_] := MergeConfig[main, KeyTake[custom, Keys[main]]]


(* ::Subsubsection::Closed:: *)
(*BuildBidsNameFromConfig*)


BuildBidsNameFromConfig[{fol_, parts_}, datType_] := BuildBidsNameFromConfig[{fol, parts}, datType, ""]

BuildBidsNameFromConfig[{fol_, parts_}, datType_, con_] := Block[{key, movStacks},
	(*Filename for the dataType it self*)
	
	If[con ==="",
		(*If no contrast generate generic output file name*)
		key = If[!datType["HasDuplicate"], Nothing,
			BidsKeyName[datType["Class"]] -> StringStrip@datType["Key"]];
		GenerateBidsFileName[fol, <|
			parts, key, "type" -> datType["Type"], "suf" -> datType["Suffix"]
		|>],

		(*if contrast specified generate the input file stack*)
		movStacks = BidsStackNames[datType["Label"], datType["Class"]];
		If[datType["Class"] === "Volumes", movStacks = movStacks[[{1}]]];
		(*output the stack file names*)
		GenerateBidsFileName[fol, <|parts, 
			GetClassName[datType["Class"], StringStrip[#]], 
			"type" -> datType["Type"], "suf" -> {datType["Suffix"], con}|>
		] <> ".nii" & /@ movStacks
	]
]


BuildBidsNameFromConfig[{folOut_, parts_}, {datType_, all_}, target_?ListQ] := BuildBidsNameFromConfig[{folOut, "", parts}, {datType, all}, target]

BuildBidsNameFromConfig[{folOut_, folIn_, parts_}, {datType_, all_}, tar_?ListQ] := Block[{
		target, isKey, key, type, suf, keyOut, tarType
	},
	(*Filename for remote target specified as list*)
	target = DeleteDuplicatesBy[tar, StringStrip];

	(*see if target description has key and split target*)
	(*the dataset keys are stored stripped*)
	key = StringStrip[First[target]];
	isKey = MemberQ[all[[All, "Key"]], key];
	{key, type} = If[isKey, {key, Rest[target]}, {datType["Key"], target}];
	
	{type, suf} = {First[type], Rest[type]};

	(*make correct output key, quits if key is needed but not present*)
	keyOut = If[!datType["HasDuplicate"], Nothing,
		BidsKeyName[datType["Class"]] -> StringStrip@key];

	(*If folder in is not specified only the output file is needed*)
	If[folIn === "", Return[GenerateBidsFileName[folOut, 
		<|parts, keyOut, "type" -> type, "suf" -> suf|>]<>".nii"]];

	(*if folIn is defined look for input stack file names*)
	(*a non-keyed target matches folder and type, else folder only as before*)
	tarType = First@If[isKey,
		Select[all, #["Key"] === key &],
		Replace[Select[all, #["InFolder"] === First[suf] && #["Type"] === type &], {} :> Select[all, #["InFolder"] === First[suf] &]]
	];

	(*output the stack file names*)
	GenerateBidsFileName[folIn, <|parts, 
		GetClassName[tarType["Class"], StringStrip[#]], "type" -> type, "suf" -> suf|>
	] <> ".nii" & /@ BidsStackNames[tarType["Label"], tarType["Class"]]
]


(* ::Subsection:: *)
(*JSON*)


(* ::Subsubsection::Closed:: *)
(*ImportJSON*)


SyntaxInformation[ImportJSON] = {"ArgumentsPattern" -> {_}};

ImportJSON[file_] := Replace[Quiet[Developer`ReadRawJSONFile[file]], Except[_Association | _List] :> Import[file, "RawJSON"]]


(* ::Subsubsection::Closed:: *)
(*GetJSONPosition*)


GetJSONPosition[json_, selection_] := GetJSONPosition[json, selection, ""]

GetJSONPosition[json_, selection_, sort_] := Block[{selIndex, selFunc, list, key, val, pos},
	(*selection functions*)
	selIndex = WipStrip[ToLowerCase[Last[Flatten[{#1 /. #3}]]]] === ToLowerCase[#2] &;
	selFunc = (list=#1; key=#2[[1]]; val=#2[[2]]; Select[list, selIndex[key, val, json[[#]]]&])&;

	(*get the file positions*)
	pos = Fold[selFunc, Range[Length[json]], selection];
	(*if sort is empty return the positions or if pos is empty return {}*)
	pos = If[sort===""||pos==={}, pos, pos[[Ordering[sort /. json[[pos]]]]]]
]


(* ::Subsubsection::Closed:: *)
(*MergeJSON*)


MergeJSON[json:{_?AssociationQ..}] := Block[{keys},
	keys = DeleteDuplicates[Flatten[Keys /@ json]];
	Association[If[#[[2]]==={}, Nothing, #]& /@ Thread[
		keys->(If[Length[#]===1,First@#,#]& /@ ((DeleteDuplicates /@ Transpose[(# /@ keys)& /@ json]) /. Missing[___]->Nothing))
	]]
]


(* ::Subsubsection::Closed:: *)
(*BidsDcmConsistentQ*)


(*dcm2niix builds that write one file per echo in the same layout for every Philips release: the own build (dcm2niix-own.exe)
and the official release that contains it (dcm2niix-20261029.exe) and later ones, not the official builds in between*)
bidsDcmOwn = 20260915;

bidsDcmConsistent = 20261029;

BidsDcmDate[json_] := Block[{date},
	(*build date in the dcm2niix version of the json, 0 when there is none*)
	date = StringCases[ToString[Lookup[json, "ConversionSoftwareVersion", ""]], "v1.0." ~~ d:Repeated[DigitCharacter, {8}] :> ToExpression[d]];
	If[date === {}, 0, First[date]]
]

BidsDcmConsistentQ[json_List] := AllTrue[json, (BidsDcmDate[#] === bidsDcmOwn || BidsDcmDate[#] >= bidsDcmConsistent)&]


(* ::Subsubsection::Closed:: *)
(*DixonImageRole*)


(*scanner maps by the end of the ImageType, longer endings first*)
dixonMapTags = {
	{"FAT", "FRAC"} -> "fatfr",
	{"T2", "STAR", "MAP"} -> "t2star",
	{"GOF"} -> "gof",
	{"WATER"} -> "wat",
	{"FAT"} -> "fat",
	{"IN_PHASE"} -> "inph",
	{"OUT_OF_PHASE"} -> "outph",
	{"OPP_PHASE"} -> "outph"
};

dixonMapRoles = DeleteDuplicates[Values[dixonMapTags]];

(*source echoes by the last ImageType tag, or for Siemens by the ImageType value 3*)
dixonSourceTags = {
	"MIXED" | "MAGNITUDE" | "M" -> "",
	"PHASE" | "P" -> "ph",
	"REAL" | "R" -> "real",
	"IMAGINARY" | "I" -> "imag"
};

dixonSourceRoles = DeleteDuplicates[Values[dixonSourceTags]];

DixonImageRole[json_?AssociationQ] := Block[{tags, end, src, map},
	(*the ImageType tags, for the maps without the MAGNITUDE that dcm2niix 2026+ adds*)
	tags = ToUpperCase[Flatten[{Lookup[json, "ImageType", {}]}]];
	end = If[MatchQ[tags, {___, "MAGNITUDE"}], Most[tags], tags];
	src = If[SiemensQ[json] && Length[tags] > 2, tags[[3]], Last[tags, ""]];

	(*the first map whose tags end the ImageType, else the source echo type, an unknown DIXON map has no role*)
	map = SelectFirst[dixonMapTags, MatchQ[end, {___, Sequence @@ First[#]}]&];
	Which[
		!MissingQ[map], Last[map],
		MemberQ[tags, "DIXON"], Missing["NoDixon"],
		True, Replace[src, Append[dixonSourceTags, _ -> Missing["NoDixon"]]]
	]
]


(* ::Subsubsection::Closed:: *)
(*SiemensQ*)


SiemensQ[json_?AssociationQ] := StringContainsQ[ToString@Lookup[json, "Manufacturer", ""], "Siemens", IgnoreCase -> True]


(* ::Subsubsection::Closed:: *)
(*DixonSourceScale*)


DixonSourceScale[data_, role_, siemens_] := If[siemens,
	(*Siemens: magnitude as stored, phase stored from -4096 to 4095*)
	Switch[role,
		"ph", Pi data / 4096.,
		_, N@data
	],
	(*Philips: stored from 0 to 4094 with the zero at 2047*)
	Switch[role,
		"", 1000. data / 2047.,
		"ph", Pi (data - 2047.) / 2047.,
		_, 1000. (data - 2047.) / 2047.
	]
]


(* ::Subsection:: *)
(*Bids Support Functions*)


(* ::Subsubsection::Closed:: *)
(*ViewConfig*)


SyntaxInformation[ViewConfig] = {"ArgumentsPattern" -> {_}};

ViewConfig["default"] := ViewConfig[defaultConfig]

ViewConfig[folder_?StringQ] := ViewConfig[Join[GetConfig[folder], <|"default"->defaultConfig|>]]

ViewConfig[config_?AssociationQ] := If[Length[config]>10, MenuView, TabView][# -> Which[
	# === "datasets"||# === "default", ViewConfig[config[#]],
	# === "analysis", If[KeyExistsQ[config["analysis"], "Analysis"], MakeTable[config[#]], ViewConfig[config[#]]], 
	True, MakeTable[config[#]]
]& /@ Keys[config], ControlPlacement -> Left]


MakeTable[association_] := Block[{key, value, bCol},
	bCol = LightDarkV[White, Darker@Gray];
	Grid[KeyValueMap[{
		Style[key = #1,Bold], 
		value = #2;
		Which[
			AssociationQ[value], MakeTable[value],
			ListQ[value] && Length[value] > 0, Which[
				AssociationQ[First[value]], Column[MakeTable /@ value],
				MatchQ[value, {__String}] && Length[value] > 6, Column[Row[#, ", "]&/@Partition[value, 6, 6, 1,{}]],
				VectorQ[value], Row[value, ", "], 
				key==="QuantImages", TabView[#[[1]] -> MakeTable[Association[#[[2]]]] & /@ ProcessImage[value], ControlPlacement -> Left],
				True, Column@value
			], 
			True, value
		]
	} &, association], 
	Frame -> All, Alignment -> Left, Background -> {{Gray, {bCol}}, bCol}, Spacings -> {1, 0.5}]
]


ProcessImage[an_] := Normal[GroupBy[an, Most[#[[1]]] &, <|#[[1, -1]] -> <|
	"Color map [Range]" -> StringRiffle@Flatten@{If[Length[#] >= 2, #[[2]], "Automatic"], "[", If[Length[#] >= 3, #[[3]], "Automatic"], "]"},
	"Label" -> StringRiffle@Flatten@If[Length[#] >= 4, {#[[4, 1]], "  ",#[[4, -1]], "  ", #[[4, 2]]}, {"Automatic"}]|>
|> & /@ # &]]


(* ::Subsubsection::Closed:: *)
(*ViewProtocolNames*)


Options[ViewProtocolNames] = {
	ProcessSubjects->All
}

SyntaxInformation[ViewProtocolNames] = {"ArgumentsPattern" -> {_, OptionsPattern[]}};

ViewProtocolNames[dir:(_?StringQ | _?AssociationQ), OptionsPattern[]] :=
	BidsCheckView[dir, OptionValue[ProcessSubjects], "Protocol", {"Series", "Protocol name", "Duplicate"}]


(* ::Subsubsection::Closed:: *)
(*GetProtocolNames*)


GetProtocolNames[fold_?ListQ] := GetProtocolNames /@ fold

GetProtocolNames[fold_?StringQ] := Block[{list, json, name},
	(*series number and cleaned protocol name of every json in the folder*)
	list = Sort@DeleteDuplicates[(
		Quiet[json = ImportJSON[#]];
		{
			json["SeriesNumber"], 
			name = json["ProtocolName"]; 
			If[StringQ[name], StringTrim[WipStrip@name], name]
		}
	) & /@ FileNames["*.json", fold, 2]]; 

	(*keep valid entries and skip the names with a date and time stamp*)
	Select[list,
		Head[#[[1]]] =!= Missing && Head[#[[1]]] =!= $Failed && StringQ[#[[2]]] &&
		!StringContainsQ[#[[2]], RegularExpression["_\\d{6}\\.\\d{3}"]] &
	]
]


GetProtocolNames[dir_, sub_] := Block[{config},
	config = If[AssociationQ[dir], dir, GetConfig[dir]];
	GetProtocolNames[FilterBidsSubjects[SelectBids[ConfigLookup[config, "folders", "rawData"], "ses"], sub]][[If[StringQ[sub], 1, All]]]
]


(* ::Subsubsection::Closed:: *)
(*BidsScan*)


bidsTableSteps = {"Protocol names", "Config labels", "Convert", "Custom configs"};

bidsCheckSteps = {"Process", "Merge", "Segment", "Tractography", "Analysis"};

bidsReportSteps = Join[bidsTableSteps, bidsCheckSteps];

bidsReportClasses = {"error", "unreadable", "missing", "duplicate", "outdated"};


$BidsScan = <||>;

(*a lazy view has no scan result until Reload, set by the GUI for its tabs*)
$BidsLazy = False;
$BidsStatus = None;

(*the label must be a whole name entity, -DIXON4_ so it does not also match -DIXON4b_*)
BidsJsonFiles[fol_, labels_] := Flatten[FileNames["*-"<>StringStrip[#]<>"_*.json", fol]& /@ Flatten[{labels}]]

BidsProtocolNames[fol_] := Block[{names},
	(*scan the folder only if it is not in the cache, is cleared by Reload and by a new view*)
	names = Lookup[$BidsScan, fol, Missing[]];
	If[MissingQ[names],
		names = GetProtocolNames[fol];
		AssociateTo[$BidsScan, fol -> names]
	];
	names
]


(* ::Subsubsection::Closed:: *)
(*SelectSubjects*)


SyntaxInformation[SelectSubjects] = {"ArgumentsPattern" -> {_, _.}};

SelectSubjects[dir_?StringQ] := DynamicModule[{sel = {}}, SelectSubjects[dir, Dynamic[sel]]]

SelectSubjects[dir_?StringQ, Dynamic[sel_]] := DynamicModule[{list, pickLast, pickNew},
	(*subject folders of the dicom folder*)
	list = BidsDicomSubjects[dir];
	(*position of the last clicked subject, start of the range for shift click*)
	pickLast = 1;
	(*explanation and buttons above the list*)
	Column[{
		Style["Click a subject to select or deselect it. Shift+click selects all subjects from the last clicked one to this one.", Italic],
		Row[{
			Button["Select All", sel = list],
			Button["Deselect All", sel = {}],
			Button["Copy selected list to clipboard", CopyToClipboard[sel]]
		}, "  "],
		If[list === {},
			"No subjects found",
			(*the list is one picture, a click gives the subject at that position*)
			EventHandler[
				Dynamic[BidsSubjectPicture[list, sel], TrackedSymbols :> {sel}],
				{"MouseDown" :> (
					pickNew = BidsSubjectAt[list, MousePosition["Graphics"]];
					If[IntegerQ[pickNew],
						sel = BidsSubjectPick[list, sel, If[TrueQ[CurrentValue["ShiftKey"]], {pickLast, pickNew}, pickNew]];
						pickLast = pickNew
					]
				)}
			]
		]
	}, Spacings -> 1.5]
]


(*rows, column width and row height of the subject picture*)
BidsSubjectSize[list_] := {Min[15, Length[list]], 40 + 8 Max[StringLength[list]], 25}


BidsSubjectPicture[list_, sel_] := Block[{rows, width, height, cols, left, top, on},
	{rows, width, height} = BidsSubjectSize[list];
	cols = Ceiling[Length[list]/rows];
	Graphics[Table[
		left = width Quotient[subNr - 1, rows];
		top = -height Mod[subNr - 1, rows];
		on = MemberQ[sel, list[[subNr]]];
		{
			(*box with a check mark when selected*)
			EdgeForm[Gray],
			FaceForm[If[on, GrayLevel[0.65], None]],
			Rectangle[{left + 3, top - 20}, {left + 19, top - 4}, RoundingRadius -> 3],
			If[on,
				{Black, AbsoluteThickness[2], Line[{{left + 7, top - 12}, {left + 10, top - 16}, {left + 16, top - 8}}]},
				{}
			],
			Text[Style[list[[subNr]], 12, FontFamily -> "Source Code Pro", LightDarkSwitched[Black, White]], {left + 24, top - 12}, {-1, 0}]
		}
	, {subNr, Length[list]}],
		PlotRange -> {{0, cols width}, {-rows height, 0}},
		ImageSize -> {cols width, rows height},
		AspectRatio -> Full,
		PlotRangePadding -> None,
		ImagePadding -> 0
	]
]


BidsSubjectAt[list_, {posX_?NumericQ, posY_?NumericQ}] := Block[{rows, width, height, col, row, subNr},
	{rows, width, height} = BidsSubjectSize[list];
	col = Floor[posX/width];
	row = Floor[-posY/height];
	subNr = col rows + row + 1;
	If[0 <= row < rows && 1 <= subNr <= Length[list], subNr, None]
]

BidsSubjectAt[_, _] := None


(*a range is selected, a single subject is switched*)
BidsSubjectPick[list_, sel_, range_?ListQ] := Select[list, MemberQ[Join[sel, Take[list, MinMax[range]]], #]&]

BidsSubjectPick[list_, sel_, subNr_] := If[MemberQ[sel, list[[subNr]]],
	DeleteCases[sel, list[[subNr]]],
	Select[list, MemberQ[Append[sel, list[[subNr]]], #]&]
]


(* ::Subsubsection::Closed:: *)
(*BidsDicomSubjects*)


BidsDicomSubjects[dir_] := Sort[FileBaseName/@ Select[FileNames["*", BidsFolder[dir, "dicomData"]], DirectoryQ]]


(* ::Subsubsection::Closed:: *)
(*CheckConfigLabels*)


SyntaxInformation[CheckConfigLabels] = {"ArgumentsPattern" -> {_, _.}};

CheckConfigLabels[dir_?StringQ] := CheckConfigLabels[dir, All]

CheckConfigLabels[dir_?StringQ, subs_] := BidsCheckView[dir, subs, "Labels", {"Dataset", "Label", "Present"}]


(* ::Subsubsection::Closed:: *)
(*BidsSubjectList*)


BidsSubjectList[dir_, subs_] := Block[{config, root, dis},
	(*config from association or folder, default if invalid*)
	{config, root} = If[AssociationQ[dir], {dir, Directory[]}, {Quiet@GetConfig[dir], dir}];
	config = If[AssociationQ[config], config, <||>];
	
	(*per subject folder the merged datasets*)
	{config, {#, Last@PartitionBidsFolderName[#],
		dis = Quiet@CheckDataDescription[BidsSubjectDatasets[Lookup[config, "datasets", <||>], Last@CheckConfig[#]], "MuscleBidsProcess"];
		If[ListQ[dis], Select[dis, !KeyExistsQ[#, $Failed]&], {}]
	}& /@ FilterBidsSubjects[SelectBids[BidsFolder[config, root, "rawData"], "ses"], subs]}
]


(* ::Subsubsection::Closed:: *)
(*BidsTable*)


BidsTable[rows_, head_] := With[{hrows = If[MatrixQ[head], head, {head}]}, Pane[
	Grid[Join[Map[Style[#, Bold]&, hrows, {2}], First /@ rows],
		Alignment -> Left, Spacings -> {1.5, 0.6}, ItemSize -> {Automatic, 1.6},
		(*bad rows get a light red row, the header a grey one*)
		Background -> {None, Join[ConstantArray[LightDarkV[GrayLevel[.9], GrayLevel[.26]], Length[hrows]], MapIndexed[Which[
					Last[#1], LightDarkV[RGBColor[1, .9, .9], RGBColor[.38, .15, .15]],
					EvenQ[First[#2]], LightDarkV[GrayLevel[.96], GrayLevel[.19]],
					True, LightDarkV[White, GrayLevel[.13]]
				]&, rows]]
			},
		Dividers -> {None, All}, FrameStyle -> LightDarkV[GrayLevel[.8], GrayLevel[.32]]
	],
	
	(*scroll when more than 15 rows*)
	If[Length[rows] > 15, {Automatic, 430}, Automatic], 
	Scrollbars -> Automatic, ImageSizeAction -> "Scrollable", 
	Background -> LightDarkV[White, GrayLevel[.13]]
]]


(* ::Subsubsection::Closed:: *)
(*BidsCheckView*)


BidsCheckView[dir_?StringQ, subs_, what_, head_] /; ExpandFileName[dir] =!= dir := BidsCheckView[ExpandFileName[dir], subs, what, head]

BidsCheckView[dir_, subs_, what_, head_] := With[{
		data = If[$BidsLazy, None, BidsCheckRows[dir, subs, what]],
		valid0 = BidsConfigQ[dir],
		t0 = If[$BidsLazy, "not scanned yet", DateString["Time"]]
	},
	DynamicModule[{rows, valid, time, only, show, cur, bad},
		(*scan result and time, a lazy view (GUI tab) has no scan result until Reload*)
		rows = data;
		valid = valid0;
		time = t0;
		(*the filter (on for all but the protocol names) and the selected subject*)
		only = !MemberQ[{"Protocol", "Custom"}, what];
		cur = None;

		Column[{
			Row[{
				(*rescan with an empty protocol names cache*)
				Button["Reload",
					$BidsScan = <||>;
					(*an empty selection gives the message instead of rows*)
					rows = If[Setting[subs] === {}, "Select subjects or tick All subjects", BidsCheckRows[dir, subs, what]];
					valid = BidsConfigQ[dir];
					time = DateString["Time"]
				, Method -> "Queued"], "  ",
				Checkbox[Dynamic[only]], " only problems  ", 
				Dynamic["scanned at "<>time]
			}],
			Dynamic[
				(*only the bad rows and their subjects*)
				show = If[rows === None || StringQ[rows] || !only, rows, Select[(First[#] -> Select[Last[#], Last])& /@ rows, Last[#] =!= {}&]];
				If[show === {} || show === None || StringQ[show],
					Which[
						show === None, "Not scanned yet, press Reload",
						StringQ[show], show,
						only, "No problems found",
						!valid, "No subjects found, the config file is missing or invalid",
						what === "Custom", "No custom configs found",
						True, "No subjects found"
					],
					MenuView[
						Function[{sub, list},
							(*menu entry with number of problems*)
							bad = Count[list[[All, 2]], True];
							If[bad > 0, Style[sub<>" ("<>ToString[bad]<>")", Red], sub] ->
							BidsTable[list, head]
						] @@@ show,
						(*keep selected subject*)
						Dynamic[
							Replace[FirstPosition[show[[All, 1]], cur], {{i_} :> i, _ -> 1}], 
							(cur = show[[#, 1]])&
						],
						ControlPlacement -> Top
					]
				]
			]
		}]
	]
]


BidsCheckRows[dir_, subs_, what_] := Block[{config, sets, rows},
	(*a new protocol names scan starts with an empty cache*)
	If[what === "Protocol", $BidsScan = <||>];
	(*config and the subjects with their datasets*)
	{config, sets} = BidsSubjectList[dir, subs];
	(*rows per subject, the custom configs need the whole config*)
	rows = (
		GenerateBidsName[#[[2]]] -> If[what === "Custom",
			BidsCustomRows[config, dir, #],
			BidsCheckRows[#, what]
		]
	)& /@ sets;
	(*custom configs only keep the subjects with a row*)
	If[what === "Custom", DeleteCases[rows, _ -> {}], rows]
]

BidsCheckRows[{fol_, _, datDis_}, what_] := Block[{list, dup, names, labs, files},
	(*Labels of each dataset*)
	labs = Flatten[{Lookup[#, "Label", {}]}]& /@ datDis;

	Switch[what,
		(*-------------- protocol names --------------*)
		"Protocol",
		list = BidsProtocolNames[fol];
		(*duplicate protocol names are bad*)
		dup = Keys[Select[Counts[list[[All, 2]]], # > 1 &]];
		{
			Append[#, If[MemberQ[dup, #[[2]]], "yes", ""]], 
			MemberQ[dup, #[[2]]]
		} & /@ list
		,
		(*-------------- config labels --------------*)
		"Labels",
		names = BidsProtocolNames[fol][[All, 2]];
		(*per Label if it is in the protocol names*)
		list = MapThread[Function[{dat, labels},
			{dat["Key"], #, MemberQ[names, #]}& /@ labels
		], {datDis, labs}];
		BidsPresentRows@DeleteDuplicates@Flatten[list, 1]
		,
		(*-------------- converted output --------------*)
		"Convert",
		list = MapThread[Function[{dat, labels}, Table[
			(*per Label the converted json and if its nii exists*)
			files = BidsJsonFiles[FileNameJoin[{fol, dat["OutFolder"]}], lab];
			(*no json, an empty json (failed conversion) or a missing nii is bad*)
			If[files === {},
				{{dat["Key"], lab, "no json found", False}},
				{
					dat["Key"], lab, FileBaseName[#],
					Which[
						!NiiFileExistQ[#], False,
						FileByteCount[#] === 0, "json empty",
						True, True
					]
				}& /@ files
			]
			(*Volumes: first Label only*)
			, {lab, If[dat["Class"] === "Volumes", Take[labels, UpTo[1]], BidsStackNames[labels]]}
		]], {datDis, labs}];
		BidsPresentRows@Flatten[list, 2]
	]
]


BidsPresentRows[rows_] := {
	Append[Most[#], Switch[Last[#], 
		True, "yes", 
		False, Style["missing", Red, Bold], 
		_, Style[Last[#], Red, Bold]
	]],	Last[#] =!= True
}& /@ rows


(* ::Subsubsection::Closed:: *)
(*BidsCustomConfig*)


BidsCustomStages[config_, dir_, parts_] := Block[{dicDir, srcNames, stages},
	(*dicom data folder, the plain subject folder is also tried for session 001*)
	dicDir = BidsFolder[config, dir, "dicomData"];
	srcNames = Join[{parts["sub"]<>"_"<>parts["ses"]}, If[parts["ses"] === "001", {parts["sub"]}, {}]];
	(*source stage first, then the raw, derived and merged stages*)
	stages = Join[
		{{ConfigLookup[config, "folders", "dicomData"], SelectFirst[FileNameJoin[{dicDir, #}]& /@ srcNames, DirectoryQ, Missing[]]}},
		({ConfigLookup[config, "folders", #], GenerateBidsFolderName[BidsFolder[config, dir, #], parts]})& /@ {"rawData", "derivedData", "mergeData"}
	];
	(*keep the stages whose subject folder exists*)
	Select[stages, DirectoryQ[#[[2]]]&]
]

BidsCustomRead[folder_, name_] := Block[{file, conf},
	(*config file of the stage, Missing when there is none*)
	file = BidsConfigFile[folder, name];
	(*parse quietly, $Failed unless it is an association*)
	conf = If[MissingQ[file], Missing[], Quiet@Import[file, "RawJSON"]];
	If[MissingQ[conf] || AssociationQ[conf], conf, $Failed]
]

BidsCustomLeaves[assoc_?AssociationQ, path_] := Join @@ KeyValueMap[BidsCustomLeaves[#2, Append[path, #1]]&, assoc]

BidsCustomLeaves[val_, path_] := {{path, val}}

BidsCustomText[val_] := Block[{str},
	str = TextString[val];
	If[StringLength[str] > 80, StringTake[str, 77]<>"...", str]
]

BidsCustomRow[datasets_, path_, val_] := Block[{dat, study},
	(*dataset name and the value at the same path in the study config*)
	dat = First[path];
	study = Fold[If[AssociationQ[#1] && KeyExistsQ[#1, #2], #1[#2], Missing[]]&, datasets, path];
	{
		If[KeyExistsQ[datasets, dat], dat, dat<>" (not in config, ignored)"],
		StringRiffle[Rest[path], "."],
		If[MissingQ[study], "", BidsCustomText[study]],
		BidsCustomText[val]
	}
]

BidsCustomSettings[custom_?AssociationQ, datasets_?AssociationQ] :=
	(*one row per leaf of the custom patch (the first key of its path is the dataset), sorted by dataset and setting*)
	Sort[BidsCustomRow[datasets, #1, #2]& @@@ BidsCustomLeaves[custom, {}]]

BidsCustomProblem[stage_, text_] := {{stage, "custom config", "", Style[text, Red, Bold]}, True}

BidsCustomNorm[assoc_?AssociationQ] := KeySort[BidsCustomNorm /@ assoc]

BidsCustomNorm[val_] := val

BidsCustomRows[config_, dir_, {_, parts_, _}] := Block[{name, stages, reads, k, ref, refName},
	(*config file name of the subject and the config read of each stage*)
	name = GenerateBidsName[parts];
	stages = BidsCustomStages[config, dir, parts];
	reads = BidsCustomRead[#[[2]], name]& /@ stages;
	(*the first stage with a config is the reference*)
	k = Length[TakeWhile[reads, MissingQ]] + 1;
	If[k > Length[stages], Return[{}, Block]];
	ref = reads[[k]];
	refName = stages[[k, 1]];
	If[ref === $Failed, Return[{BidsCustomProblem[refName, "unreadable"]}, Block]];
	(*settings of the reference, then the later stages without the config, unreadable or with other content*)
	Join[
		{#, False}& /@ BidsCustomSettings[ref, Join[
			Replace[Lookup[config, "datasets", <||>], Except[_?AssociationQ] -> <||>],
			KeyTake[config, {"analysis"}]
		]],
		BidsCustomProblem[#1, Which[
			MissingQ[#2], "not copied",
			#2 === $Failed, "unreadable",
			True, "differs from "<>refName
		]]& @@@ Select[Drop[Thread[{stages[[All, 1]], reads}], k], BidsCustomNorm[#[[2]]] =!= BidsCustomNorm[ref]&]
	]
]


(* ::Subsubsection::Closed:: *)
(*CheckBidsOutput*)


Options[CheckBidsOutput] = {ProcessSubjects -> All}

SyntaxInformation[CheckBidsOutput] = {"ArgumentsPattern" -> {_, _, OptionsPattern[]}};

CheckBidsOutput[dir_?StringQ, step:"Convert", OptionsPattern[]] :=
	BidsCheckView[dir, OptionValue[ProcessSubjects], step, {"Dataset", "Label", "File", "Present"}]


(* ::Subsubsection::Closed:: *)
(*CheckCustomConfigs*)


Options[CheckCustomConfigs] = {ProcessSubjects -> All}

SyntaxInformation[CheckCustomConfigs] = {"ArgumentsPattern" -> {_, OptionsPattern[]}};

CheckCustomConfigs[dir_?StringQ, OptionsPattern[]] :=
	BidsCheckView[dir, OptionValue[ProcessSubjects], "Custom", 
		{{"", "", "Normal config", "Custom config"}, {"Dataset", "Setting", "Value", "Value"}}]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsConfig*)


Options[MuscleBidsConfig] = {ProcessSubjects -> All}

SyntaxInformation[MuscleBidsConfig] = {"ArgumentsPattern" -> {_, OptionsPattern[]}};

MuscleBidsConfig[dir_?StringQ, OptionsPattern[]] := Block[{subs},
	subs = OptionValue[ProcessSubjects];
	(*one tab per config tool, each scans its data now unless the views are lazy*)
	TabView[{
		"Full config" -> BidsFullConfigView[dir],
		"Custom config" -> CheckCustomConfigs[dir, ProcessSubjects -> subs],
		"Config labels" -> CheckConfigLabels[dir, subs],
		"Protocol names" -> ViewProtocolNames[dir, ProcessSubjects -> subs]
	}, ControlPlacement -> Top]
]


BidsFullConfigView[dir_] := DynamicModule[{cfgView, cfgTime},
	(*the config is cheap to read, so also a lazy view loads it now*)
	cfgView = BidsFullConfig[dir];
	cfgTime = DateString["Time"];
	Column[{
		Row[{
			Button["Reload",
				cfgView = BidsFullConfig[dir];
				cfgTime = DateString["Time"]
			, Method -> "Queued"], "  ",
			Dynamic["loaded at "<>cfgTime]
		}],
		Dynamic[cfgView]
	}]
]


BidsFullConfig[dir_] := If[BidsConfigQ[dir], ViewConfig[dir], "No valid config file found in the folder"]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsCheck*)


Options[MuscleBidsCheck] = {ProcessSubjects -> All, BidsOutputImages -> "All"}

SyntaxInformation[MuscleBidsCheck] = {"ArgumentsPattern" -> {_, OptionsPattern[]}};

MuscleBidsCheck[dir_?StringQ, OptionsPattern[]] := Block[{subs, imOut},
	{subs, imOut} = OptionValue[{ProcessSubjects, BidsOutputImages}];
	(*one tab per check tool, each scans its data now unless the views are lazy, the report scans on export*)
	TabView[{
		"Convert output" -> CheckBidsOutput[dir, "Convert", ProcessSubjects -> subs],
		"Check files" -> ManageCheckFiles[dir, ProcessSubjects -> subs, BidsOutputImages -> imOut],
		"Report" -> BidsReportView[dir, subs, imOut]
	}, ControlPlacement -> Top]
]


(* ::Subsubsection::Closed:: *)
(*ManageCheckFiles*)


Options[ManageCheckFiles] = {ProcessSubjects -> All, BidsOutputImages -> "All"}

SyntaxInformation[ManageCheckFiles] = {"ArgumentsPattern" -> {_, OptionsPattern[]}};

ManageCheckFiles[dir_?StringQ, OptionsPattern[]] := BidsCheckFilesView[dir, OptionValue[ProcessSubjects], OptionValue[BidsOutputImages]]


BidsCheckFilesView[dir_?StringQ, subs_, imOut_] /; ExpandFileName[dir] =!= dir := BidsCheckFilesView[ExpandFileName[dir], subs, imOut]

BidsCheckFilesView[dir_, subs_, imOut_] := With[{
		scan0 = If[$BidsLazy, {None, <||>}, BidsScanChecks[dir, subs, imOut]],
		t0 = If[$BidsLazy, "not scanned yet", DateString["Time"]]
	},
	DynamicModule[{checks, stat, time, sel, upd, ind, sub, page, verRef, verExact, scan, exist, row, delFiles, buttons, tab},
		(*scan result and time, a lazy view (GUI tab) has no scan result until Reload*)
		{checks, stat} = scan0;
		time = t0;
		(*the state of the tabs and the selection*)
		sel = {};
		upd = 0;
		ind = 1;
		sub = <||>;
		page = <||>;
		(*the version to highlight, exact or this version and newer*)
		verRef = QMRITools`$InstalledVersion;
		verExact = True;

		(*scan the expected check files and read the status of each*)
		(*an empty selection gives the message instead of check files*)
		scan = (
			{checks, stat} = If[Setting[subs] === {}, {"Select subjects or tick All subjects", <||>}, BidsScanChecks[dir, subs, imOut]];
			time = DateString["Time"];
			upd++
		)&;

		(*check file exists, its status was read during the scan*)
		exist = (Lookup[stat, #, None] =!= None)&;

		(*cells of one check file and if it is bad: missing, unreadable or error*)
		row = Function[{nam, base}, Block[{st, cls, vals},
			st = Lookup[stat, base, None];
			cls = BidsCheckClass[st];
			vals = If[AssociationQ[st], Lookup[st, {"Check", "Version", "Date"}, ""], {"", "", ""}];
			(*bad status in red*)
			If[cls =!= "", vals[[1]] = Style[cls, Red, Bold]];
			(*matching version in dark green*)
			If[BidsVersionMatchQ[vals[[2]], verRef, verExact], vals[[2]] = Style[vals[[2]], Darker[Green], Bold]];
			{Join[{
				If[exist[base],
					Checkbox[Dynamic[
						MemberQ[sel, base],
						(sel = If[#, Union[sel, {base}], DeleteCases[sel, base]])&
					]],
					""
				],
				nam, BidsCheckName[nam, base]
			}, vals], cls =!= ""}
		]];

		(*confirm with the file list and delete the selected check files of one tab*)
		delFiles = Function[{step, list}, Block[{del, msg},
			del = Intersection[sel, list[[All, 2]]];
			msg = Column[{
				"Delete "<>ToString[Length[del]]<>" check files? The next run of "<>step<>" processes them again.",
				Pane[Column[FileNameTake /@ del], ImageSize -> {UpTo[600], UpTo[300]}, Scrollbars -> Automatic]
			}];
			If[del =!= {} && ChoiceDialog[msg],
				Quiet@DeleteFile[Select[(#<>"_check.json")& /@ del, FileExistsQ]];
				stat = Join[stat, AssociationThread[del -> None]];
				sel = Complement[sel, del];
				upd++
			]
		]];

		(*buttons act on the check files of one tab*)
		buttons = Function[{step, list}, Column[{Row[{
			Button["Select all", sel = Union[sel, Select[list[[All, 2]], exist]]],
			Button["Deselect all", sel = Complement[sel, list[[All, 2]]]],
			Button["Delete selected", delFiles[step, list], Method -> "Queued"],
			(*Reload scans the expected check files again, Refresh status only reads the known ones*)
			Button["Reload", scan[], Method -> "Queued"],
			Button["Refresh status",
				stat = BidsCheckStatus[checks];
				time = DateString["Time"];
				upd++
			, Method -> "Queued"]
		}], Row[{
			(*the version to highlight, shared by all tabs*)
			"Version ",
			InputField[Dynamic[verRef], String, FieldSize -> 6],
			" ",
			Checkbox[Dynamic[verExact]],
			" exact (else this and newer)",
			Dynamic["  "<>ToString[Length[Intersection[sel, list[[All, 2]]]]]<>" selected, scanned at "<>time]
		}]}]];

		(*buttons above the table of one tab, 100 rows per page since every row has a Dynamic checkbox*)
		tab = Function[{step, list}, With[{key = Hash[list], pages = Partition[list, UpTo[100]]}, Column[{
			buttons[step, list],
			If[Length[pages] > 1,
				(*a dropdown when the bar gets too wide*)
				Row[{"Page ", If[Length[pages] > 20, PopupMenu, SetterBar][Dynamic[Lookup[page, key, 1], (page = Append[page, key -> #])&], Range[Length[pages]]]}],
				Nothing
			],
			Dynamic[
				upd;
				verRef;
				verExact;
				BidsTable[row @@@ pages[[Min[Lookup[page, key, 1], Length[pages]]]], {"", "Subject", "Check file", "Status", "Version", "Date"}]
			]
		}]]];

		(*tabs per step and data type, with an All tab when there is more than one data type*)
		Dynamic[
			If[checks === None || StringQ[checks],
				Row[{Button["Reload", scan[], Method -> "Queued"], "  "<>If[StringQ[checks], checks, "Not scanned yet, press Reload"]}],
				TabView[KeyValueMap[Function[{step, list}, step -> If[list === {}, "No check files expected",
					TabView[Join[
						KeyValueMap[#1 -> tab[step, #2]&, GroupBy[list, First -> Rest]],
						If[Length[Union[list[[All, 1]]]] > 1, {"All" -> tab[step, list[[All, 2;;]]]}, {}]
					],
						Dynamic[Lookup[sub, step, 1], (sub = Append[sub, step -> #])&], ControlPlacement -> Left]
				]], checks], Dynamic[ind], ControlPlacement -> Left]
			]
		]
	]
]


(*a check file version equal to ref, or when not exact equal or newer, non numeric versions never match*)
BidsVersionMatchQ[ver_?StringQ, ref_?StringQ, exact_] /; AllTrue[{ver, ref}, StringMatchQ[#, DigitCharacter.. ~~ ("." ~~ DigitCharacter..)...]&] := Block[{v, r},
	v = PadRight[ToExpression[StringSplit[ver, "."]], 4];
	r = PadRight[ToExpression[StringSplit[ref, "."]], 4];
	If[TrueQ[exact], v === r, Order[v, r] <= 0]
]

BidsVersionMatchQ[___] := False


BidsScanChecks[dir_, subs_, imOut_] := Block[{checks},
	(*expected check files and the status of each*)
	checks = BidsCheckFiles[dir, subs, imOut];
	{checks, BidsCheckStatus[checks]}
]


BidsCheckStatus[checks_] := Block[{bases},
	(*file base of every expected check file*)
	bases = DeleteDuplicates[Last /@ Catenate[Values[checks]]];
	(*status of each*)
	AssociationThread[bases, BidsReadCheck /@ bases]
]

BidsReadCheck[base_] := Block[{file, json},
	(*None is missing, $Failed is unreadable, else the content*)
	file = base<>"_check.json";
	If[!FileExistsQ[file], Return[None, Block]];
	json = Quiet@ImportJSON[file];
	If[AssociationQ[json], json, $Failed]
]


BidsCheckClass[st_] := Which[
	(*problem class of a check file status: missing, unreadable or error, "" when ok*)
	st === None, "missing",
	!AssociationQ[st], "unreadable",
	Lookup[st, "Check", ""] === "error", "error",
	True, ""
]

BidsCheckName[subj_, base_] := StringReplace[
	(*check file name without the subject prefix*)
	FileNameTake[base], StartOfString ~~ subj ~~ "_" -> ""
]


BidsCheckFiles[dir_, subs_, imOut_] := Block[{config, sets, der, mer, ana, anDis},
	{config, sets} = BidsSubjectList[dir, subs];
	(*output folders and analysis datasets*)
	{der, mer, ana} = BidsFolder[config, dir, #]& /@ {
			"derivedData", "mergeData", "analysis"
		};
	anDis = If[KeyExistsQ[config, "analysis"], 
		Quiet@CheckDataDescription[config["analysis"], "MuscleBidsAnalysis"], 
		{}
	];
	anDis = If[ListQ[anDis], 
		Select[anDis, !KeyExistsQ[#, $Failed]&], 
		{}
	];

	(*expected check files of all subjects grouped per step*)
	AssociationThread[bidsCheckSteps, Lookup[GroupBy[
		Flatten[BidsCheckFiles[{der, mer, ana}, #, anDis, imOut]& /@ sets, 1], First -> Rest
	], bidsCheckSteps, {}]]
]


BidsCheckFiles[{der_, mer_, ana_}, {fol_, parts_, datDis_}, anDis_, imOut_] := Block[{
		nam, typ, files, sets, base, partsO, dixMet
	},
	nam = GenerateBidsName[parts];
	dixMet = {"Dixon-S", "Dixon-P", "Dixon", "Dixon-B", "Dixon-A"};
	Join[
		Flatten[Table[
			typ = dat["Type"];
			(*raw input files of the dataset as sets*)
			files = BidsJsonFiles[FileNameJoin[{fol, dat["InFolder"]}], BidsStackNames[Lookup[dat, "Label", {}], Lookup[dat, "Class", ""]]];
			sets = If[files === {}, {}, PartitionBidsName[FileBaseName /@ files]];
			sets = DeleteDuplicates@If[MemberQ[{"megre", "tse", "mese"}, typ],
				Append[#, "suf" -> {First[#["suf"]]}]& /@ sets,
				sets
			];
			base = GenerateBidsFileName[der, #]& /@ sets;
			Join[
				(*process, dwi prep and fit if the method is processed*)
				If[typ === "dwi",
					{"Process", typ, nam, #<>"_prep"}& /@ base,
					{}
				],
				If[MemberQ[Lookup[<|"megre" -> dixMet, "tse" -> dixMet, "dwi" -> {"DTI"}, "mese" -> {"EPGT2", "Exp"}|>, 
						typ, {}], dat["Process", "Method"]],
					{"Process", typ, nam, #}& /@ base,
					{}
				],
				(*merge, segment and tractography output, only for datasets with raw input*)
				If[sets === {},
					{},
					Join[
						If[KeyExistsQ[dat, "Merging"],
							{{"Merge", typ, nam, BuildBidsNameFromConfig[{mer, parts}, dat]}},
							{}
						],
						If[KeyExistsQ[dat, "Segment"],
							{"Segment", typ, nam,
								ConvertExtension@BuildBidsNameFromConfig[{mer, parts}, {dat, datDis},
									{dat["Key"], "seg", BidsSegTag[#], typ}]
							}& /@ BidsSegMethods[dat],
							{}
						],
						If[KeyExistsQ[dat, "Tractography"],
							{{"Tractography", typ, nam,
								ConvertExtension@BuildBidsNameFromConfig[{mer, parts}, {dat, datDis},
									Join[dat["Tractography", "Target"][[;;-2]], {"trk"}]]
							}},
							{}
						]
					]
				]
			]
		, {dat, datDis}], 1](*close dataset loop*),
		(*analysis xls and images per analysis dataset*)
		Flatten[(
			typ = #["Key"];
			partsO = If[typ === "Default",
				parts,
				Join[<|BidsKeyName[#["Analysis", "Class"]] -> StringStrip@typ|>, parts]
			];
			{
				"Analysis", If[typ === "Default", #, typ<>" "<>#], nam,
				FileNameJoin[{GenerateBidsFolderName[ana, partsO], GenerateBidsName[<|partsO, "suf" -> {#}|>]}]
			}& /@ If[imOut === "None", {"xls"}, {"xls", "img"}]
		)& /@ anDis, 1]
	]
]


(* ::Subsubsection::Closed:: *)
(*BidsReportData*)


BidsReportScope[step_] := If[step === "All", bidsReportSteps, {step}]


BidsReportData[dir_, subs_, imOut_, step_] := Block[{
		config, sets, configOK, datasets, names, scope, checked,
		tables, checkSteps, custom, tabRows, checks, stat, checkRows, rows
	},
	(*config and subject folders of the study*)
	{config, sets} = BidsSubjectList[dir, subs];
	(*config validity and the largest number of datasets of a subject*)
	configOK = BidsConfigQ[dir];
	datasets = Max[Prepend[Length[Last[#]] & /@ sets, 0]];
	(*dataset names of all subjects*)
	names = DeleteDuplicates[Flatten[Lookup[Last[#], "Key", {}]& /@ sets]];

	(*steps to check, without a valid config only the protocol names*)
	scope = BidsReportScope[step];
	checked = If[configOK,
		scope,
		Select[scope, # === "Protocol names" &]
	];
	tables = Select[checked, MemberQ[bidsTableSteps, #] &];
	checkSteps = Select[checked, MemberQ[bidsCheckSteps, #] &];
	(*reset the protocol names cache*)
	$BidsScan = <||>;
	(*custom config scan of the subjects, once for the step*)
	custom = If[MemberQ[tables, "Custom configs"],
		(GenerateBidsName[#[[2]]] -> BidsCustomRows[config, dir, #])& /@ sets,
		{}
	];
	(*problem rows of the table steps*)
	tabRows = Association[(# -> BidsReportRows[#, sets, dir, custom])& /@ tables];
	(*expected check files of the check steps and their status*)
	checks = If[checkSteps === {},
		<||>,
		KeyTake[BidsCheckFiles[dir, subs, imOut], checkSteps]
	];
	stat = BidsCheckStatus[checks];
	(*problem rows of the check steps*)
	checkRows = Association[
		Function[st,
			st -> Catenate[BidsReportCheckRow[st, #, stat, dir]& /@ checks[st]]
		] /@ checkSteps
	];

	(*problem rows per step, grouped by class in the fixed class order*)
	rows = Map[KeyTake[GroupBy[#, First -> Last], bidsReportClasses]&, Join[tabRows, checkRows]];
	<|
		"Subjects" -> Length[sets],
		"Datasets" -> datasets,
		"DatasetNames" -> names,
		"ConfigOK" -> configOK,
		"Checked" -> checked,
		"Files" -> Map[Length, checks],
		"Info" -> <|"Custom configs" -> BidsCustomInfo[custom]|>,
		"CustomSubjects" -> Length[Select[custom, Length[Last[#]] > 0 &]],
		"Rows" -> rows
	|>
]


BidsReportRows[step_, sets_, dir_, custom_] := Block[{what},
	(*custom configs come from the scan of the subjects*)
	If[step === "Custom configs",
		Return[BidsCustomItems[custom], Block]
	];
	(*code of the table step in BidsCheckRows*)
	what = Switch[step, "Protocol names", "Protocol", "Config labels", "Labels", "Convert", "Convert"];

	(*problem rows of each subject, with the session folder of its dataset entry*)
	Catenate@Table[
		BidsReportRow[what, GenerateBidsName[entry[[2]]], #[[1]], entry[[1]], dir]& /@
			Select[BidsCheckRows[entry, what], Last]
	, {entry, sets}]
]


BidsCustomItems[custom_] := Catenate@Table[
	BidsCustomItem[pair[[1]], #]& /@ Select[pair[[2]], Last]
, {pair, custom}]


BidsCustomInfo[custom_] := Catenate@Table[
	BidsCustomInfoRow[pair[[1]], #[[1]]]& /@ Select[pair[[2]], !Last[#] &]
, {pair, custom}]


BidsCustomItem[subj_, {cells_, True}] := Block[{plain, text, cls},
	(*plain text cells, without Style*)
	plain = cells /. Style[x_, ___] :> x;
	text = plain[[4]];

	(*unreadable stage or a stage that differs from the reference*)
	cls = If[text === "unreadable", "unreadable", "outdated"];
	BidsReportItem[cls, subj, plain[[1]], "custom config", "", <|"Detail" -> text|>]
]


BidsCustomInfoRow[subj_, cells_] := <|
	"Subject" -> subj,
	"Dataset" -> cells[[1]],
	"Setting" -> cells[[2]],
	"Study value" -> cells[[3]],
	"Custom value" -> cells[[4]]
|>


BidsReportItem[cls_, subj_, type_, name_, log_, extra_] := {
	cls, 
	Join[<|"Subject" -> subj, "Type" -> type, "Name" -> name, "Log" -> log|>, extra]
}


BidsReportRow[what_, subj_, rowCells_, folder_, dir_] := Block[{cells},
	(*plain text cells, without Style*)
	cells = rowCells /. Style[x_, ___] :> x;

	(*class, data type, name and the extra values of the row*)
	Switch[what,
		"Protocol", BidsReportItem["duplicate", subj, "", cells[[2]], "", <|"Series" -> ToString[cells[[1]]]|>],
		"Labels", BidsReportItem["missing", subj, cells[[1]], cells[[2]], "", <||>],
		"Convert", BidsReportItem["missing", subj, cells[[1]], cells[[2]], BidsLogFile[dir, folder, subj, "Convert"],
			<|"Detail" -> Which[
				cells[[3]] === "no json found", "no json found",
				cells[[4]] === "json empty", "json empty: "<>cells[[3]],
				True, "nii missing: "<>cells[[3]]
			]|>
		]
	]
]


BidsReportCheckRow[step_, {type_, subj_, base_}, stat_, dir_] := Block[{st, cls, date},
	(*status of the check file and its problem class*)
	st = Lookup[stat, base, None];
	cls = BidsCheckClass[st];
	(*date of an error check file, empty for the other classes*)
	date = If[cls === "error", Lookup[st, "Date", ""], ""];

	(*only problem files get a row*)
	If[cls === "",
		{},
		{BidsReportItem[
			cls, subj, type, BidsCheckName[subj, base],
			BidsLogFile[dir, BidsSessionFolder[base, subj], subj, step],
			<|"Date" -> date|>
		]}
	]
]


BidsSessionFolder[base_, subj_] := Block[{parts, pos},
	(*folder of the subject session above the file, "" when there is none*)
	parts = FileNameSplit[base];

	(*last path part named as the subject session*)
	pos = Flatten[Position[parts, Last[StringSplit[subj, "_"]]]];
	If[pos === {}, "", FileNameJoin[Take[parts, Last[pos]]]]
]


BidsLogFile[dir_, folder_, subj_, step_] := Block[{file},
	(*log file of the step for the subject, "" when the folder is unknown*)
	file = If[StringQ[folder] && folder =!= "", FileNameJoin[{folder, subj<>"_BIDS"<>step<>".log"}], ""];

	(*path relative to the study folder when the file exists, else ""*)
	If[FileExistsQ[file], FileNameDrop[ExpandFileName[file], FileNameDepth[ExpandFileName[dir]]], ""]
]


BidsReportSection[level_, title_, step_, cls_, rows_] := <|
	"Level" -> level, 
	"Title" -> title, 
	"Step" -> step, 
	"Class" -> cls,
	"Columns" -> If[rows === None, None, BidsReportColumns[step, cls]],
	"Rows" -> rows
|>


BidsReportAllSections[byStep_, cls_] := Block[{steps, n},
	(*steps with rows of the class and the total of the class*)
	steps = Select[Keys[byStep], KeyExistsQ[byStep[#], cls] &];
	n = Total[Length[byStep[#][cls]] & /@ steps];

	(*class heading, then one table per step*)
	Prepend[
		BidsReportSection[3, #<>" ("<>ToString[Length[byStep[#][cls]]]<>")", #, cls, byStep[#][cls]] & /@ steps,
		BidsReportSection[2, cls<>" ("<>ToString[n]<>")", "", cls, None]
	]
]


BidsReportStepSections[step_, rowsByClass_, classes_] :=
	(*step heading, then one table per class*)
	Prepend[
		BidsReportSection[3, #<>" ("<>ToString[Length[rowsByClass[#]]]<>")", step, #, rowsByClass[#]] & /@ classes,
		BidsReportSection[2, step, step, "", None]
	]


BidsReportLayout[data_, step_] := Block[{
		head, scope, checked, unchecked, byStep, classes, summary, sections, infoRows, infoSections, fields, notes
	},
	head = data["Head"];
	(*steps in the report, the one step or all of them*)
	scope = BidsReportScope[step];
	(*checked steps are summarised, the other steps only get a note*)
	checked = Select[scope, MemberQ[data["Checked"], #] &];
	unchecked = Select[scope, !MemberQ[data["Checked"], #] &];
	(*problem rows of each checked step*)
	byStep = Association[(# -> Lookup[data["Rows"], #, <||>])& /@ checked];
	(*classes that occur, in fixed order*)
	classes = Select[bidsReportClasses, MemberQ[Catenate[Keys /@ Values[byStep]], #] &];
	
	(*summary: column names and one row per checked step with its count per class and in total*)
	summary = If[classes === {},
		<|"Title" -> "Summary", "Head" -> {}, "Rows" -> {}|>,
		<|
			"Title" -> "Summary",
			"Head" -> Join[{"Step"}, classes, {"Total"}],
			"Rows" -> KeyValueMap[
				Join[
					{#1},
					Length /@ Lookup[#2, classes, {}],
					{Total[Length /@ Values[#2]]}
				]&,
				byStep
			]
		|>
	];

	(*sections: class then step for all steps, step then class for one step*)
	sections = If[classes === {},
		{},
		If[step === "All",
			Catenate[BidsReportAllSections[byStep, #] & /@ classes],
			BidsReportStepSections[step, byStep[step], classes]
		]
	];

	(*info section of the custom config settings, not a problem*)
	infoRows = Lookup[data["Info"], "Custom configs", {}];
	infoSections = If[infoRows === {},
		{},
		{BidsReportSection[2, "Custom configs ("<>ToString[Length[infoRows]]<>" settings)", "Custom configs", "info", infoRows]}
	];

	(*header fields, the custom configs only when they are checked*)
	fields = Join[
		{
			"Study" -> head["Study"],
			"Date" -> head["Date"],
			"QMRITools version" -> head["Version"],
			"Subjects" -> head["Subjects"],
			"Datasets" -> If[head["DatasetNames"] === {}, "none", StringRiffle[head["DatasetNames"], ", "]]
		},
		If[MemberQ[checked, "Custom configs"],
			{"Custom configs" -> ToString[data["CustomSubjects"]]<>" of "<>ToString[head["Subjects"]]<>" subjects"},
			{}
		]
	];

	(*notes: config problem, unchecked steps, and the reason when nothing is listed*)
	notes = Join[
		If[head["ConfigOK"] === False,
			{"The config file is missing or invalid, the default folders were used."},
			{}
		],
		If[unchecked === {},
			{},
			{"Not checked: the config file is missing or invalid. Steps: "<>StringRiffle[unchecked, ", "]<>"."}
		],
		Which[
			classes =!= {}, {},
			head["Subjects"] === 0, {"Not checked: no subjects found."},
			head["Datasets"] === 0, {"Not checked: no datasets in the config."},
			True, {"No problems found."}
		]
	];

	<|
		"Title" -> "Muscle-BIDS problem report",
		"Fields" -> fields,
		"Notes" -> notes,
		"Summary" -> summary,
		"Sections" -> Join[sections, infoSections]
	|>
]


BidsReportMarkdown[layout_] := Block[{lines},
	(*title, fields and notes, then the summary and the sections*)
	lines = Join[
		BidsReportHeader[layout],
		BidsReportSummary[layout["Summary"]],
		Catenate[BidsReportTable /@ layout["Sections"]]
	];
	StringRiffle[lines, "\n"]
]


BidsReportHeader[layout_] :=
	(*title, one line per field, then the notes as quotes*)
	Join[
		{"# "<>layout["Title"], ""},
		("- "<>ToString[First[#]]<>": "<>BidsReportCell[ToString[Last[#]], True]) & /@ layout["Fields"],
		{""},
		Catenate[({"> "<>#, ""}) & /@ layout["Notes"]]
	]


BidsReportSummary[summary_] :=
	(*no lines when the summary has no rows*)
	If[summary["Rows"] === {}, {},
		{
			"## "<>summary["Title"], 
			"", 
			BidsReportGrid[summary["Head"], 
			Map[BidsReportCell[#, False]&, summary["Rows"], {2}]], 
			""
		}
	]


BidsReportTable[section_] := Block[{heading, cols, cellRow, grid},
	(*heading of the section*)
	heading = StringRepeat["#", section["Level"]]<>" "<>section["Title"];

	(*heading-only section has no table*)
	If[section["Rows"] === None,
		{heading, ""},
		cols = section["Columns"];
		cellRow = Function[row,
			MapThread[BidsReportCell[Lookup[row, #1, ""], #2]&, {cols["Keys"], cols["Code"]}]
		];
		grid = BidsReportGrid[cols["Head"], cellRow /@ section["Rows"]];
		{heading, "", grid, ""}
	]
]


BidsReportColumns[step_, cls_] := Block[{spec, head, keys, codes},
	(*column names, keys of the row and the keys shown as code*)
	spec = Switch[step,
		(*-------------- protocol names --------------*)
		"Protocol names", {
			{"Subject", "Series", "Protocol name"}, 
			{"Subject", "Series", "Name"}, 
			{}
		},
		(*-------------- config labels --------------*)
		"Config labels", {
			{"Subject", "Dataset", "Label"},
			{"Subject", "Type", "Name"},
			{}
		},
		(*-------------- converted output --------------*)
		"Convert", {
			{"Subject", "Dataset", "Label", "Detail", "Log"},
			{"Subject", "Type", "Name", "Detail", "Log"},
			{"Log"}
		},
		(*-------------- custom configs, problems and settings --------------*)
		"Custom configs", If[cls === "info",
			{
				{{"", "", "", "Normal config", "Custom config"}, {"Subject", "Dataset", "Setting", "Value", "Value"}},
				{"Subject", "Dataset", "Setting", "Study value", "Custom value"},
				{"Setting"}
			},
			{
				{"Subject", "Stage", "Problem"},
				{"Subject", "Type", "Detail"},
				{}
			}
		],
		(*-------------- check files, error with its date --------------*)
		_, If[cls === "error",
			{
				{"Subject", "Type", "Check file", "Date", "Log"},
				{"Subject", "Type", "Name", "Date", "Log"},
				{"Name", "Log"}
			},
			{
				{"Subject", "Type", "Check file", "Log"},
				{"Subject", "Type", "Name", "Log"},
				{"Name", "Log"}
			}
		]
	];
	{head, keys, codes} = spec;
	<|
		"Head" -> head,
		"Keys" -> keys,
		"Code" -> (MemberQ[codes, #] & /@ keys)
	|>
]


BidsReportCell[val_, isCode_] := Block[{txt},
	(*text of the cell on one line*)
	txt = StringReplace[ToString[val], "\n" -> " "];
	
	(*code cells: backtick becomes a quote and pipes are escaped, other cells escape the markdown characters*)
	If[isCode,
		txt = StringReplace[txt, {"`" -> "'", "|" -> "\\|"}],
		txt = StringReplace[txt, {
			"\\" -> "\\\\", "`" -> "\\`", "*" -> "\\*", "_" -> "\\_", "<" -> "\\<",
			">" -> "\\>", "[" -> "\\[", "]" -> "\\]", "|" -> "\\|"
		}]
	];
	
	(*empty stays empty, code goes in backticks*)
	Which[txt === "", "", isCode, "`"<>txt<>"`", True, txt]
]


BidsReportGrid[head_?MatrixQ, rows_] := BidsReportGrid[
	(*markdown has one header row, the group label goes in front of the column name*)
	MapThread[If[#1 === "", #2, #1<>" "<>ToLowerCase[#2]]&, head], rows
]

BidsReportGrid[head_, rows_] := StringRiffle[Join[
	{"| "<>StringRiffle[head, " | "]<>" |", "|"<>StringRepeat["---|", Length[head]]},
	("| "<>StringRiffle[#, " | "]<>" |")& /@ rows
], "\n"]


(* ::Subsubsection::Closed:: *)
(*BidsReportPdf*)


BidsReportPdf[layout_, file_] := Block[{cells, nb},
	(*title, fields, notes, summary and the sections as cells*)
	cells = Join[
		{Cell[layout["Title"], "Title", FontFamily -> "Helvetica", FontSize -> 16, FontColor -> Black]},
		BidsReportGridCells[{}, List @@@ layout["Fields"], {False, False}],
		(Cell[#, "Text", FontSize -> 9, FontColor -> Black]& /@ layout["Notes"]),
		BidsReportSummaryCells[layout["Summary"]],
		Catenate[BidsReportSectionCells /@ layout["Sections"]]
	];
	(*margins of the cells*)
	cells = Append[Append[#, CellMargins -> {{0, 0}, {2, 2}}], LineSpacing -> {1, 0}]& /@ cells;

	(*A4 portrait with 50 pt margins and a white background*)
	nb = Notebook[cells,
		Background -> White,
		PageWidth -> 495,
		PrintingOptions -> {"PaperSize" -> {595, 842}, "PrintingMargins" -> {{50, 50}, {50, 50}}}
	];

	(*export the notebook as PDF*)
	Export[file, nb, "PDF"]
]


BidsReportSummaryCells[summary_] := Block[{head},
	(*no cells when the summary has no rows*)
	head = summary["Head"];
	If[summary["Rows"] === {},
		{},
		Prepend[
			BidsReportGridCells[head, summary["Rows"], ConstantArray[False, Length[head]]],
			Cell[summary["Title"], "Section", FontFamily -> "Helvetica", FontSize -> 12, FontColor -> Black]
		]
	]
]


BidsReportSectionCells[section_] := Block[{cols, body},
	(*columns of the table, none for a heading-only section*)
	cols = section["Columns"];
	(*cells of the rows, keyed by the column keys*)
	body = If[cols === None,
		{},
		BidsReportGridCells[
			cols["Head"],
			Map[Lookup[#, cols["Keys"], ""]&, section["Rows"]],
			cols["Code"]
		]
	];
	(*heading in the style of its level, then the table*)
	Prepend[body, Cell[
		section["Title"],
		Switch[section["Level"], 2, "Section", 3, "Subsection"],
		FontFamily -> "Helvetica",
		FontSize -> Switch[section["Level"], 2, 12, 3, 10],
		FontColor -> Black
	]]
]


BidsReportWrap[txt_String, n_] := Block[{tokens, lines},
	(*words split after a separator, words longer than a line are cut*)
	tokens = Catenate[
		If[StringLength[#] > n, StringJoin /@ Partition[Characters[#], UpTo[n]], {#}]& /@
			StringCases[txt, RegularExpression["[^\\\\/_ -]*[\\\\/_ -]|[^\\\\/_ -]+"]]
	];
	(*greedy fill of the lines*)
	lines = If[tokens === {},
		{""},
		Fold[
			If[StringLength[Last[#1]] + StringLength[#2] <= n,
				Append[Most[#1], Last[#1] <> #2],
				Append[#1, #2]
			]&,
			{First[tokens]},
			Rest[tokens]
		]
	];
	lines
]


BidsReportGridCells[head_, rows_, codes_] := Block[{
		hrows, all, body, adv, lens, fracs, chars, cellOf, rowOf, headBoxes, bgs, groups
	},
	(*header rows, none, one or a group row above the column names*)
	hrows = Which[head === {}, {}, MatrixQ[head], head, True, {head}];
	(*cell texts of the head and the rows on one line*)
	all = Map[StringReplace[ToString[#], "\n" -> " "]&, Join[hrows, rows], {2}];
	(*body rows without the head*)
	body = Drop[all, Length[hrows]];
	(*width of a character per column, wider for the monospace code columns*)
	adv = If[#, 5.6, 5.0]& /@ codes;
	(*longest text of each column in characters, at least 10 and at most 20 for code and 24 for text columns*)
	lens = MapThread[Max[10, Min[If[#2, 20, 24], Max[StringLength /@ #1]]]&, {Transpose[all], codes}];
	(*column fractions of the text width in proportion to the width of the longest text*)
	fracs = lens adv/Total[lens adv];
	(*characters per line of each column*)
	chars = Clip[Floor[(495 fracs - 6)/adv], {1, Infinity}];
	
	(*cell box of the wrapped lines as strings, monospace for code cells*)
	cellOf = Function[{txt, n, code, weight},
		(*one line is a plain string, more lines a grid without row spacing*)
		With[{lines = ToBoxes /@ BidsReportWrap[txt, n]},
			StyleBox[
				If[Length[lines] === 1,
					First[lines],
					GridBox[List /@ lines,
						GridBoxAlignment -> {"Columns" -> {{Left}}},
						GridBoxSpacings -> {"Rows" -> {{0}}}
					]
				],
				FontFamily -> If[code, "Courier", "Helvetica"],
				FontSize -> 8,
				FontColor -> Black,
				FontWeight -> weight,
				LineSpacing -> {1, 0},
				ShowStringCharacters -> False
			]
		]
	];

	(*one row of cell boxes with its font weight*)
	rowOf = Function[{cells, weight}, MapThread[cellOf[#1, #2, #3, weight]&, {cells, chars, codes}]];

	(*header row in bold*)
	headBoxes = rowOf[#, "Bold"]& /@ Take[all, Length[hrows]];
	(*background of the whole rows: grey header, then white and light grey alternating*)
	bgs = Table[If[EvenQ[i], GrayLevel[0.95], White], {i, Length[body]}];

	(*groups of 30 rows, one notebook cell each with the header, so that long tables paginate*)
	groups = Partition[Thread[{body, bgs}], UpTo[30]];
	Function[group,
		Cell[BoxData[GridBox[
			Join[headBoxes, (rowOf[#[[1]], "Plain"]&) /@ group],
			GridBoxAlignment -> {"Columns" -> {{Left}}, "Rows" -> {{Top}}},
			GridBoxSpacings -> {"Columns" -> {{1}}, "Rows" -> {{0.2}}},
			GridBoxBackground -> {"Rows" -> {Join[ConstantArray[GrayLevel[0.85], Length[hrows]], group[[All, 2]]]}},
			GridBoxItemSize -> {"Columns" -> {Scaled /@ fracs}}
		]], "Text"]
	] /@ groups
]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsReport*)


Options[MuscleBidsReport] = {ProcessSubjects -> All, BidsOutputImages -> "All"}

SyntaxInformation[MuscleBidsReport] = {"ArgumentsPattern" -> {_, _, _, OptionsPattern[]}};

MuscleBidsReport[dir_?StringQ, step_?StringQ, file_?StringQ, opts:OptionsPattern[]] /; ExpandFileName[dir] =!= dir := MuscleBidsReport[ExpandFileName[dir], step, file, opts]

MuscleBidsReport[dir_?StringQ, step_?StringQ, file_?StringQ, OptionsPattern[]] := Block[{
		subs, imOut, data, info, layout, path
	},
	(*study folder and step must be valid*)
	If[!BidsReportArgsQ[MuscleBidsReport, dir, step],
		Return[$Failed, Block]
	];
	(*file must be .md or .pdf*)
	If[!MemberQ[{"md", "pdf"}, ToLowerCase[FileExtension[file]]],
		Message[MuscleBidsReport::format];
		Return[$Failed, Block]
	];
	(*subjects and output images from the options*)
	{subs, imOut} = OptionValue[{ProcessSubjects, BidsOutputImages}];
	(*problem rows of the step and the subject count*)
	data = BidsReportData[dir, subs, imOut, step];
	(*study details for the header*)
	info = <|
		"Study" -> dir,
		"Date" -> DateString["ISODate"],
		"Version" -> QMRITools`$InstalledVersion,
		"Subjects" -> data["Subjects"],
		"Datasets" -> data["Datasets"],
		"DatasetNames" -> data["DatasetNames"],
		"ConfigOK" -> data["ConfigOK"]
	|>;
	(*neutral layout of the report*)
	layout = BidsReportLayout[Append[data, "Head" -> info], step];
	(*full path of the file, folder created when missing*)
	path = ExpandFileName[file];
	If[!DirectoryQ[DirectoryName[path]], CreateDirectory[DirectoryName[path]]];
	(*write md as UTF-8 text, pdf as notebook*)
	Switch[ToLowerCase[FileExtension[file]],
		"md", Export[path, BidsReportMarkdown[layout], "Text", CharacterEncoding -> "UTF-8"],
		"pdf", BidsReportPdf[layout, path]
	]
]


(* ::Subsubsection::Closed:: *)
(*BidsReportArgsQ*)


BidsReportArgsQ[fun_, dir_, step_] := Which[
	(*study folder must exist*)
	!DirectoryQ[dir],
		Message[MessageName[fun, "dir"], dir];
		False,
	(*step must be a step name or All*)
	!MemberQ[Append[bidsReportSteps, "All"], step],
		Message[MessageName[fun, "step"], step];
		False,
	True,
		True
]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsSummary*)


Options[MuscleBidsSummary] = {ProcessSubjects -> All, BidsOutputImages -> "All"}

SyntaxInformation[MuscleBidsSummary] = {"ArgumentsPattern" -> {_, _, OptionsPattern[]}};

MuscleBidsSummary[dir_?StringQ, step_?StringQ, opts:OptionsPattern[]] /; ExpandFileName[dir] =!= dir := MuscleBidsSummary[ExpandFileName[dir], step, opts]

MuscleBidsSummary[dir_?StringQ, step_?StringQ, OptionsPattern[]] := Block[{subs, imOut, data},
	(*study folder and step must be valid*)
	If[!BidsReportArgsQ[MuscleBidsSummary, dir, step],
		Return[$Failed, Block]
	];
	(*subjects and output images from the options*)
	{subs, imOut} = OptionValue[{ProcessSubjects, BidsOutputImages}];
	(*problem rows of the step*)
	data = BidsReportData[dir, subs, imOut, step];
	(*number of problems per step and class*)
	<|
		"ConfigOK" -> data["ConfigOK"],
		"Subjects" -> data["Subjects"],
		"Checked" -> data["Checked"],
		"Files" -> data["Files"],
		"Counts" -> Map[Length, data["Rows"], {2}]
	|>
]


(* ::Subsubsection::Closed:: *)
(*CheckBidsSubjects*)


SyntaxInformation[CheckBidsSubjects] = {"ArgumentsPattern" -> {_, _}};

CheckBidsSubjects[dir_?StringQ, subs_] /; ExpandFileName[dir] =!= dir := CheckBidsSubjects[ExpandFileName[dir], subs]

CheckBidsSubjects[dir_?StringQ, subs_] := Block[{config, dcm, raw, names},
	(*config of the study, default folders when it is missing*)
	config = Replace[Quiet@GetConfig[dir], Except[_Association] -> <||>];
	(*dicom folder names and raw session folders*)
	dcm = FileNameTake /@ Select[FileNames[All, BidsFolder[config, dir, "dicomData"]], DirectoryQ];
	raw = SelectBids[BidsFolder[config, dir, "rawData"], "ses"];
	(*the names to check, All gives all sessions*)
	names = If[subs === All || subs === "All",
		{All},
		Flatten[{subs}]
	];
	(*per name the sub-x_ses-y names of the dicom and raw folders it selects*)
	AssociationMap[DeleteDuplicates[GenerateBidsName /@ Join[
		SubNameToBids[FilterBidsSubjects[dcm, #, "Sub"], "Sub"],
		SubNameToBids[FilterBidsSubjects[raw, #]]
	]]&, names]
]


(* ::Subsubsection::Closed:: *)
(*BidsReportView*)


BidsReportFile[dir_, folder_, step_, format_] := Block[{name, stepName},
	(*study folder name without drive and path characters*)
	name = StringDelete[FileNameTake[ExpandFileName[dir]], {":", "\\", "/"}];
	(*study when nothing is left*)
	If[name === "", name = "study"];
	(*step name, All gives all*)
	stepName = If[step === "All", "all", StringReplace[step, " " -> "_"]];
	(*report file in the folder with the date of today*)
	FileNameJoin[{folder, name<>"_report_"<>stepName<>"_"<>DateString["ISODate"]<>"."<>format}]
]


BidsReportExport[dir_, subs_, imOut_, folder_, step_, format_] := Block[{file},
	(*file name of the report*)
	file = BidsReportFile[dir, If[folder === "", dir, folder], step, format];
	(*write the report, returns the file or $Failed*)
	MuscleBidsReport[dir, step, file, ProcessSubjects -> subs, BidsOutputImages -> imOut]
]


BidsReportView[dir_?StringQ, subs_, imOut_] /; ExpandFileName[dir] =!= dir := BidsReportView[ExpandFileName[dir], subs, imOut]

BidsReportView[dir_, subs_, imOut_] := DynamicModule[{
		format, folder, status, last, file, pick, export, busy
	},
	(*output format, output folder, status line and the last exported file*)
	format = "md";
	folder = dir;
	status = "";
	last = None;
	busy = "Working ...";

	(*export button of one step, disabled while an export runs*)
	export = Function[{label, step}, Button[label,
		If[Setting[subs] === {},
			status = "Select subjects or tick All subjects"
			,
			status = busy;
			file = CheckAbort[BidsReportExport[dir, subs, imOut, folder, step, format], $Failed];
			(*status and last file of the export*)
			If[StringQ[file],
				status = "Exported: "<>file;
				last = file
				,
				status = "Failed, see the messages"
			]
		]
		, Method -> "Queued", ImageSize -> 200, Enabled -> Dynamic[status =!= busy]]];

	Column[{
		(*format and folder rows*)
		Row[{Style["Format", Bold], "  ", RadioButtonBar[Dynamic[format], {"md", "pdf"}]}],
		Row[{Style["Folder", Bold], "  ", InputField[Dynamic[folder], String, FieldSize -> 50], "  ",
			Button["Browse",
				(*pick the output folder*)
				pick = SystemDialogInput["Directory", folder];
				If[StringQ[pick], folder = pick]
				, Method -> "Queued"]}],
		(*export of all steps and of the steps in two groups*)
		export["Export all steps", "All"],
		Row[{
			Column[Prepend[
				export[#, #]& /@ {"Protocol names", "Config labels", "Convert", "Custom configs"},
				Style["Set-up checks", Bold]
			], Spacings -> 1],
			"    ",
			Column[Prepend[
				export[#, #]& /@ {"Process", "Merge", "Segment", "Tractography", "Analysis"},
				Style["Pipeline steps", Bold]
			], Spacings -> 1]
		}, Alignment -> Top],
		(*status line with the open button of the last file*)
		Row[{Dynamic[status], "  ",
			Button["Open", SystemOpen[last], Enabled -> Dynamic[last =!= None], Method -> "Queued"]
		}]
	}, Spacings -> 1]
]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsGUI*)


Options[MuscleBidsGUI] = {BidsNewWindow -> True}

SyntaxInformation[MuscleBidsGUI] = {"ArgumentsPattern" -> {_., OptionsPattern[]}};

MuscleBidsGUI[opts:OptionsPattern[]] := MuscleBidsGUI["", opts]

MuscleBidsGUI[dir_?StringQ, OptionsPattern[]] := Block[{path},
	path = If[dir === "", "", ExpandFileName[dir]];
	If[OptionValue[BidsNewWindow],
		BidsGUIWindow[path],
		BidsGUIStudy[path]
	]
]


BidsGUIWindow[dir_] := Block[{load, names, code, window},
	(*the window has its own kernel, the name is only known in this front end session*)
	names = DeleteCases[CurrentValue[$FrontEndSession, EvaluatorNames], "MuscleBIDS" -> _];
	SetOptions[$FrontEndSession, EvaluatorNames -> Append[names, "MuscleBIDS" -> {"AutoStartOnLaunch" -> False}]];

	(*load the same package in that kernel and show the GUI*)
	load = QMRITools`GeneralTools`Private`PackageLoadContext[];
	code = "Get["<>ToString[load, InputForm]<>"]; ToExpression[\"QMRITools`MuscleBidsTools`Private`BidsGUIStudy\"]["<>ToString[dir, InputForm]<>"]";
	window = CreateDocument[{Cell[BoxData[code], "Input", CellOpen -> False]},
		Evaluator -> "MuscleBIDS",
		WindowTitle -> "Muscle-BIDS",
		WindowSize -> {1250, 850},
		ShowCellBracket -> False,
		ShowCellLabel -> False
	];
	SelectionMove[window, All, Notebook];
	SelectionEvaluate[window];
]


BidsGUIStudy[dir_] := With[{
		view0 = BidsGUIView[dir],
		list0 = BidsStudyList[dir],
		(*dev or release paclet, for the load button of a saved notebook opened on a fresh kernel*)
		load = QMRITools`GeneralTools`Private`PackageLoadContext[]
	},
	DynamicModule[{studyDir, studyView, studyList, studyOpen, studyBrowse, loaded},
		studyDir = dir;
		studyView = view0;
		studyList = list0;

		(*show the GUI of another study*)
		studyOpen = (
			studyDir = #;
			studyView = BidsGUIView[#];
			studyList = BidsStudyList[#]
		)&;
		studyBrowse = Block[{new},
			new = Quiet@FileSelect["Directory", WindowTitle -> "Select the study folder with the config.json"];
			If[StringQ[new], studyOpen[ExpandFileName[new]]]
		]&;

		(*a notebook reopened on a fresh kernel shows only the load button until the package is loaded*)
		Dynamic[If[!loaded,
			Column[{
				Style["QMRITools is not loaded", Bold],
				Button["Load QMRITools"<>If[load === "QMRIToolsDev`", " (development version)", ""],
					Get[load];
					loaded = True,
					ImageSize -> 300, Method -> "Queued"]
			}, Spacings -> 1],
			Column[{
				Row[{
					Style["Study folder: ", Bold],
					Dynamic[If[studyDir === "", "none", studyDir]],
					Button["Browse", studyBrowse[], ImageSize -> 100, Method -> "Queued"],
					Dynamic[ActionMenu["Recent studies", (# :> studyOpen[#])& /@ studyList, ImageSize -> 150, Method -> "Queued"]]
				}, "  "],
				Dynamic[studyView]
			}, Spacings -> 1.5]
		], TrackedSymbols :> {loaded}],

		(*a reopened notebook checks for the package*)
		Initialization :> (loaded = MemberQ[$Packages, "QMRITools`"])
	]
]


BidsStudyList[dir_] := Block[{list},
	(*the last ten studies, newest first*)
	list = Replace[PersistentSymbol["QMRITools/MuscleBidsStudies"], Except[_List] -> {}];
	If[dir =!= "" && BidsConfigQ[dir],
		list = Take[DeleteDuplicates[Prepend[list, dir]], UpTo[10]];
		PersistentSymbol["QMRITools/MuscleBidsStudies"] = list
	];
	list
]


BidsGUIView[dir_] := "Browse to the study folder, or select a recent study." /; dir === ""

BidsGUIView[dir_] := "No valid config.json found in this folder." /; !BidsConfigQ[dir]

BidsGUIView[dir_] := With[{
		(*step and the options in the GUI*)
		steps = {
			{BidsDcmToNii, {}},
			{MuscleBidsConvert, {DeleteAfterConversion}},
			{MuscleBidsProcess, {VersionCheck}},
			{MuscleBidsMerge, {VersionCheck, BidsDateCheck}},
			{MuscleBidsSegment, {VersionCheck, BidsDateCheck}},
			{MuscleBidsTractography, {VersionCheck, BidsDateCheck, BidsTractographyMethod}},
			{MuscleBidsAnalysis, {VersionCheck, BidsDateCheck, BidsOutputImages}}
		},
		optVals = <|
			BidsTractographyMethod -> {"Full", "Tractography", "Segmentation"},
			BidsOutputImages -> {"All", "Quantitative", "Segmentation", "Tractography", "None"}
		|>,
		(*options with their own column, the others go in the last column with a label*)
		optCols = {VersionCheck, BidsDateCheck},
		optLab = <|
			DeleteAfterConversion -> "Delete after conversion",
			BidsTractographyMethod -> "Method",
			BidsOutputImages -> "Images"
		|>,
		subs0 = BidsDicomSubjects[dir],
		(*the runs that can be active at the same time*)
		runs = {1, 2},
		status0 = BidsRunStatus[dir, #]& /@ {1, 2}
	},
	DynamicModule[{
		status, tail, busy, note, subList, allSubs, selSubs, subsNow, subjects, subsLine,
		opt, ctrl, poll, qTick, qStart, qStop, qLine, qMsgs, runView
	},

	(*state of the last or active runs, no step ticked and all subjects selected*)
	qTick = AssociationMap[False&, SymbolName[#[[1]]]& /@ steps];
	{status, tail} = Transpose[status0];
	busy = BidsRunningQ /@ status;
	note = "";
	(*the ticked list is leading, all ticked means All*)
	subList = subs0;
	selSubs = subList;
	allSubs = (Sort[selSubs] === subList)&;
	subsNow = If[allSubs[], All, selSubs]&;

	(*subject selection in its own tab, the other tabs show one summary line*)
	subjects = Column[{
		Style["Subjects", Bold],
		(*ticks or clears the whole list and follows it*)
		Row[{Checkbox[Dynamic[allSubs[], (selSubs = If[#, subList, {}])&]], " All subjects"}],
		SelectSubjects[dir, Dynamic[selSubs]]
	}, Spacings -> 1.5];
	subsLine = Dynamic[Style["Subjects: "<>If[allSubs[], "all", ToString[Length[selSubs]]<>" selected"], Bold]];

	(*option values per step start at the defaults of the step*)
	opt = Association[Flatten[Function[row, ({SymbolName[row[[1]]], #} -> (# /. Options[row[[1]]]))& /@ row[[2]]] /@ steps, 1]];

	(*checkbox for True/False options, popup for the others*)
	ctrl = If[KeyExistsQ[optVals, #2],
		PopupMenu[Dynamic[opt[{#1, #2}]], optVals[#2]],
		Checkbox[Dynamic[opt[{#1, #2}]]]
	]&;

	(*read the state of the runs, only changes are drawn again*)
	poll = Block[{newStatus, newTail},
		{newStatus, newTail} = Transpose[BidsRunStatus[dir, #]& /@ runs];
		If[newStatus =!= status, status = newStatus];
		If[newTail =!= tail, tail = newTail];
		If[(BidsRunningQ /@ newStatus) =!= busy, busy = BidsRunningQ /@ newStatus];
	]&;

	(*start the ticked steps in pipeline order after the confirm dialog*)
	qStart = Block[{rows, subs, used},
		(*another window can have started a run of this study*)
		poll[];
		rows = Select[steps, qTick[SymbolName[#[[1]]]]&];
		subs = subsNow[];
		(*subjects of the active runs*)
		used = BidsSubjectOverlap[subs, Lookup[Pick[status, busy], "Subjects", {}]];
		note = Which[
			AllTrue[busy, TrueQ],
				"Two runs of this study are already active",
			rows === {},
				"Tick the steps to run",
			subs === {},
				"Select subjects or tick All subjects",
			used =!= {},
				"Already in an active run: "<>BidsSubjectText[used],
			True,
				""
		];
		If[note === "" && ChoiceDialog[Column[Prepend[
				BidsQueueText[SymbolName[#[[1]]]& /@ steps, Keys@Select[qTick, TrueQ], opt, subs],
				Style["Run these steps?", Bold]], Spacings -> 1]],
			rows = Table[
				{row[[1]], Join[{ProcessSubjects -> subs}, (# -> opt[{SymbolName[row[[1]]], #}])& /@ row[[2]]]}
			, {row, rows}];
			If[BidsStartRun[dir, First[Pick[runs, busy, False]], subs, rows] === $Failed, note = "The run could not be started"];
			poll[]
		]
	]&;

	(*stop the running step and the queue of a run after the confirm dialog*)
	qStop = Block[{runStatus},
		runStatus = status[[#]];
		If[ChoiceDialog["Stop run "<>ToString[#]<>", "<>runStatus["Step"]<>"?"<>
				If[runStatus["Queue"] === {}, "", " The queued steps "<>StringRiffle[runStatus["Queue"], ", "]<>" are not run."]<>
				" The subjects that are not finished are processed again the next time."],
			note = If[BidsStopRun[dir, #] === $Failed, "The run could not be stopped, try again", ""];
			poll[]
		]
	]&;

	(*status line of a step, red for a crash or failure and orange for messages*)
	qLine = Style[#1<>": "<>#2<>If[NumberQ[#3], " ("<>ToString[#3]<>" s)", ""], Bold,
		Sequence @@ Which[MemberQ[{"Crashed", "Failed"}, #2], {Red}, #2 === "Done with messages", {Orange}, True, {}]]&;

	(*messages of the finished steps and of the running step*)
	qMsgs = Flatten[{
		If[Last[#] === {}, {}, Prepend[Last[#], First[#]<>":"]]& /@ #["History"],
		#["Messages"]
	}]&;

	(*status, stop button, log and messages of a run*)
	runView = Function[run, Column[{
		Row[{
			Dynamic[Style["Run "<>ToString[run]<>": "<>If[status[[run]]["State"] === "Idle", "not started", BidsSubjectText[status[[run]]["Subjects"]]], Bold], TrackedSymbols :> {status}],
			Button["Stop", qStop[run], ImageSize -> 100, Enabled -> Dynamic[busy[[run]]], Method -> "Queued"]
		}, "  "],
		Row[{
			(*moving bar while a step runs*)
			Dynamic[If[busy[[run]], ProgressIndicator[Appearance -> "Percolate", ImageSize -> {120, 12}], ""], TrackedSymbols :> {busy}],
			(*finished steps, the running step and the queued steps*)
			Dynamic[With[{runStatus = status[[run]]}, Column[Join[
				qLine @@@ runStatus["History"][[All, ;; 3]],
				If[busy[[run]], {qLine[runStatus["Step"], runStatus["State"]<>" since "<>DateString[runStatus["Start"], {"Day", "-", "Month", " ", "Time"}], None]}, {}],
				If[runStatus["Queue"] === {}, {}, {"queued: "<>StringRiffle[runStatus["Queue"], ", "]}]
			]]], TrackedSymbols :> {status, busy}]
		}, "  "],
		Dynamic[Column[{
			If[status[[run]]["Total"] > 0, "subject "<>ToString[status[[run]]["Touched"]]<>" of "<>ToString[status[[run]]["Total"]]<>": "<>status[[run]]["Subject"], Nothing],
			Style[BidsLogText[tail[[run]]], Italic]
		}], TrackedSymbols :> {status, tail}],
		(*both panes scrolled to the end, the newest line stays in view*)
		OpenerView[{"Log", Dynamic[Pane[Style[StringRiffle[tail[[run]], "\n"], FontFamily -> "Courier"], ImageSize -> {1000, 200}, Scrollbars -> Automatic, ScrollPosition -> {0, 10^6}], TrackedSymbols :> {tail}]}],
		OpenerView[{"Messages", Dynamic[Pane[Style[StringRiffle[qMsgs[status[[run]]], "\n"], FontFamily -> "Courier"], ImageSize -> {1000, 100}, Scrollbars -> Automatic, ScrollPosition -> {0, 10^6}], TrackedSymbols :> {status}]}]
	}]];

	Column[{
		TabView[{
			"Subjects" -> subjects,
			"Run" -> Column[{
				subsLine,
				Style["Steps", Bold],
				(*a row per step, the header checkbox ticks all steps, the ticked steps always run in pipeline order*)
				Grid[Join[
					{Join[
						{Checkbox[Dynamic[AllTrue[Values[qTick], TrueQ], Function[v, qTick = AssociationMap[v&, Keys[qTick]]]]], "Step"},
						{"Version check", "Date check", "Other options"}
					]},
					Table[With[{name = SymbolName[row[[1]]]}, Join[
						{Checkbox[Dynamic[qTick[name]]], StringDelete[name, StartOfString ~~ ("MuscleBids" | "Bids")]},
						If[MemberQ[row[[2]], #], ctrl[name, #], ""]& /@ optCols,
						{Row[Row[{optLab[#], " ", ctrl[name, #]}]& /@ Complement[row[[2]], optCols], "     "]}
					]], {row, steps}]
				],
					Alignment -> {{Center, Left, Center, Center, Left}, Center},
					Spacings -> {2, 0.8},
					Dividers -> {None, {2 -> GrayLevel[0.6]}},
					ItemStyle -> {Automatic, {1 -> Bold}}
				],
				Row[{
					Button["Run selected steps", qStart[], ImageSize -> 200, Enabled -> Dynamic[!AllTrue[busy, TrueQ]], Method -> "Queued"],
					Dynamic[Style[note, Red]]
				}, "  "],
				Style["Status", Bold],
				Column[runView /@ runs, Spacings -> 2]
			}, Spacings -> 1],
			(*lazy views, Reload scans the subjects selected at that moment*)
			"Config" -> Column[{subsLine, Block[{$BidsLazy = True}, MuscleBidsConfig[dir, ProcessSubjects -> Dynamic[subsNow[]]]]}, Spacings -> 1],
			"Check" -> Column[{subsLine, Block[{$BidsLazy = True}, MuscleBidsCheck[dir, ProcessSubjects -> Dynamic[subsNow[]]]]}, Spacings -> 1]
		}, ControlPlacement -> Top],
		(*read the state every 5 seconds, only while a run is active*)
		Dynamic[If[AnyTrue[busy, TrueQ], Refresh[poll[]; "", UpdateInterval -> 5, TrackedSymbols :> {}], ""], TrackedSymbols :> {busy}]
	}]
]]


BidsQueueText[names_, run_, opt_, subs_] := Block[{pos, gaps, risk},
	(*positions of the ticked steps in pipeline order*)
	pos = Sort@Flatten[Position[names, Alternatives @@ run, {1}]];
	(*steps between the first and the last ticked step that are not run*)
	gaps = Select[names[[Min[pos] ;; Max[pos]]], !MemberQ[run, #]&];
	(*options that delete data or process it again*)
	risk = Join[
		If[MemberQ[run, "MuscleBidsConvert"] && TrueQ[opt[{"MuscleBidsConvert", DeleteAfterConversion}]],
			{"MuscleBidsConvert deletes the raw nii files of dcm2niix after the conversion"},
			{}
		],
		(#<>" processes the data of older QMRITools versions again")& /@ Select[names[[pos]], TrueQ[opt[{#, VersionCheck}]]&]
	];
	(*steps, subjects, gaps and risky options*)
	Join[
		{
			"Steps: "<>StringRiffle[names[[pos]], ", "],
			"Subjects: "<>If[subs === All, "all", ToString[Length[subs]]<>" selected"]
		},
		(#<>" is not run, the later steps use its output on disk")& /@ gaps,
		risk
	]
]


BidsSubjectText[subs_] := Which[
	!ListQ[subs],
		"all subjects",
	Length[subs] > 4,
		ToString[Length[subs]]<>" subjects, "<>StringRiffle[subs[[;; 2]], ", "]<>", ..., "<>Last[subs],
	True,
		StringRiffle[subs, ", "]
]


BidsSubjectOverlap[subs_, active_] := Which[
	active === {},
		{},
	(*all subjects always overlap with an active run*)
	!ListQ[subs],
		First[active],
	MemberQ[active, _?(!ListQ[#]&)],
		subs,
	True,
		Intersection[subs, Flatten[active]]
]


BidsRunFile[dir_, run_, name_] := FileNameJoin[{$TemporaryDirectory,
	"MuscleBidsRun_"<>IntegerString[Hash[ToLowerCase[ExpandFileName[dir]]], 16]<>"_"<>ToString[run]<>"_"<>name}]


BidsRunningQ[status_] := MemberQ[{"Starting", "Running"}, status["State"]]


BidsStartRun[dir_, run_, subs_, rows_] := Block[{exe, script, status, command},
	{script, status} = BidsRunFile[dir, run, #]& /@ {"run.wl", "status.json"};

	(*script that keeps a file open as long as it runs, symbols as full names since the package is not loaded yet*)
	With[{
			lockFile = BidsRunFile[dir, run, "lock.txt"],
			loadContext = QMRITools`GeneralTools`Private`PackageLoadContext[],
			folder = ExpandFileName[dir],
			statusFile = status,
			queue = Replace[rows, {step_, opts_} :> {Context[step]<>SymbolName[step],
				Replace[opts, (name_ -> val_) :> {Context[name]<>SymbolName[name], val}, {1}]}, {1}]
		},
		Put[Unevaluated[
			Global`lock = OpenWrite[lockFile];
			WriteLine[Global`lock, ToString[$ProcessID]];
			Get[loadContext];
			ToExpression["QMRITools`MuscleBidsTools`Private`BidsRunSteps"][folder, statusFile, queue]
		], script]
	];
	Block[{$BidsStatus},
		$BidsStatus = <|"File" -> status|>;
		BidsWriteStatus[{"State" -> "Starting", "Step" -> SymbolName[rows[[1, 1]]], "Start" -> AbsoluteTime[],
			"Subjects" -> If[ListQ[subs], subs, "All"], "Queue" -> (SymbolName[#[[1]]]& /@ Rest[rows])}]
	];

	If[$OperatingSystem === "Windows",
		(*started by Windows, so the run does not stop with this kernel*)
		exe = FileNameJoin[{$InstallationDirectory, "WolframKernel.exe"}];
		command = "\""<>exe<>"\" -noprompt -noicon -script \""<>script<>"\"";
		command = "$run = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{CommandLine='"<>
			StringReplace[command, "'" -> "''"]<>"'}; exit $run.ReturnValue";
		(*powershell takes a command with quotes only as base64 of the UTF-16 bytes*)
		command = BaseEncode[ByteArray[Flatten[{Mod[#, 256], Quotient[#, 256]}& /@ ToCharacterCode[command]]]];
		If[RunProcess[{"powershell", "-NoProfile", "-EncodedCommand", command}, "ExitCode"] =!= 0,
			Quiet@DeleteFile[status];
			$Failed
		]
		,
		If[Head[StartProcess[{First[$CommandLine], "-noprompt", "-script", script}]] =!= ProcessObject,
			Quiet@DeleteFile[status];
			$Failed
		]
	]
]


BidsRunSteps[dir_, file_, queue_] := Block[{
		names, hist, msgFile, stream, start, res, msgs, state, $BidsStatus, $Output, $Messages
	},
	names = Last[StringSplit[First[#], "`"]]& /@ queue;
	msgFile = StringReplace[file, "status.json" -> "messages.txt"];
	hist = {};
	$Output = {};
	(*continue with the status written at the start, it has the subjects*)
	$BidsStatus = Import[file, "RawJSON"];

	Do[
		start = AbsoluteTime[];
		(*messages of the step go to a file*)
		stream = OpenWrite[msgFile];
		$Messages = {stream};
		BidsWriteStatus[{"State" -> "Running", "Step" -> names[[stepNr]], "Start" -> start, "Log" -> "", "Subject" -> "",
			"Touched" -> 0, "Total" -> 0, "Queue" -> names[[stepNr + 1 ;;]], "History" -> hist}];

		(*run the step*)
		res = CheckAbort[
			Quiet[ToExpression[queue[[stepNr, 1]]][dir, Sequence @@ (ToExpression[First[#]] -> Last[#]& /@ queue[[stepNr, 2]])],
				FrontEndObject::notavail],
			$Aborted
		];
		Close[stream];
		$Messages = {};

		(*a failed or unevaluated step, e.g. without a config, ends the queue*)
		msgs = BidsReadLines[msgFile];
		state = Which[
			res === $Failed || res === $Aborted || Head[res] === ToExpression[queue[[stepNr, 1]]], "Failed",
			msgs =!= {}, "Done with messages",
			True, "Done"
		];
		AppendTo[hist, {names[[stepNr]], state, Round[AbsoluteTime[] - start], msgs}];
		If[state === "Failed", Break[]]
	, {stepNr, Length[queue]}];

	BidsWriteStatus[{"State" -> state, "Queue" -> {}, "History" -> hist}]
]


BidsWriteStatus[new_] := Block[{part},
	(*only a run of the GUI has a status file*)
	If[AssociationQ[$BidsStatus],
		$BidsStatus = Join[$BidsStatus, Association[new]];
		part = $BidsStatus["File"]<>".part";
		Export[part, $BidsStatus, "RawJSON"];
		(*try again when the GUI just reads the file*)
		Do[
			If[Quiet[RenameFile[part, $BidsStatus["File"], OverwriteTarget -> True]] =!= $Failed, Break[]];
			Pause[0.1]
		, {10}]
	]
]


BidsRunID[dir_, run_] := Block[{file, id},
	(*process id of the run, None when it is not active*)
	file = BidsRunFile[dir, run, "lock.txt"];
	id = If[FileExistsQ[file], First[BidsReadLines[file], None], None];
	Which[
		id === None,
			None,
		(*Windows does not delete a file that the run has open*)
		$OperatingSystem === "Windows",
			If[Quiet[DeleteFile[file]] === $Failed, id, None],
		RunProcess[{"kill", "-0", id}, "ExitCode"] === 0,
			id,
		True,
			None
	]
]


BidsStopRun[dir_, run_] := Block[{id, status},
	id = BidsRunID[dir, run];
	If[id === None, Return[$Failed, Block]];
	status = First@BidsRunStatus[dir, run];
	(*the subkernels stop with the run*)
	If[$OperatingSystem === "Windows",
		RunProcess[{"taskkill", "/PID", id, "/T", "/F"}],
		RunProcess[{"pkill", "-P", id}];
		RunProcess[{"kill", id}]
	];
	Block[{$BidsStatus},
		$BidsStatus = Join[KeyDrop[status, "Messages"], <|"File" -> BidsRunFile[dir, run, "status.json"]|>];
		BidsWriteStatus[{"State" -> "Stopped", "Queue" -> {}, "History" -> Append[status["History"],
			{status["Step"], "Stopped", Round[AbsoluteTime[] - status["Start"]], status["Messages"]}]}]
	]
]


BidsRunStatus[dir_, run_] := Block[{active, status},
	(*look for the process first, a run that ends in between has written its last status*)
	active = BidsRunID[dir, run] =!= None;
	status = Quiet@Import[BidsRunFile[dir, run, "status.json"], "RawJSON"];
	status = Join[
		<|"State" -> "Idle", "Step" -> "", "Start" -> 0, "Log" -> "", "Subject" -> "", "Subjects" -> {}, "Touched" -> 0, "Total" -> 0, "Queue" -> {}, "History" -> {}|>,
		If[AssociationQ[status], status, <||>]
	];
	status["Messages"] = If[status["State"] === "Running", BidsReadLines[BidsRunFile[dir, run, "messages.txt"]], {}];

	(*a run without a process has crashed, a new run gets time to start*)
	If[BidsRunningQ[status] && !active && (status["State"] === "Running" || AbsoluteTime[] - status["Start"] > 60),
		status = Join[status, <|"State" -> "Crashed", "Queue" -> {}, "Messages" -> {},
			"History" -> Append[status["History"], {status["Step"], "Crashed", None, status["Messages"]}]|>]
	];
	{status, BidsLogTail[status["Log"]]}
]


BidsReadLines[file_] := Block[{lines},
	lines = If[FileExistsQ[file], Quiet@Import[file, "Lines"], {}];
	If[ListQ[lines], lines, {}]
]


BidsLogTail[file_] := Block[{stream, bytes, lines},
	If[file === "" || !FileExistsQ[file], Return[{}, Block]];
	(*read only the end of the log*)
	stream = OpenRead[file, BinaryFormat -> True];
	SetStreamPosition[stream, Max[0, FileByteCount[file] - 8000]];
	bytes = ReadByteArray[stream];
	Close[stream];
	lines = If[ByteArrayQ[bytes], StringSplit[ByteArrayToString[bytes, "ISO8859-1"], "\r\n" | "\n"], {}];
	lines = Select[lines, StringTrim[#] =!= ""&];
	Take[lines, -Min[30, Length[lines]]]
]


BidsLogText[{}] := ""

(*last line without the time stamp, the slash and the dash*)
BidsLogText[lines_] := StringTrim@StringReplace[Last[lines], RegularExpression["^\\s*(\\d\\d-\\d\\d-\\d\\d \\d\\d:\\d\\d:\\d\\d)?\\s*/\\s*(- )?"] -> ""]


(* ::Subsubsection::Closed:: *)
(*CheckDataDescription*)


SyntaxInformation[CheckDataDescription] = {"ArgumentsPattern" -> {_, _}};

CheckDataDescription[disIn_Association, met_] := Block[{
		dis, vals, keys, duplicate, disOut
	},

	(*all data names should be unique*)
	If[!DuplicateFreeQ[Keys[disIn]],
		(*datasets cannot have duplicate names*)
		Return[Message[CheckDataDescription::key]; $Failed]
		,
		dis = If[met === "MuscleBidsAnalysis",
        	(* If nested like, grab all sub-keys; if flat, use the block directly *)
			If[KeyExistsQ[disIn, "Analysis"], {"Default"->disIn}, disIn], 
			disIn
		];
		keys = Keys[dis];
		vals = Values[dis];
		(*check if there are duplicated datasets, i.e. same type and suffix*)
		duplicate = !DuplicateFreeQ[{#["Type"], #["Suffix"]} & /@ vals];
		debugBids["data Descriptions duplicates: ", duplicate];

		(*Add the data key and if it has duplicates*)
		disOut = MapThread[Join[#1, <|"Key" -> StringStrip[#2], "HasDuplicate" -> duplicate|>] &
			, {vals, keys}];
		If[met === "MuscleBidsAnalysis",
			disOut,
			Flatten[CheckDataDescription[Normal[#], met]& /@ disOut]
		]
	]
]

CheckDataDescription[dis:{_Rule..}, met_] := Block[{
		manLab, ass, key, man, cls, fail
	},

	(*Get the data Description keys*)
	ass = Association[dis];
	key = Keys[ass];
	(*fail output*)
	fail = Association[$Failed->ToString[Normal[ass]]];

	manLab = Switch[met,
		"MuscleBidsConvert", {"Label", "Type"},
		"MuscleBidsProcess", {"Type"},
		"MuscleBidsMerge", {"Type", "Merging"},
		"MuscleBidsSegment", {"Type"},
		"MuscleBidsTractography", {"Type"}
	];

	(*Check if mandatory keys are present*)
	man = ContainsAll[key, manLab];

	If[!man,
		Return[Message[CheckDataDescription::man, manLab]; fail],

		(*Check if type is valid*)
		If[!MemberQ[Keys[bidsTypes], ass["Type"]], Message[CheckDataDescription::type, ass["Type"]]];

		(*Check if class is present*)
		If[KeyExistsQ[ass, "Class"],
			(*if present add check class is valid*)
			If[!MemberQ[bidsClass, ass["Class"]], Return[Message[CheckDataDescription::class,ass["Class"]]; fail]],
			(*add class if not present*)
			ass = Association[ass, "Class"->"Volume"]
		];

		(*check if labels match class*)
		cls = If[ass["Class"] === "Volume", StringQ[ass["Label"]], ListQ[ass["Label"]] && ass["Label"] =!= {}];
		If[!cls, Return[Message[CheckDataDescription::lab, ass["Class"], ass["Label"]]; fail]];

		(*check suffix, in and out folder*)
		If[!KeyExistsQ[ass, "Suffix"], ass = Association[ass, "Suffix"->""]];
		Switch[met,
			"MuscleBidsConvert",
			If[!KeyExistsQ[ass, "InFolder"], ass = Association[ass, "InFolder"->"raw"]];
			ass = Association[ass, "OutFolder" -> BidsType[ass["Type"]]];
			,
			"MuscleBidsProcess"|"MuscleBidsMerge"|"MuscleBidsSegment"|"MuscleBidsTractography",
			If[!KeyExistsQ[ass, "InFolder"], ass = Association[ass, "InFolder"->BidsType[ass["Type"]]]];
			ass = Association[ass, "OutFolder" -> BidsType[ass["Type"]]];			
		];

		(*output the completed data Description*)
		{KeySort@ass}
	]
]


(* ::Subsubsection::Closed:: *)
(*BidsCheckInputs*)


(*defaults for direct calls, BidsFolderLoop and the step wrappers set them per run with Block*)
bidsDerivedFolder = None;
bidsDateCheck = True;


(*the date string in the check file, missing when it can not be read*)
BidsCheckDateString[nam_?StringQ] := Block[{check},
	check = If[FileExistsQ[nam<>"_check.json"], Quiet@Import[nam<>"_check.json", "RawJSON"], <||>];
	If[AssociationQ[check] && StringQ[check["Date"]], check["Date"], Missing[]]
]


BidsCheckDate[nam_?StringQ] := Block[{date, time},
	(*the date in the check file as absolute time*)
	date = BidsCheckDateString[nam];
	time = If[StringQ[date],
		Quiet@AbsoluteTime[{date, {"DayNameShort", " ", "Day", " ", "MonthNameShort", " ", "Year", " ", "Hour", ":", "Minute", ":", "Second"}}],
		Missing[]
	];
	If[NumberQ[time], time, Missing[]]
]


(*the input checks and their dates, stored in the check file, null for a check file that can not be read*)
BidsCheckInputs[inputs_List] := Association[(# -> Replace[BidsCheckDateString[#], _Missing -> Null])& /@ Select[inputs, FileExistsQ[#<>"_check.json"]&]]


(*true if one of the inputs was redone after the check*)
BidsCheckOutdatedQ[nam_?StringQ, inputs_List] := Block[{own, in},
	own = BidsCheckDate[nam];
	in = DeleteMissing[BidsCheckDate /@ inputs];
	If[!bidsDateCheck || MissingQ[own] || in === {}, False, own < Max[in]]
]


(*done with the right status and no input redone after it*)
BidsDoneQ[nam_?StringQ, stat_, ver_, inputs_List] := CheckFile[nam, stat, ver] && !BidsCheckOutdatedQ[nam, inputs]


(*the check name of a file, the file name without its contrast*)
BidsCheckBase[file_?StringQ] := StringReplace[ConvertExtension[file], RegularExpression["_[^_\\\\/]+$"] -> ""]


(*the per stack check files in a folder that belong to a merged check name*)
BidsStackChecks[nam_?StringQ, fol_?StringQ] := StringDrop[#, -11]& /@
	FileNames["*_"<>StringRiffle[Take[StringSplit[FileNameTake[nam], "_"], -2], "_"]<>"_check.json", fol]


(*the inputs of a check, as recorded or for an old merged check the derived stacks*)
BidsCheckInputList[nam_?StringQ] := Block[{check},
	check = If[FileExistsQ[nam<>"_check.json"], Quiet@Import[nam<>"_check.json", "RawJSON"], <||>];
	Which[
		AssociationQ[check] && KeyExistsQ[check, "Inputs"], Keys[check["Inputs"]],
		StringQ[bidsDerivedFolder] && !StringStartsQ[nam, bidsDerivedFolder],
		BidsStackChecks[nam, FileNameJoin[{bidsDerivedFolder, FileNameDrop[DirectoryName[nam], 1]}]],
		True, {}
	]
]


BidsInputsUsable[nam_?StringQ, inputs_List, datType_] := BidsInputsUsable[nam, inputs, datType, True]

BidsInputsUsable[nam_?StringQ, inputs_List, datType_, strict_] := Block[{old},
	(*inputs that were redone after their own inputs can not be used, if not strict only warn*)
	old = Select[inputs, BidsCheckOutdatedQ[#, BidsCheckInputList[#]]&];
	If[old =!= {} && !strict,
		(*-----*)AddToLog[{"Warning, the input is outdated since its own input was redone after it, using it anyway:",
			StringRiffle[FileNameTake /@ old, ", "]}, 3, True]
	];
	If[old =!= {} && strict,
		(*-----*)AddToLog[{"Skipping, the input is outdated since its own input was redone after it. First rerun the step that makes:",
			StringRiffle[FileNameTake /@ old, ", "]}, 3, True];
		MakeCheckFile[nam, Sort@Join[{"Check" -> "error"}, Normal@datType]];
		Return[False, Block]
	];
	(*the result is redone if an input is newer*)
	If[BidsCheckOutdatedQ[nam, inputs],
		(*-----*)AddToLog[{"The input is newer than the previous result, it will be redone"}, 3]
	];
	True
]


(* ::Subsection::Closed:: *)
(*0. BidsFolderLoop*)


Options[BidsFolderLoop] = {
	(*loop method*)
	Method->"MuscleBidsConvert", 
	(*general options*)
	ProcessSubjects->All, 
	VersionCheck->False,
	BidsDateCheck->True,
	BidsShowLog->False,
	(*method specific options*)
	DeleteAfterConversion->True, 
	BidsTractographyMethod->"Full",
	BidsOutputImages->"All"
};

SyntaxInformation[BidsFolderLoop] = {"ArgumentsPattern" -> {_, _, OptionsPattern[]}};

BidsFolderLoop[inFol_?StringQ, outFol_?StringQ, opts:OptionsPattern[]] := BidsFolderLoop[inFol, outFol, {""}, opts]

BidsFolderLoop[inFol_?StringQ, datDis_?AssociationQ, opts:OptionsPattern[]] := BidsFolderLoop[inFol, inFol, datDis, opts]

BidsFolderLoop[inFol_?StringQ, outFol_?StringQ, datDisIn_?AssociationQ, OptionsPattern[]] := Block[{
		met, folders, subs, ass, nam, versCheck, delete, tractMet,
		inputFolders, customConfig, out, datDis, imOut, showLog, bidsDateCheck, datDisCustom, drop, subNr
	},

	{met, subs, versCheck, delete, tractMet, imOut, showLog, bidsDateCheck} = OptionValue[{
		Method, ProcessSubjects, VersionCheck, DeleteAfterConversion, BidsTractographyMethod, BidsOutputImages, BidsShowLog, BidsDateCheck}];

	debugBids["Enter BidsFolderLoop for method: "<>met];
	debugBids[inFol];

	(*select the subjects and folders to be processed*)
	folders =Switch[met,
		"BidsDcmToNii", ResetLog[]; Select[FileNames[All, inFol], DirectoryQ],
		_, SelectBids[inFol, "ses"]
	];

	subs = FilterBidsSubjects[folders, subs, met];

	debugBids[Column@subs];
	If[subs === {} && !$Notebooks, MonitorFunction[inFol, "No subjects found in"]];

	(*loop over the subjects*)
	Table[
		debugBids["input folder:", fol];

		(* -------------- Config and naming --------------*)

		(*get the BidsName*)
		ass = SubNameToBids[fol, met];
		nam = GenerateBidsName[ass];
		out = GenerateBidsFolderName[outFol, ass];

		debugBids["output folder:", out];

		(*custom config of the subject in the input folder, Analysis only reads it, the other steps copy it to the output folder*)
		{customConfig, datDisCustom} = If[met === "MuscleBidsAnalysis",
			CheckConfig[fol],
			CheckConfig[fol, out]
		];
		debugBids[{customConfig, datDisCustom}];

		(*Analysis merges the analysis part of the custom config, the other steps only the datasets that are in the global config*)
		customConfig = customConfig && (met =!= "MuscleBidsAnalysis" || KeyExistsQ[datDisCustom, "analysis"]);
		datDis = If[met === "MuscleBidsAnalysis",
			MergeConfig[datDisIn, Lookup[datDisCustom, "analysis", <||>]],
			BidsSubjectDatasets[datDisIn, datDisCustom]
		];
		datDis = CheckDataDescription[datDis, met];

		(*-------------- Logging --------------*)
		debugBids[{"starting logging: ", met}];
		SetLogFile@Switch[met,
			"BidsDcmToNii", FileNameJoin[{outFol, "DcmToNii_"<>DateName[]<>".log"}],
			"MuscleBidsConvert", FileNameJoin[{fol, nam<>"_BIDSConvert.log"}],
			"MuscleBidsProcess", FileNameJoin[{out, nam<>"_BIDSProcess.log"}],
			"MuscleBidsMerge", FileNameJoin[{out, nam<>"_BIDSMerge.log"}],
			"MuscleBidsSegment", FileNameJoin[{out, nam<>"_BIDSSegment.log"}],
			"MuscleBidsTractography", FileNameJoin[{out, nam<>"_BIDSTractography.log"}],
			"MuscleBidsAnalysis", FileNameJoin[{out, nam<>"_BIDSAnalysis.log"}]
		];
		If[met=!= "BidsDcmToNii", ImportLog[]]; 
		If[showLog, ShowLog[]];
		(*progress for the GUI and for a script*)
		subNr = First@FirstPosition[subs, fol];
		BidsWriteStatus[{"Log" -> ExpandFileName[QMRITools`$LogFile], "Subject" -> nam, "Touched" -> subNr, "Total" -> Length[subs]}];
		If[!$Notebooks, MonitorFunction[nam, StringJoin[DateString["Time"], " subject ", ToString[subNr], " of ", ToString[Length[subs]], ":"]]];

		(*-----*)AddToLog[{"Starting "<>met<>" for directory: ", fol}, True, 0];
		(*-----*)If[customConfig, AddToLog["********** ----- Using custom config ----- **********", 0]];
		drop = If[customConfig && met =!= "MuscleBidsAnalysis", Complement[Keys[datDisCustom], Keys[datDisIn], {"analysis"}], {}];
		(*-----*)If[drop =!= {}, AddToLog[{"The custom config ignores the datasets that are not in the main config:", drop}, 1]];

		(* -------------- The actual processing loops -------------- *)
		debugBids[{"starting method: ", met}];
		Switch[met,
			"BidsDcmToNii", BidsDcmToNiiI[fol, out, datDisIn],
			"MuscleBidsAnalysis", MuscleBidsAnalysisI[{fol, outFol}, #, versCheck, imOut]& /@ datDis
			,
			_,
			(*loop over the data Descriptions*)
			Table[
				(*check if datDis is valid*)
				If[KeyExistsQ[type, $Failed],
					(*-----*)AddToLog[dataToLog@type, 2, True];
					(*-----*)AddToLog["Skipping", 3],
					(*if valid perform conversion*)
					(*-----*)AddToLog[dataToLog@type, 2, True];
					inputFolders = SelectBids[fol, type["InFolder"]];
					(*method specific scripts: loop over all folders in subject/session folder*)
					Table[
						(*loop needs feedback to show where bugs are.*)
						MonitorFunction[DateString[], folIn<>" - "<>type["Key"]<>":"];
						Switch[met,
							"MuscleBidsConvert", MuscleBidsConvertI[folIn, type, delete],
							"MuscleBidsProcess", MuscleBidsProcessI[{folIn, outFol}, type, versCheck],
							"MuscleBidsMerge", MuscleBidsMergeI[{folIn, outFol}, {type, datDis}, versCheck],
							"MuscleBidsSegment", MuscleBidsSegmentI[{folIn, outFol}, {type, datDis}, versCheck],
							"MuscleBidsTractography", MuscleBidsTractographyI[{folIn, outFol}, {type, datDis}, versCheck, tractMet]
						];(*close method switch*)
					, {folIn, inputFolders}];(*Close sub folders loop*)		
				];(*close type check*)
			, {type, datDis}];(*close datatype loop*)
		]; (*close method switch*)

		(*clear log filename*)
		SetLogFile[];

	, {fol, subs}];(*close subject/ses folder loop*)
]


(* ::Subsection:: *)
(*1. BidsDcmToNii*)


(* ::Subsubsection::Closed:: *)
(*BidsDcmToNii*)


Options[BidsDcmToNii]={BidsIncludeSession->True, ProcessSubjects->All, BidsShowLog->False}

SyntaxInformation[BidsDcmToNii] = {"ArgumentsPattern" -> {_, _., OptionsPattern[]}};

BidsDcmToNii[folder_?StringQ, opts:OptionsPattern[]] := BidsDcmToNii[folder, GetConfig[folder], opts];


BidsDcmToNii[folder_?StringQ, config_?AssociationQ, opts:OptionsPattern[]] := Block[{dir},
	debugBids["starting BidsDcmToNii"];
	dir = Directory[]; SetDirectory[folder];
	BidsDcmToNii[
		ConfigLookup[config, "folders", "dicomData"],(*the input folder of the dcm data*)
		ConfigLookup[config, "folders", "rawData"],(*the output folder for conversion*)
		ConfigLookup[config, "conversion"],(*the conversion settings*)
		opts];
	SetDirectory[dir];
]


BidsDcmToNii[inFol_?StringQ, outFol_?StringQ, settings_, opts:OptionsPattern[]] := BidsFolderLoop[inFol, outFol, settings, Method->"BidsDcmToNii", opts]


(* ::Subsubsection::Closed:: *)
(*BidsDcmToNiiI*)


BidsDcmToNiiI[fol_, outI_, settings_] := Block[{out, ver},
	(*define the out folder*)
	out = FileNameJoin[{outI, "raw"}];
	(*-----*)AddToLog[{"Output folder: ", out}, 1];
	Quiet[CreateDirectory[out]];

	(*perform the conversions only when output folder is empty*)
	If[EmptyDirectoryQ[out],
		(*perform conversion*)			
		(*-----*)AddToLog["Starting the conversion", 1, True];
		DcmToNii[FileNameJoin[{Directory[],#}]&/@{fol,out},
			MonitorCalc->False, UseVersion->settings["Version"],
			MergeEchos->Lookup[settings, "MergeEchos", defaultConfig["conversion"]["MergeEchos"]]];
		(*the dcm2niix version banner from its own log*)
		ver = Quiet@First[ReadList[FileNameJoin[{out, "DcmToNiiLog.txt"}], String, 1], ""];
		(*-----*)AddToLog[{"UseVersion:", settings["Version"], "; ", If[StringQ[ver] && ver =!= "", ver, "unknown dcm2niix version"]}, 1];
		(*no nii means dcm2niix did not run or found no data*)
		If[FileNames["*.nii*", out] === {},
			(*-----*)AddToLog["!!!!! Conversion failed, no nii files made", 1],
			(*-----*)AddToLog["Folder was converted", 1]
		],
		(*-----*)AddToLog["Folder was skipped since output folder already exists", 1];
	];
]


(* ::Subsection:: *)
(*2. MuscleBidsConvert*)


(* ::Subsubsection::Closed:: *)
(*MuscleBidsConvert*)


Options[MuscleBidsConvert] = {DeleteAfterConversion->True, ProcessSubjects->All, BidsShowLog->False};

SyntaxInformation[MuscleBidsConvert] = {"ArgumentsPattern" -> {_, _., OptionsPattern[]}};

MuscleBidsConvert[folder_?StringQ, opts:OptionsPattern[]] := MuscleBidsConvert[folder, GetConfig[folder], opts];


MuscleBidsConvert[folder_?StringQ, config_?AssociationQ, opts:OptionsPattern[]] := Block[{dir},
	debugBids["starting MuscleBidsConvert"];
	dir = Directory[]; SetDirectory[folder];
	MuscleBidsConvert[
		ConfigLookup[config, "folders", "rawData"],(*the input and output folder for the data*)
		ConfigLookup[config, "folders", "rawData"],
		config["datasets"],(*what data for conversion*)
		opts];
	SetDirectory[dir];
]


MuscleBidsConvert[niiFol_?StringQ, outFol_?StringQ, datDis_?AssociationQ, opts:OptionsPattern[]] := BidsFolderLoop[niiFol, outFol, datDis, Method->"MuscleBidsConvert", opts]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsConvertI*)


MuscleBidsConvertI[folIn_, datType_, del_] := Block[{
		type, fol, parts, files, json, infoExtra, labels, class, nameIn, stkName, stacks, nths, series, bad
	},

	debugBids["Starting MuscleBidsConvertI"];
	debugBids[folIn];

	(*see if one label or session|repetition*)
	{fol, parts} = PartitionBidsFolderName[folIn];

	(*user defined data description*)
	labels = Flatten[{datType["Label"]}];
	type = datType["Type"];
	class = datType["Class"];
	
	(*for joining dti data*)
	labels = If[class === "Volumes", {labels}, labels];

	(*-----*)AddToLog[{"Converting", ToString[Length[labels]], class}, 2, True];
	(*-----*)AddToLog[StringJoin@@Riffle[labels,", "], 3];

	(*a repeated label is the n-th series with that protocol name, a label used once keeps the old behaviour*)
	stacks = If[class === "Volumes", labels, BidsStackNames[labels]];
	nths = If[class === "Volumes", ConstantArray[0, Length[labels]], BidsStackIndex[labels]];
	series = Association@Table[lab -> BidsSeriesFiles[folIn, lab], {lab, DeleteDuplicates@Pick[labels, Positive[nths]]}];

	(*the number of series must match the number of repeated labels, else skip the dataset*)
	bad = Select[Keys[series], Length[series[#]] =!= Count[labels, #] &];
	If[bad =!= {},
		Table[
			(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - found", ToString[Length[series[lab]]], "series for",
				ToString[Count[labels, lab]], "repeated labels", lab, "!!!!!!!!!!!!!!!!!!!"}, 2];
		, {lab, bad}];
		Return[]
	];

	(*loop over stack names*)
	Table[
		nameIn = labels[[i]];
		stkName = stacks[[i]];
		(*import the json belonging to name*)
		(*-----*)AddToLog[{"Converting", nameIn, "as", type,":"}, True, 3];
		files = Flatten@Which[
			nths[[i]] > 0, series[nameIn][[nths[[i]]]],
			class === "Volumes", FileNames["*"<>StringReplace[#," "->"_"]<>"*.json", folIn]& /@ nameIn,
			True, FileNames["*"<>StringReplace[nameIn," "->"_"]<>"*.json", folIn]
		];

		(*add settings to output json*)
		infoExtra = <|
			"ConversionSoftware"->"QMRITools.com", 
			"ConversionSoftwareVersion"->QMRITools`$InstalledVersion,
			If[class==="Volume", "Volume"->nameIn, Nothing],
			If[class==="Volumes", "Volumes"->nameIn, Nothing],
			If[class==="Repetitions", "Repetition"->nameIn, Nothing],
			If[class ==="Acquisitions", "Acquisition"->nameIn, Nothing],
			If[class==="Stacks" || class==="Chunks" || class==="Mixed", "Stack"->nameIn, Nothing],
			If[class==="Stacks" || class==="Chunks" || class==="Mixed", "OverLap"->datType["Overlap"], Nothing]
		|>;

		(*check if there are files to do something with*)
		Which[
			Length@Flatten[files]===0,
			(*no json files found*)
			debugBids["!!!!!!!!! No json files found !!!!!!!!!!"];
			(*-----*)AddToLog[{"No json files found with label ", nameIn , " skipping conversion"}, 4],

			(*magnitude and phase in one file, dcm2niix stacked a classic (one file per slice) series with -m y*)
			AnyTrue[Flatten[files], StringContainsQ[FileBaseName[#], "_phMag"]&],
			(*-----*)AddToLog[{"!!!!! Magnitude and phase of", nameIn, "are in one file (_phMag). Set conversion.MergeEchos to false,",
				"empty the raw folder of this subject and run BidsDcmToNii again. Skipping conversion"}, 4],

			(*if json files found import them*)
			True,
			debugBids[files];
			json = ImportJSON/@files;

			(*see which data type is expected*)
			debugBids["Converting ",datType["Type"], " as ", datType["Process", "Method"]];
			Switch[datType["Type"],
				"megre" | "tse",
				BidsConvertDixon[{fol, parts}, {nameIn, stkName}, {files, json}, datType, infoExtra, del],

				"dwi",
				BidsConvertDwi[{fol, parts}, {nameIn, stkName}, {files, json}, datType, infoExtra, del],

				"mese",
				BidsConvertMese[{fol, parts}, {nameIn, stkName}, {files, json}, datType, infoExtra, del],

				_,
				(*-----*)AddToLog["Unknown datatype for conversion", 4]
			];
		(*close file check*)	
		];
	(*close loop over stack names*)
	,{i, Length[labels]}];

	(*compress the nii files if compression during ExportNii -> False*)
	If[!compress, CompressNiiFiles[fol]];
]


(* ::Subsubsection::Closed:: *)
(*BidsConvertDixon*)


BidsConvertDixon[{fol_, parts_}, {nameIn_, stkName_}, {files_, json_}, datType_, extra_, del_] := Block[{
		type, infoExtra, pos, posIn, info, data, vox, suffix, outFile, echo, nEch, class, types, nSl, labs, roles,
		found, siemens, e, s, phase1, phase2, aff, affs, i
	},

	{type, class} = datType /@ {"Type", "Class"};
	infoExtra = extra;

	(*warn when data from a consistent dcm2niix is not converted with Dixon-A*)
	pos = GetJSONPosition[json, {{"ProtocolName", nameIn}}];
	If[MemberQ[{"Dixon", "Dixon-B", "Dixon-P", "Dixon-S"}, datType["Process", "Method"]] && pos =!= {} && BidsDcmConsistentQ[json[[pos]]],
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! Data from dcm2niix own or 20261029+ with Method",
			datType["Process", "Method"], ", Dixon-A is advised !!!!!!!!!!!!!!!!!!!"}, 4]
	];

	Switch[datType["Process", "Method"],
		"Dixon-P",
		(*philips data with online recon*)
		suffix = datType["Process", "Types"];
		debugBids[suffix];

		If[ListQ[suffix]&&!MatrixQ[suffix],
			(*data is a 4D dataset and the order is in types*)

			pos = posIn = GetJSONPosition[json, {{"ProtocolName", nameIn}}];
			debugBids["Converting Dix data, json position: ", pos];

			If[pos=!={},
				pos = CheckPos[pos];
				
				(*get the json and data*)
				(*-----*)AddToLog[{"Importing dataset with properties: ", nameIn}, 4];
				info = json[[pos]];
				{data, vox, aff} = BidsImportNii[ConvertExtension[files[[pos]],".nii"]];
				(*-----*)AddToLog[{"Dimensions:", Dimensions@data, "; Voxel size:", vox}, 4];

				(*loop over types and export them*)
				Table[(*export to the correct folder*)
					outFile = GenerateBidsFileName[fol, <|parts, "type"->type, GetClassName[class, stkName],
						"suf"->Flatten@{datType["Suffix"], suffix[[i]]}|>];
					(*-----*)AddToLog[{"Exporting to file:", outFile}, 4];
					BidsExportNii[outFile, data[[All, i]], vox, aff, MergeJSON[{info, infoExtra, BidsGeometry[aff, data[[All, i]]]}]];
				,{i, 1, Length[suffix]}];

				(*export used files*)
				DelFiles[files[[posIn]], del];
			];
		];

		If[ListQ[suffix]&&MatrixQ[suffix],
			(*data is multiple files and the order and extension is in types*)
			{suffix, types} = Transpose[suffix];
			
			pos = posIn = GetJSONPosition[json, {{"ProtocolName", nameIn}}];
			debugBids["Converting Dix data, json position: ", pos];
			(*get the json and data*)
			(*-----*)AddToLog[{"Importing ", Length[pos], "dataset with properties: ", nameIn}, 4];

			(*file tags only of the files with the exact protocol name*)
			labs = Last[StringSplit[FileBaseName[#], "_"]] & /@ files[[posIn]];
			debugBids["File labels: ", labs];

			(*loop over types and export them*)
			Table[(*export to the correct folder*)
				pos = posIn[[Flatten[Position[labs, types[[i]]]]]];

				If[pos=!={},
					pos = CheckPos[pos];
					outFile = GenerateBidsFileName[fol, <|parts, "type"->type, GetClassName[class, stkName], 
						"suf"->Flatten@{datType["Suffix"], suffix[[i]]}|>];
					(*-----*)AddToLog[{"Importing:", files[[pos]]}, 4];
					info = json[[pos]];
					{data, vox, aff} = BidsImportNii[ConvertExtension[files[[pos]],".nii"]];
					(*-----*)AddToLog[{"Dimensions:", Dimensions@data, "; Voxel size:", vox}, 4];
					BidsExportNii[outFile, data, vox, aff, MergeJSON[{info, infoExtra, BidsGeometry[aff, data]}]];
					(*-----*)AddToLog[{"Exporting to file:", outFile}, 4];
				]
			, {i, 1, Length[suffix]}];

			(*export used files*)
			DelFiles[files[[posIn]], del];
		];

		,
		"Dixon-S",
		(*siemens data with online recon*)

		{suffix, types} = Transpose@datType["Process", "Types"];

		debugBids[types];

		Table[
			pos = posIn = GetJSONPosition[json, {{"SeriesDescription", nameIn<>"_"<>types[[i]]}}];
			If[pos=!={},
				debugBids[{"Dixon-S", nameIn<>"_"<>types[[i]], pos}];
				(*-----*)AddToLog[{"Importing dataset with properties: ", {nameIn, i}}, 4];
				(*get the json and data*)
				pos = CheckPos[pos];
				info = json[[pos]];
				{data, vox, aff} = BidsImportNii[ConvertExtension[files[[pos]],".nii"]];

				(*export to the correct folder*)
				outFile = GenerateBidsFileName[fol, <|parts, "type"->type, GetClassName[class, stkName],
					"suf"->Flatten@{datType["Suffix"], suffix[[i]]}|>];
				debugBids[{outFile, GetClassName[class, stkName]}];
				(*-----*)AddToLog[{"Exporting to file:", outFile}, 4];
				BidsExportNii[outFile, data, vox, aff, MergeJSON[{info, infoExtra, BidsGeometry[aff, data]}]];
				
				(*export used files*)
				DelFiles[files[[posIn]], del];
			]
		, {i, Length@types}];

		,
		"Dixon-B",

		(*non default with data with 4D nii, where data correction is needed*)
		pos = posIn = GetJSONPosition[json, {{"ProtocolName", nameIn}}];
		debugBids["Converting Dix data, json position: ", pos];
		(*get the json and data*)
		(*-----*)AddToLog[{"Importing dataset with properties: ", nameIn}, 4];

		(*get the json and data*)
		pos = CheckPos[pos];
		info = json[[pos]];
		{data, vox} = ImportNii[ConvertExtension[files[[pos]],".nii"], NiiScaling->False];
		(*-----*)AddToLog[{"Dimensions:", Dimensions@data, "; Voxel size:", vox}, 4];

		(*assuming data has source and echos figure out the echos and slices*)
		{nSl, nEch} = Dimensions[data][[1 ;; 2]];
		
		debugBids[Last[info["ImageType"]]];
		(*extract and convert the relevant data*)
		(*check for data with only B0 (SMA AMC)*)
		If[Last[info["ImageType"]] === "FFE",
			(*-----*)AddToLog[{"!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"}, 4];
			nEch = (nEch - 1)/4;
			data = Partition[#, nEch] & /@ Partition[Flatten[data, 1][[;; 4 (nSl*nEch)]], nSl nEch];
			vox = vox / {4, 1, 1};
			data[[4]] = data[[4]]/1000.;
			info = KeyDrop[info, "EchoTime"];
			,
			nEch = (nEch - 5)/4;
			data = Partition[#, nEch] & /@ Partition[Flatten[Transpose[data], 1][[;; 4 (nSl*nEch)]], nSl nEch];
			(*mag, real, imag, phase*)
			data = {1000. data[[1]]/2047., 1000. (data[[2]] - 2047.)/2047., 1000. (data[[3]] - 2047.)/2047., Pi (data[[4]] - 2047.)/2047.};
		];
		(*-----*)AddToLog[{"Slices:", nSl, "; Echos:", nEch}, 4];

		echo = datType["Process", "EchoTime"];
		infoExtra = Join[infoExtra, <|
			"EchoNumber" -> Range[nEch], 
			"EchoTime" -> (echo[[1]] + Range[0, nEch - 1] echo[[2]])/1000.,
			"FourthDimension"->"EchoTime",
			"DataClass"->class
		|>];

		Table[
			{i, suffix} = Switch[dixType, "Mixed", {1, ""}, "Phase", {4, "ph"}, "Real", {2, "real"}, "Imaginary", {3, "imag"}];
			(*export to the correct folder*)
			outFile = GenerateBidsFileName[fol, <|parts, "type"->type, GetClassName[class, stkName], 
				"suf"->Flatten@{datType["Suffix"], suffix}|>];
			(*-----*)AddToLog[{"Exporting to file:", outFile}, 4];
			BidsExportNii[outFile, data[[i]], vox, Automatic, MergeJSON[{info, infoExtra}]];

		, {dixType, {"Mixed", "Phase", "Real", "Imaginary"}}];

		(*Delete used files*)
		DelFiles[files[[posIn]], del];
		,
		"Dixon-A",
		(*scanner maps and source echoes of any vendor, each file of the protocol gets its role from the ImageType*)
		(*the protocol, also as Philips separate series named s.water, s.fat, ... before the protocol name*)
		posIn = Union[
			GetJSONPosition[json, {{"ProtocolName", nameIn}}],
			GetJSONPosition[<|#, "ProtocolName" -> StringDelete[Lookup[#, "ProtocolName", ""], StartOfString ~~ "s." ~~ Except[" "].. ~~ " "]|>& /@ json, {{"ProtocolName", nameIn}}]
		];
		roles = DixonImageRole /@ json[[posIn]];
		found = Select[Join[dixonMapRoles, dixonSourceRoles], MemberQ[roles, #]&];
		debugBids[{"Dixon-A roles: ", roles}];

		(*report the files that are not used*)
		If[found === {},
			(*-----*)AddToLog[{"No Dixon images found with label ", nameIn, " skipping conversion"}, 4]
		];
		If[MemberQ[roles, _Missing],
			(*-----*)AddToLog[{"Not used, no Dixon ImageType:", FileBaseName /@ files[[Pick[posIn, roles, _Missing]]]}, 4]
		];

		(*loop over the roles and export them*)
		Do[
			pos = Pick[posIn, roles, role];

			If[MemberQ[dixonMapRoles, role],
				(*scanner map, the last file if the map is repeated*)
				pos = CheckPos[pos];
				(*-----*)AddToLog[{"Importing dataset with properties: ", nameIn, role}, 4];
				info = json[[pos]];
				{data, vox, aff} = BidsImportNii[ConvertExtension[files[[pos]], ".nii"]]
				,
				(*source echoes sorted by echo time and number, the last series if an echo is repeated*)
				echo = GroupBy[pos, {Lookup[json[[#]], "EchoTime", #], Lookup[json[[#]], "EchoNumber", 0]}&, Last];
				If[Length[echo] < Length[pos],
					(*-----*)AddToLog[{"!!!!!!!!!!!!!!! Repeated echoes, using the last series, not used:",
						FileBaseName /@ files[[Complement[pos, Values[echo]]]], "!!!!!!!!!!!!!!!!!!!"}, 4]
				];
				pos = Values@KeySort@echo;
				(*-----*)AddToLog[{"Importing", Length[pos], "datasets with properties: ", {nameIn, Replace[role, "" -> "mag"]}}, 4];
				info = Join[MergeJSON[json[[pos]]], <|"FourthDimension"->"EchoTime", "DataClass"->class|>];

				(*the scanner stored one echo time for different echoes, use the echo spacing of the config after the first echo*)
				If[!DuplicateFreeQ[Lookup[json[[pos]], "EchoTime", 0]],
					echo = datType["Process", "EchoTime"];
					If[!MatchQ[echo, _?NumberQ | {_?NumberQ, _?NumberQ}],
						(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - EQUAL ECHO TIMES IN THE DATA, set EchoTime to the echo spacing in ms in Process !!!!!!!!!!!!!!!!!!!"}, 4];
						Continue[]
					];
					info["EchoTime"] = json[[First[pos], "EchoTime"]] + Range[0, Length[pos] - 1] Last[Flatten[{echo}]] / 1000.;
					(*-----*)AddToLog[{"Equal echo times in the data, using the echo spacing of the config, echo times [ms]:", 1000. info["EchoTime"]}, 4]
				];
				{data, vox, aff} = BidsImportNii[ConvertExtension[files[[pos]], ".nii"]];

				(*scale to magnitude, radians, real and imaginary*)
				siemens = SiemensQ[info];
				If[siemens && role =!= "",
					(*-----*)AddToLog[{"!!!!!!!!!!!!!!! Siemens", role, "scaling is not tested !!!!!!!!!!!!!!!!!!!"}, 4]
				];
				data = DixonSourceScale[Transpose[data], role, siemens]
			];
			(*-----*)AddToLog[{"Dimensions:", Dimensions@data, "; Voxel size:", vox}, 4];

			(*export to the correct folder*)
			outFile = GenerateBidsFileName[fol, <|parts, "type"->type, GetClassName[class, stkName],
				"suf"->Flatten@{datType["Suffix"], role}|>];
			(*-----*)AddToLog[{"Exporting to file:", outFile}, 4];
			BidsExportNii[outFile, data, vox, aff, MergeJSON[{info, infoExtra, BidsGeometry[aff, data]}]];

			(*delete used files*)
			DelFiles[files[[pos]], del];
		, {role, found}];(*close loop over roles*)
		,
		"Dixon",
		(*default script with bids standard of each echo in one file*)
		(*get the position of the files needed loop over dixon data types*)
		Table[
			(*get the position of the files needed*)
			pos = GetJSONPosition[json, {{"ProtocolName", nameIn}, {"ImageType", dixType}}, "EchoNumber"];

			(*-----*)AddToLog[{"Importing", Length[pos], "datasets with properties: ", {nameIn, dixType}}, 4];
			debugBids["Converting Dix data of type ", dixType, ", json position: ", pos];

			If[pos==={},
				(*-----*)AddToLog[{"No json files found with label ", nameIn , " and type ", dixType, " skipping conversion"}, 4],
				(*if json files found import them*)
				info = MergeJSON[json[[pos]]];
				{data, vox, affs} = Transpose[ImportNii[#, NiiMethod -> "geometry"]&/@ConvertExtension[files[[pos]], ".nii"]];
				aff = None;

				If[ToExpression[First@StringSplit[info["SoftwareVersions"], "\\" | "."]] >= 12,
					(*philips release 12*)
					Which[
						(*data export of GE echo data (MOTION)*)
						First[info["ImageType"]] === "ORIGINAL",
						data = Partition[Flatten[data, 1], Length[data]];
						,
						(*data export of DIXON echo data (MOTOR/TWITCH)*)
						First[info["ImageType"]] === "DERIVED",
						{e, s} = info /@ {"EchoTrainLength", "PhaseEncodingStepsOutOfPlane"};

						debugBids["!!!!!! 12.3 Derived: data dimensions:", Dimensions@data];
						debugBids["Echo / Slices:", {e, s, e/2, s/2}];
						
						Switch[dixType, 
							"Mixed",
							data = Partition[Flatten[data, 1], e];
							Table[data[[i]] = RotateRight[data[[i]]], {i, 1, s, e/2}];
							info["EchoTime"] = Sort[info["EchoTime"]];
							,
							"Phase",
							phase1 = Partition[Flatten[Flatten[data, {1, e/2}][[Range[1, e, 2]]], 1], e];
							Table[phase1[[i]] = RotateRight[phase1[[i]]], {i, 2, s/2, e/2}];
							phase2 = Partition[Flatten[Flatten[data, {1, e/2}][[Range[2, e, 2]]], 1], e];
							Table[phase2[[i]] = RotateRight[phase2[[i]]], {i, 2, s/2, e/2}];
							data = Join[phase1, phase2];
						]
					];
					, 
					(*philips older release*)
					data = Transpose[data];
					aff = BidsAffine[affs];
				];

				vox = First@vox;
				(*-----*)AddToLog[{"Dimensions:", Dimensions@data, "; Voxel size:", vox}, 4];

				(*correct data for different types*)
				{data, suffix} = Switch[dixType,
					"Mixed", {1000. data / 2047.,""},
					"Phase", {Pi (data - 2047.) / 2047.,"ph"},
					"Real", {1000.(data - 2047.) / 2047.,"real"},
					"Imaginary", {1000. (data - 2047.) / 2047.,"imag"}
				];

				(*make the additional mandatory bids json values*)
				infoExtra = Join[infoExtra, <|
					"FourthDimension"->"EchoTime",
					"DataClass"->class
				|>];

				(*export to the correct folder*)
				outFile = GenerateBidsFileName[fol, <|parts, "type"->type, GetClassName[class, stkName], 
					"suf"->Flatten@{datType["Suffix"], suffix}|>];
				(*-----*)AddToLog[{"Exporting to file:", outFile}, 4];
				BidsExportNii[outFile, data, vox, aff, MergeJSON[{info, infoExtra, BidsGeometry[aff, data]}]];

				(*Delete used files*)
				DelFiles[files[[pos]], del];
			]
		(*Close loop over dixon data types*)
		, {dixType, {"Mixed", "Phase", "Real", "Imaginary"}}]
		,
		_,
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - unknown Process Method", datType["Process", "Method"], "!!!!!!!!!!!!!!!!!!!"}, 4]
	]
]


(* ::Subsubsection::Closed:: *)
(*BidsConvertDwi*)


BidsConvertDwi[{fol_, parts_}, {nameIn_, stkName_}, {files_, json_}, datType_, extra_, del_] := Block[{
		type, infoExtra, pos, posIn, info, data, vox, grad, val, outFile, class, vx, vy, vz, dx, dy, dz, sx, sy, sz,
		off, diffFile, hasBval, hdr, noFiles, sel, aff
	},

	{type, class} = datType /@ {"Type", "Class"};
	infoExtra = extra;

	noFiles = False;

	Switch[class,
		"Volumes",
		(*if volumes get the position of the files needed*)
		pos = posIn = GetJSONPosition[json, {{"ProtocolName", #}}] & /@ nameIn;
		debugBids["Converting DWI data ", nameIn, ", json position: ", pos];
		
		If[Flatten[pos]==={}, 
			noFiles = True;
			(*-----*)AddToLog[{"No json files found with label ", nameIn , " skipping conversion"}, 4],

			(*get the json and data*)
			(*-----*)AddToLog[{"Importing datasets with properties: ", nameIn}, 4];
			posIn = Flatten[posIn];
			pos = CheckPos/@pos;
			info = json[[First@pos]];
			diffFile = ConvertExtension[files[[#]],".nii"]&/@pos;

			hasBval = (FileExistsQ[ConvertExtension[#,".bval"]]&&FileExistsQ[ConvertExtension[#,".bvec"]])&/@diffFile;
			hasBval = AllTrue[hasBval, # === True &];

			If[hasBval,
				{data, grad, val, vox, aff, hdr} = Transpose[BidsImportDiff /@ diffFile];
				{data, grad, val, vox} = ConcatenateDiffusionData[data, grad, val, vox];
				(*header of the first file and the common geometry*)
				hdr = First@hdr;
				aff = BidsAffine[aff];
				,
				(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - NO BVAL OR BVEC FILE !!!!!!!!!!!!!!!!!!!"}, 4];
			]
		];

		,_ ,
		(*get the position of the files needed*)
		sel = If[First[json]["Manufacturer"]==="Siemens",
			{{"SeriesDescription", nameIn}},
			{{"ProtocolName", nameIn}}
		];
		pos = posIn = GetJSONPosition[json, sel];
		debugBids["Converting DWI data ", nameIn, ", json position: ", pos];

		If[pos==={}, 
			noFiles = True;
			(*-----*)AddToLog[{"No json files found with label ", nameIn , " skipping conversion"}, 4],

			(*get the json and data*)
			(*-----*)AddToLog[{"Importing dataset with properties: ", nameIn}, 4];
			pos = CheckPos[pos];
			info = json[[pos]];
			diffFile = ConvertExtension[files[[pos]],".nii"];

			hasBval = FileExistsQ[ConvertExtension[diffFile,".bval"]] && FileExistsQ[ConvertExtension[diffFile,".bvec"]];

			If[hasBval,
				{data, grad, val, vox, aff, hdr} = BidsImportDiff[diffFile],
				(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - NO BVAL OR BVEC FILE !!!!!!!!!!!!!!!!!!!"}, 4];
			];
		]
	];

	(*without gradients there is no data, the raw files are kept*)
	If[!noFiles && hasBval,
		(*-----*)AddToLog[{"Dimensions:", Dimensions@data, "; Voxel size:", vox}, 4];

		(*get the offset to add to header*)
		{vz, vy, vx} = vox;
		{sz, sy, sx} = vox Dimensions@data[[All, 1]];
		{dz, dy, dx} = {"qOffsetZ", "qOffsetY", "qOffsetX"} /. hdr;
		off = -{(sz - vz)/2, (dy + sy) - vy, dx};

		(*make the additional mandatory bids json values*)
		infoExtra = Join[infoExtra, <|
			"Offset"->off,
			"FourthDimension"->"Diffusion",
			"DataClass"->class
		|>];

		(*export to the correct folder*)
		debugBids[{parts, type, GetClassName[class, stkName], datType["Suffix"]}];
		outFile = GenerateBidsFileName[fol, <|parts, "type"->type, GetClassName[class, stkName], 
			"suf"->{datType["Suffix"]}|>];
		(*-----*)AddToLog[{"Exporting to file:", outFile}, 5];
		ExportBval[val, ConvertExtension[outFile, ".bval"]];
		ExportBvec[grad, ConvertExtension[outFile, ".bvec"]];
		BidsExportNii[outFile, data, vox, aff, MergeJSON[{info, infoExtra, BidsGeometry[aff, data]}]];

		(*Delete used files*)
		DelFiles[files[[posIn]], del];
	]
]


(* ::Subsubsection::Closed:: *)
(*BidsConvertMese*)


BidsConvertMese[{fol_, parts_}, {nameIn_, stkName_}, {files_, json_}, datType_, extra_, del_] := Block[{
		type, infoExtra, pos, posIn, posMap, posNot, info, data, vox, outFile, echo, nEch, fit, class, len, noFiles, consistent, aff, affs
	},

	{type, class} = datType /@ {"Type", "Class"};
	infoExtra = extra;

	(*no scanner geometry and scanner T2 map unless the path sets it*)
	aff = None;
	posMap = {};

	(*skip when no json has exactly this protocol name*)
	If[GetJSONPosition[json, {{"ProtocolName", nameIn}}] === {},
	(*-----*)AddToLog[{"No json with protocol name ", nameIn, " found, skipping conversion"}, 4],

	(*newer dcm2niix writes one file per echo in the same layout for every release, older ones need the old handling*)
	noFiles = False;
	consistent = BidsDcmConsistentQ[json[[GetJSONPosition[json, {{"ProtocolName", nameIn}}]]]];
	debugBids["dcm2niix with consistent output: ", consistent];

	Which[
(*TODO
I have to properly implement the logic that figures out if its siemens of Philips and if its individual files of 4D and if the correct 
echo time is in the json. and then spit out warnings and skip when things are going wrong
*)
		(*if echo time exists assume 4D nii without correct echo times, only older dcm2niix writes 4D nii*)
		KeyExistsQ[Lookup[datType, "Process", <||>], "EchoTime"] && !consistent,

		pos = posIn = GetJSONPosition[json, {{"ProtocolName", nameIn}}];
		debugBids["Converting MESE data, json position: ", pos];

		(*get the json and data*)
		(*-----*)AddToLog[{"Importing dataset with properties: ", nameIn}, 4];
		pos = CheckPos[pos];
		(*echo times - get the echo time from the data json if present*)
		info = json[[pos]];

		If[KeyExistsQ[info, "EchoTime"] && KeyExistsQ[info, "EchoTrainLength"] || info["Manufacturer"]==="Siemens",
			{data, vox} = ImportNii[ConvertExtension[files[[pos]],".nii"]];
			,
			{data, fit, vox} = ImportNiiT2[ConvertExtension[files[[pos]],".nii"]];
		];
		(*-----*)AddToLog[{"Dimensions:", Dimensions@data, "; Voxel size:", vox}, 4];
		(*echo = Lookup[info, "EchoTime", datType["Process", "EchoTime"]/1000.];*)
		echo = datType["Process", "EchoTime"]/1000.;
		nEch = Lookup[info, "EchoTrainLength", Length[data[[1]]]];
		info = KeyDrop[info, "EchoTime"];
		echo = <|
			"EchoNumber" -> Range[nEch], 
			"EchoTime" -> (echo + Range[0, nEch - 1] echo)
		|>;
		debugBids[echo];

		,
		(*Else its a list of single echo nii files*)
		True,

		If[consistent && KeyExistsQ[Lookup[datType, "Process", <||>], "EchoTime"],
			(*-----*)AddToLog[{"The EchoTime of the config is ignored, the echo times are in the json files"}, 4]
		];

		(*get the position of the files needed*)
		pos = posIn = GetJSONPosition[json, {{"ProtocolName", nameIn}}, "EchoNumber"];
		debugBids["Converting MESE data ", nameIn, ", json position: ", pos];

		(*split the echoes from the scanner maps, they have no echo time*)
		If[consistent,
			pos = Select[pos, KeyExistsQ[json[[#]], "EchoTime"]&];
			posMap = Select[Complement[posIn, pos], MemberQ[Lookup[json[[#]], "ImageType", {}], "T2_MAP"]&];
			posNot = Complement[posIn, pos, posMap];
			If[posNot =!= {},
				(*-----*)AddToLog[{"Not used, no echo time:", FileBaseName /@ files[[posNot]]}, 4]
			]
		];
		info = MergeJSON[json[[pos]]];

		(*select only echos*)
		len = info["AcquisitionNumber"];
		len = If[ListQ[len], Max[len], Lookup[info, "EchoTrainLength", Length[pos]]];
		pos = pos[[;; Min[len, Length[pos]]]];
		info = MergeJSON[json[[pos]]];

		(*-----*)AddToLog[{"Importing ", Length[pos], "dataset with properties: ", nameIn}, 4];

		(*get the json and data*)
		{data, vox, affs} = Transpose[ImportNii[#, NiiMethod -> "geometry"]& /@ ConvertExtension[files[[pos]],".nii"]];

		(*files of the newer dcm2niix have to be complete and in order: all echos, equal sizes and increasing echo times*)
		noFiles = consistent && !And[
			Length[pos] === Lookup[info, "EchoTrainLength", Length[pos]],
			Length[DeleteDuplicates[Dimensions /@ data]] === 1,
			OrderedQ[Lookup[json[[pos]], "EchoTime", 0], Less]
		];

		If[noFiles,
			(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - INCOMPLETE OR UNORDERED ECHO FILES, convert the dicom data again !!!!!!!!!!!!!!!!!!!"}, 4];
			debugBids["!!!!!!!!!!!!! Echo files: ", Length[pos], Dimensions /@ data, info["EchoTime"]];
			,
			(*older dcm2niix writes release 12 data in another order, newer always one file per echo*)
			data = If[!consistent && ToExpression[First@StringSplit[info["SoftwareVersions"], "\\" | "."]] >= 12,
				AssociateTo[info, "EchoTime" -> Sort[info["EchoTime"]]];
				Partition[Flatten[data, 1], Length@data],(*philips release 12*)
				aff = BidsAffine[affs];
				Transpose[data](*philips older release*)];
			vox = First@vox;
			(*-----*)AddToLog[{"Dimensions:", Dimensions@data, "; Voxel size:", vox}, 4];
		];

		echo = <||>;
	];

	If[!noFiles,

	(*make the additional mandatory bids json values*)
	infoExtra = Join[infoExtra, echo, <|
		"FourthDimension"->"EchoTime",
		"DataClass"->class
	|>];

	(*export to the correct folder*)
	outFile = GenerateBidsFileName[fol, <|parts, "type"->type, GetClassName[class, stkName], 
		"suf"->{datType["Suffix"]}|>];
	(*-----*)AddToLog[{"Exporting to file:", outFile}, 5];
	BidsExportNii[outFile, data, vox, aff, MergeJSON[{info, infoExtra, BidsGeometry[aff, data]}]];

	(*export the scanner T2 map in ms next to the echoes*)
	If[posMap =!= {},
		pos = CheckPos[posMap];
		{data, vox, aff} = ImportNii[ConvertExtension[files[[pos]], ".nii"], NiiMethod -> "geometry", NiiScaling -> True];
		aff = BidsAffine[{aff}];
		(*-----*)AddToLog[{"Exporting the scanner T2 map to file:", outFile <> "_t2map"}, 5];
		BidsExportNii[outFile <> "_t2map", Clip[data, {0., Infinity}], vox, aff, MergeJSON[{json[[pos]], extra, BidsGeometry[aff, data]}]]
	];

	(*Delete used files*)
	DelFiles[files[[posIn]], del];
	];
	]
]


CheckPos[pos_] := Block[{posOut},
	posOut = Last[pos];
	If[Length[pos] > 1,
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! More than one file found using last !!!!!!!!!!!!!!!!!!!"}, 4];
		debugBids["!!!!!!!!!!!!!!! More than one file found using last: ", posOut];
	];
	posOut
]


DelFiles[files_, del_]:=Quiet@If[del,
	DeleteFile[ConvertExtension[files,#]]&/@{".nii", ".nii.gz", ".json", ".bval", ".bvec"}
];


(*header geometry of the nii files, a header that can not be read is logged*)
BidsFileGeometry[files_] := Block[{geo, bad},
	geo = NiiFileGeometry /@ files;
	bad = Pick[files, geo[[All, 2]], None];
	If[bad =!= {},
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! Can not read the header of", FileNameTake /@ bad, "!!!!!!!!!!!!!!!!!!!"}, 4]
	];
	geo
]


BidsAffine[files:(_?StringQ | {__?StringQ})] := BidsAffine[First /@ BidsFileGeometry[Flatten[{files}]]]

BidsAffine[affs:{(None | _?MatrixQ) ...}] := Which[
	(*no geometry in one of the files*)
	affs === {} || MemberQ[affs, None],
	(*-----*)AddToLog[{"No scanner position in the header, the output has no geometry"}, 4];
	None,
	(*files at different positions*)
	Max[Abs[# - First[affs]] & /@ affs] > 0.01,
	(*-----*)AddToLog[{"!!!!!!!!!!!!!!! Files are at different positions, no geometry in the header !!!!!!!!!!!!!!!!!!!"}, 4];
	None,
	(*common geometry*)
	True,
	First[affs]
]


BidsImportNii[file_?StringQ] := Block[{data, vox, aff},
	(*data, voxel size and scanner geometry in one read*)
	{data, vox, aff} = ImportNii[file, NiiMethod -> "geometry"];
	{data, vox, BidsAffine[{aff}]}
]

BidsImportNii[files:{__?StringQ}] := Block[{data, vox, aff},
	(*data, voxel size and scanner geometry of each file in one read*)
	{data, vox, aff} = Transpose[BidsParallelMap[ImportNii[#, NiiMethod -> "geometry"]&, files]];
	{data, First@vox, BidsAffine[aff]}
]


BidsImportDiff[file_?StringQ] := Block[{data, vox, hdr, val, grad},
	(*data, voxel size and header in one read*)
	{data, vox, hdr} = ImportNii[file, NiiMethod -> "header"];
	(*b-values and gradients*)
	{val, grad} = ImportBvalvec[file, FlipBvec -> False];
	{data, Round[grad, 0.00001], val, vox, BidsAffine[{First@NiiFileGeometry[hdr]}], hdr}
]


BidsGeometry[aff_, data_] := If[MatrixQ[aff] && ArrayQ[data],
	<|"Geometry" -> GeometryInfo[aff, Dimensions[data]]|>,
	<||>
]


(*the value most stacks have, the first of them when tied*)
BidsCommonVox[vox_] := Block[{v},
	v = Round[vox, 0.001];
	vox[[First@FirstPosition[v, First@MaximalBy[v, Count[v, #] &]]]]
]


(*stacks with another voxel size are rescaled to the common one*)
BidsRescaleStacks[dat_, vox_, voxC_] := MapThread[If[Max[Abs[#2 - voxC]] < 0.001, #1, RescaleData[#1, {#2, voxC}]] &, {dat, vox}]


BidsStackOrder[files_] := Block[{geo, affs, nz, n, dz, st, nzR, first, last, order, raw, over, warn, d, names},
	(*scanner geometry and number of slices of each stack, no geometry gives the config path*)
	geo = BidsFileGeometry[files];
	names = BidsStackLabel /@ files;
	If[!AllTrue[geo[[All, 1]], MatrixQ], Return[<|"NoPosition" -> Pick[names, MatrixQ /@ geo[[All, 1]], False]|>, Block]];
	affs = geo[[All, 1]];
	nz = geo[[All, 2, 1]];

	(*slice direction of the first stack, the slice step of most stacks and the slices at that step*)
	n = Normalize[affs[[1, 1 ;; 3, 1]]];
	st = Norm /@ affs[[All, 1 ;; 3, 1]];
	dz = BidsCommonVox[st];
	nzR = Round[nz st/dz];

	(*position of the first and last slice of each stack along the slice direction*)
	first = n . (#[[1 ;; 3]] . {1, 1, 1, 1}) & /@ affs;
	last = MapThread[n . (#1[[1 ;; 3]] . {#2, 1, 1, 1}) &, {affs, nz}];

	(*order along the slice direction and the overlap in slices per pair*)
	order = Ordering[first];
	raw = (last[[Most[order]]] - first[[Rest[order]]] + (st[[Most[order]]] + st[[Rest[order]]])/2)/dz;
	over = Round[raw];

	(*a gap or a stack inside another can not be joined*)
	If[AnyTrue[over, Negative] || AnyTrue[Transpose[{over, nzR[[Most[order]]], nzR[[Rest[order]]]}], #[[1]] >= Min[#[[2 ;;]]] &],
		Return[<|"Error" -> StringJoin["stacks ", ToString[names[[order]]], " overlap ", ToString[Round[raw, 0.1]], " slices: gap or stack inside another"]|>, Block]
	];

	(*largest in-plane shift of a stack origin to the first stack*)
	d = Max[Norm[# - (# . n) n] & /@ ((#[[1 ;; 3, 4]] - affs[[1, 1 ;; 3, 4]]) & /@ affs)];

	(*warnings for what the joining can not correct*)
	warn = {
		If[Max[Abs[raw - over], 0] > 0.1, StringJoin["overlap ", ToString[Round[raw, 0.01]], " slices is not a whole number, rounded to ", ToString[over]], Nothing],
		If[Max[Abs[Transpose[Normalize /@ Transpose[#[[1 ;; 3, 1 ;; 3]]]] - Transpose[Normalize /@ Transpose[affs[[1, 1 ;; 3, 1 ;; 3]]]]] & /@ affs] > 0.01, "stacks differ in orientation", Nothing],
		If[d > 0.5, StringJoin["stacks are shifted in plane by up to ", ToString[Round[d, 0.1]], " mm"], Nothing]
	};

	<|
		"Order" -> order,
		"Overlap" -> over,
		"Slices" -> nz[[order]],
		"SlicesRescaled" -> nzR[[order]],
		"Affine" -> affs[[First[order]]],
		"Affines" -> affs[[order]],
		"Warnings" -> warn,
		"Table" -> Table[<|
			"Stack" -> names[[order[[i]]]],
			"Slices" -> nz[[order[[i]]]],
			"Position [mm]" -> Round[{first[[order[[i]]]], last[[order[[i]]]]}, 0.1],
			If[i < Length[order], "Overlap next" -> over[[i]], Nothing]
		|>, {i, Length[order]}]
	|>
]


BidsTargetPieces[aff_, nz_, movAffs_, movNz_] := Block[{n, dz, o, k, ran, cut, over, warn},
	(*slice direction, step and first slice of the target grid*)
	n = Normalize[aff[[1 ;; 3, 1]]];
	dz = Norm[aff[[1 ;; 3, 1]]];
	o = aff[[1 ;; 3]] . {1, 1, 1, 1};

	(*target slice of the first and last slice of each moving stack*)
	k = MapThread[{n . (#1[[1 ;; 3]] . {1, 1, 1, 1} - o), n . (#1[[1 ;; 3]] . {#2, 1, 1, 1} - o)}/dz + 1 &, {movAffs, movNz}];

	(*whole target slices that cover each stack, cut to the target*)
	ran = {Floor[Min[#] + 0.01], Ceiling[Max[#] - 0.01]} & /@ k;
	cut = {Max[#[[1]], 1], Min[#[[2]], nz]} & /@ ran;
	over = If[Length[cut] > 1, cut[[;; -2, 2]] - cut[[2 ;;, 1]] + 1, {}];

	(*a stack outside the target, or stacks that do not follow the target slice direction can not be merged*)
	Which[
		AnyTrue[cut, #[[1]] > #[[2]] &],
		Return[<|"Error" -> StringJoin["stack outside the target, target slices ", ToString[ran]]|>, Block],
		!OrderedQ[cut[[All, 1]], Less] || AnyTrue[Transpose[{over, Most[cut], Rest[cut]}], #[[1]] > Min[#[[2, 2]] - #[[2, 1]], #[[3, 2]] - #[[3, 1]]] &],
		Return[<|"Error" -> StringJoin["stacks not in the target slice order or inside another, target slices ", ToString[ran]]|>, Block]
	];

	(*warnings for what the merging can not correct*)
	warn = {
		If[ran =!= cut, StringJoin["stacks partly outside the target, target slices ", ToString[ran], " cut to ", ToString[cut]], Nothing],
		If[Min[Abs[n . Normalize[#[[1 ;; 3, 1]]]] & /@ movAffs] < 0.999, "stacks are tilted to the target slices", Nothing]
	};

	<|"Ranges" -> cut, "Overlap" -> over, "Warnings" -> warn|>
]


BidsJoinPieces[dat_, ran_, nz_, join_] := Block[{runs, out, j, st},
	(*runs of pieces without a gap between them*)
	runs = Split[Range[Length[ran]], ran[[#1, 2]] >= ran[[#2, 1]] - 1 &];

	(*join each run and place it on the full target grid, zero outside the pieces*)
	out = ConstantArray[0., Prepend[Rest@Dimensions[First@dat], nz]];
	Do[
		j = If[Length[r] === 1, dat[[First@r]], join[dat[[r]], ran[[Most@r, 2]] - ran[[Rest@r, 1]] + 1]];
		st = ran[[First@r, 1]];
		out[[st ;; st + Length[j] - 1]] = j;
	, {r, runs}];
	out
]


(* ::Subsection:: *)
(*3. MuscleBidsProcess*)


(* ::Subsubsection::Closed:: *)
(*MuscleBidsProcess*)


Options[MuscleBidsProcess] = {ProcessSubjects->All, VersionCheck->False, BidsShowLog->False};

SyntaxInformation[MuscleBidsProcess] = {"ArgumentsPattern" -> {_, _., _., OptionsPattern[]}};

MuscleBidsProcess[folder_?StringQ, opts:OptionsPattern[]] := MuscleBidsProcess[folder, GetConfig[folder], opts];


MuscleBidsProcess[folder_?StringQ, config_?AssociationQ, opts:OptionsPattern[]] := Block[{dir},
	debugBids["starting MuscleBidsProcess"];
	dir = Directory[]; SetDirectory[folder];
	MuscleBidsProcess[
		ConfigLookup[config, "folders", "rawData"],(*the input folder for the data*)
		ConfigLookup[config, "folders", "derivedData"],(*the output folder for processing*)
		config["datasets"],(*what data for processing*)
		opts];
	SetDirectory[dir];	
]


MuscleBidsProcess[niiFol_?StringQ, outFol_?StringQ, datDis_?AssociationQ, opts:OptionsPattern[]] := BidsFolderLoop[niiFol, outFol, datDis, Method->"MuscleBidsProcess", opts]


(* ::Subsubsection::Closed:: *)
(*OptionsToJSON*)


(*option rules used in a processing call as json entries, so the exported json shows what was run*)
OptionsToJSON[opts_] := JSONSafe@KeyMap[SymbolName, Association[opts]]


(*values json cannot hold (Automatic, Missing, other symbols) become strings*)
JSONSafe[a_Association] := JSONSafe /@ a

JSONSafe[l_List] := JSONSafe /@ l

JSONSafe[x : (_String | _Integer | _Real | True | False | Null)] := x

JSONSafe[x_] := ToString[x]


(*the json that belongs to a data file, empty if there is none*)
SourceJSON[file_] := If[FileExistsQ[#], ImportJSON[#], <||>]&@ConvertExtension[file, ".json"]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsProcessI*)


MuscleBidsProcessI[{folIn_, folOut_}, datType_, verCheck_] := Block[{
		fol, parts, type, keys, procInfo, mcomp, files, sets, ta, io, info, pre
	},

	debugBids["Starting MuscleBidsProcessI"];
	debugBids[{folIn, folOut}];

	(*get the information needed for processing, e.g. session|repetition*)
	{fol, parts} = PartitionBidsFolderName[folIn];
	type = datType["Type"];
	(*source json keys copied to every output json, ForthDimension is the old spelling of converted data*)
	keys = {"EchoTime", "FourthDimension", "ForthDimension", "DataClass", "Stack",
		"OverLap", "SliceThickness", "SpacingBetweenSlices"};

	(*config settings and version that are added to every output json*)
	procInfo = JSONSafe@<|"ProcessSettings" -> Join[defaultConfig["Process"], Lookup[datType, "Process", <||>]], "ProcessVersion" -> QMRITools`$InstalledVersion|>;
	(*number of separate objects kept by the masks, 2 for two legs*)
	mcomp = ConfigLookup[datType, "Process", "MaskComponents"];

	(*see what needs to be processed*)
	files = BidsJsonFiles[folIn, BidsStackNames[datType["Label"], datType["Class"]]];
	If[files === {},
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - NO FILES FOUND !!!!!!!!!!!!!!!!!!!"}, 2];
		debugBids["No files found"];
		Return[];	
	];

	sets = If[MemberQ[{"megre", "tse", "mese"}, type],
		DeleteDuplicates[(ta = #;AssociateTo[ta, "suf"->{First[ta["suf"]]}])&/@PartitionBidsName[FileBaseName/@files]],
		DeleteDuplicates[PartitionBidsName[FileBaseName/@files]]];
	(*-----*)AddToLog[{"Found", ToString[Length[sets]], datType["Class"], "that will be processed:"}, 2];

	debugBids[Column@files];
	debugBids[Column@sets];

	(*folders and the json info every worker needs*)
	io = {fol, folOut};
	info = {keys, procInfo, mcomp};

	(*loop over sets, one worker per data type*)
	Table[
		(*-----*)AddToLog[dataToLog@set, 2];
		debugBids[{set, type, datType["Process", "Method"]}];
		Switch[type,
			"megre" | "tse",
			BidsProcessDixon[set, io, datType, verCheck, info],

			"dwi",
			(*processing is redone when the pre-processing ran*)
			pre = BidsProcessDwiPrep[set, io, datType, verCheck, info];
			BidsProcessDti[set, io, datType, verCheck, info, pre],

			"mese",
			BidsProcessMese[set, io, datType, verCheck, info],

			_,
			(*-----*)AddToLog["Unknown datatype for processing", 4]
		]
	, {set, sets}]
]


(* ::Subsubsection::Closed:: *)
(*BidsProcessDixon*)


BidsProcessDixon[set_, {fol_, folOut_}, datType_, verCheck_, {_, procInfo_, mcomp_}] := Block[{
		con, dixFiles, jsonFile, nFiles, phbpt, dbond, outFile, json, echos, mag, ph, real, imag, dixVox, magM, B0mask,
		pos, e1, e2, b0i, t2stari, watfr, fatfr, wat, fat, inph, outph, b0, t2star, r2star, phi, itt, res, outTypes,
		data, mask, sig, snr, n, phii, phbpi, phbp, field, settingPro, suffix, types, magph, exist, denOpts,
		dixOpts, phaseEchoes, phaseOpts, precRatio, precResult, t2prime, r2prime, rel, amp, r2w, r2f, ffc, t2sInfo,
		prec, fixT2, recOut, scanOut, recSet, recJson, recVox, dixOut, sigs, corr, dbondw, phcal, auto, gof, dixAff,
		recAff, bipolar, bp, bpt, phs, fatsh, flipped
	},

	(*get the context for exporting*)
	con = Context[con];

	Switch[datType["Process", "Method"],
		"Dixon-S" | "Dixon-P" | "Dixon" | "Dixon-B" | "Dixon-A",

		outFile = GenerateBidsFileName[folOut, set];
		debugBids[outFile];

		(*check if files are already done*)
		If[CheckFile[outFile, "done", verCheck],
			(*if check file has label done and version is recent skip*)
			(*-----*)AddToLog["Processing already done for: ", True, 3];
			(*-----*)AddToLog[outFile, 4],

			(*-----*)AddToLog["Starting processing for data:", 3, True];
			outTypes = {};
			scanOut = {};
			echos = {};
			phaseOpts = {};
			settingPro = <||>;
			corr = <||>;
			dixAff = None;

			(*----------------------------------------------*)
			(*-------- TSE/GE online recon scripts ---------*)
			(*----------------------------------------------*)

			(*branch 1: data with online reconstruction, default to the standard dixon types if not configured*)
			(*results get overwritten by branch 2 if dixon processing is feasible.*)
			If[MemberQ[{"Dixon-S", "Dixon-P", "Dixon-A"}, datType["Process", "Method"]],
				(*Dixon-A without Types takes the scanner maps that are there*)
				auto = datType["Process", "Method"] === "Dixon-A" && !KeyExistsQ[datType["Process"], "Types"];
				suffix = If[auto,
					dixonMapRoles,
					Lookup[datType["Process"], "Types", {"wat", "fat", "inph", "outph"}]
				];
				If[MatrixQ[suffix], {suffix, types} = Transpose@suffix];

				dixFiles = GenerateBidsFileName[fol, <|set, "suf"->{datType["Suffix"], #}|>]&/@suffix;
				nFiles = ConvertExtension[dixFiles, ".nii"];
				(*-----*)AddToLog[First@dixFiles, 4];

				exist = NiiFileExistQ /@ nFiles;
				If[!Or@@exist,
					(*-----*)AddToLog[{"Could not find any of the ", First@dixFiles}, 4],
					If[!auto && !AllTrue[exist, TrueQ], (*-----*)AddToLog[{"Missing types for ", set, ": ", Pick[suffix, exist, False]}, 4]];
					{suffix, nFiles} = {Pick[suffix, exist], Pick[nFiles, exist]};

					(*-----*)AddToLog["Importing the data", 4];
					{data, dixVox, dixAff} = BidsImportNii[nFiles];
					json = ImportJSON[ConvertExtension[First[nFiles], ".json"]];

					pos = Flatten[Position[suffix, #] & /@ {"inph", "outph", "fat", "wat"}];
					debugBids[pos];
					mask = If[pos==={}, 1,
						Mask[NormalizeMeanData[Transpose[NormalizeData /@ data[[pos]]]], 15,
							MaskSmoothing -> True, MaskComponents -> mcomp, MaskClosing -> 2, MaskDilation -> 1]
					];
					debugBids[{Dimensions@mask, Dimensions@data}];

					If[MemberQ[suffix, "wat"], wat = mask data[[Position[suffix, "wat"][[1,1]]]]];
					If[MemberQ[suffix, "fat"], fat = mask data[[Position[suffix, "fat"][[1,1]]]]];
					If[MemberQ[suffix, "inph"], inph = mask data[[Position[suffix, "inph"][[1,1]]]]];
					If[MemberQ[suffix, "outph"], outph = mask data[[Position[suffix, "outph"][[1,1]]]]];
					If[MemberQ[suffix, "gof"], gof = mask data[[Position[suffix, "gof"][[1,1]]]] / 1000.];

					If[MemberQ[suffix, "t2star"],
						t2star = mask data[[Position[suffix, "t2star"][[1,1]]]] / 10000.;
						r2star = DivideNoZero[1, t2star];
						AppendTo[suffix, "r2star"]];
					If[MemberQ[suffix, "fatfr"],
						fatfr = mask data[[Position[suffix, "fatfr"][[1,1]]]] / 1000.;
						If[!MemberQ[suffix, "watfr"], watfr = mask - fatfr; AppendTo[suffix, "watfr"]];
					];

					If[!MemberQ[suffix, "fatfr"] && MemberQ[suffix, "wat"] && MemberQ[suffix, "fat"],
						{watfr, fatfr} = MaskData[DixonToPercent[wat, fat], mask];
						AppendTo[suffix, "fatfr"];
						If[!MemberQ[suffix, "watfr"], AppendTo[suffix, "watfr"]];
					];

					outTypes = suffix;
					settingPro = <|"DixonSource" -> "ScannerRecon"|>;
				];
			(*close branch 1*)
			];

			(*-------------------------------------------*)
			(*-------- GE offline recon scripts ---------*)
			(*-------------------------------------------*)

			(*branch 2: philips data with offline reconstruction not tested for Siemens*)
			If[MemberQ[{"Dixon", "Dixon-B", "Dixon-A"}, datType["Process", "Method"]],
				(*keep the scanner maps of branch 1, exported with the suffix scan when the fit below succeeds*)
				recOut = Table[outName -> ToExpression[con<>outName], {outName, outTypes}];
				{recSet, recJson, recVox, recAff} = {settingPro, json, dixVox, dixAff};

				(*input file names*)
				dixFiles = GenerateBidsFileName[fol, <|set, "suf"->{datType["Suffix"], #}|>]& /@ {"real", "imag"};
				jsonFile = ConvertExtension[First@dixFiles, ".json"];
				nFiles = ConvertExtension[dixFiles, ".nii"];
				magph = False;

				(*if not real imag check for mag phase*)
				If[!FileExistsQ[jsonFile],
					dixFiles = GenerateBidsFileName[fol, <|set, "suf"->{datType["Suffix"], #}|>]& /@ {"", "ph"};
					jsonFile = ConvertExtension[First@dixFiles, ".json"];
					nFiles = ConvertExtension[dixFiles, ".nii"];
					magph = True;
				];

				(*-----*)AddToLog[First@dixFiles, 4];

				(*Check if needed json Exist*)
				If[!FileExistsQ[jsonFile],
					(*-----*)AddToLog["Could not find the needed JSON file", 4];
					,
					(*Check if needed nii Exist*)
					If[!AllTrue[nFiles, NiiFileExistQ],
						(*-----*)AddToLog[{"Could not find all the ", First@dixFiles}, 4];
						,
						(*-----*)AddToLog["Importing the data", 4];

						(*import the data*)
						json = ImportJSON[jsonFile];
						{echos, field} = json /@ {"EchoTime", "MagneticFieldStrength"};

						If[magph,
							{{mag, ph}, dixVox, dixAff} = BidsImportNii[nFiles];
							real = mag Cos[ph];
							imag = mag Sin[ph];
							,
							{{real, imag}, dixVox, dixAff} = BidsImportNii[nFiles];
							{mag, ph} = Through[{Abs, Arg}[real + I imag]];
						];
						debugBids[{Length[echos], Dimensions[real]}];

						(*check if number of echos matches number of volumes*)
						If[Length[echos] =!= Dimensions[real][[2]],
							(*-----*)AddToLog[{"!!!!! Dimensions echos not match !!!!! echos:", Length[echos], "volumes:", Dimensions[real][[2]], "- skipping Dixon fit"}, 4],

							(*Apply background mask*)
							magM = NormalizeMeanData@mag;
							B0mask = Mask[magM, 15, MaskSmoothing->True, MaskComponents -> mcomp, MaskClosing->2, MaskDilation->1];
							{real, imag} = MaskData[#, B0mask] &/@ {real, imag};

							(*-----*)AddToLog["Starting denoising and SNR calculation", 4, True];
							denOpts = {PCAKernel -> 5, Method -> "Patch", PCAComplex -> True};
							{{real, imag}, sig} = PCADeNoise[{real, imag}, Sequence @@ denOpts];
							{mag, ph} = Through[{Abs, Arg}[real + I imag]];
							snr = SNRCalc[Mean@Transpose@mag, sig];
							prec = ConfigLookup[datType, "Process", "DixonPrecessions"];
							flipped = {};

							Switch[datType["Process", "Method"],
								(*Dixon processing scrip for multi echo gradient echo complex data as used in motion study*)
								"Dixon" | "Dixon-A",

								(*see if there are dixon flips*)
								{{mag, ph, real, imag}, flipped} = FixDixonFlips[{mag, ph, real, imag}];
								(*-----*)If[flipped =!= {}, AddToLog[{"Found and corrected 180 degree phase flips in echoes: ", flipped}, 4]];

								(*calculated field maps*)
								(*-----*)AddToLog[{"Starting field map calculation"}, 4, True];
								bipolar = ConfigLookup[datType, "Process", "DixonBipolar"];
								phaseOpts = {DixonFieldStrength -> field, DixonPrecessions -> prec, DixonBipolar -> bipolar,
									DixonGraphCut -> ConfigLookup[datType, "Process", "DixonGraphCut"]};
								{{b0i, t2stari, phii, phbpi}, {e1, e2, n}} = DixonPhase[{real, imag}, echos, Sequence @@ phaseOpts];
								phaseEchoes = {e1, e2};
								(*-----*)AddToLog[{"used echo ", ToString[e1], "(", 1000 echos[[e1]],"ms ) and", ToString[e2], "(", 1000 echos[[e2]], "ms )"}, 5];

								(*perform the IDEAL dixon fit, with double bond fat model if enough echos*)
								(*-----*)AddToLog["Starting Dixon reconstruction", 4, True];
								fixT2 = ConfigLookup[datType, "Process", "DixonFixT2"];
								(*the bipolar phase terms are not fitted with few echoes or without bipolar readout*)
								{bp, bpt} = {bipolar && Length[echos] > 3, bipolar && Length[echos] > 4};
								(*-----*)If[!bipolar, AddToLog["No bipolar readout, the bipolar phases are not fitted (no phbpi, phbp and phbpt output)", 5]];
								(*-----*)If[bipolar && !bpt, AddToLog[{"!! Only", Length[echos], "echoes:", If[bp, "the bipolar phase time term is", "the bipolar phases are"],
									"not fitted (no", If[bp, "phbpt", "phbp and phbpt"], "output)"}, 5]];
								dixOpts = {
									DixonPrecessions -> prec, DixonPhases -> {True, True, bp, True, bpt},
									DixonFixT2 -> fixT2, DixonFieldStrength -> field,
									DixonAmplitudes -> If[Length[echos] > 6, "CallDB", "Fixed"], DixonTolerance -> 1,
									DixonPhaseCorrection -> ConfigLookup[datType, "Process", "DixonPhaseCorrection"],
									DixonFixBonds -> If[Length[echos] > 6, ConfigLookup[datType, "Process", "DixonFixBonds"], False],
									DixonFatShift -> ConfigLookup[datType, "Process", "DixonFatShift"]
								};

								dixOut = DixonReconstruct[{real, imag}, echos, {b0i, t2stari, phii, phbpi}, Sequence @@ dixOpts,
									DixonGeometry -> If[dixAff === None, dixVox, dixAff]];
								{{watfr, fatfr}, sigs, {inph, outph}, {phs, {t2star, r2star}}, itt, res} = dixOut[[1 ;; 6]];
								b0 = First[phs];
								phbp = If[bp, phs[[2]], 0. b0];
								phi = phs[[If[bp, 3, 2]]];
								If[bpt, phbpt = phs[[4]]];
								{wat, fat} = sigs[[1 ;; 2]];
								corr = If[Length[dixOut] > 6, dixOut[[7]], <||>];
								If[KeyExistsQ[corr, "PhaseCorrectionInfo"],
									(*-----*)AddToLog[If[corr["PhaseCorrectionInfo", "Corrected"],
										{"Echo phase correction:", corr["PhaseCorrectionInfo", "Voxels"], "low fat voxels,",
											corr["PhaseCorrectionInfo", "Coordinates"], "coordinates"},
										{"Echo phase correction skipped:", corr["PhaseCorrectionInfo", "Reason"]}
									], 5]
								];
								If[KeyExistsQ[corr, "BondFitInfo"],
									(*-----*)AddToLog[{"Fixed double bond:", Round[corr["BondFitInfo", "ReferenceDB"], 0.01], "from",
										corr["BondFitInfo", "ReferenceVoxels"], "voxels (", corr["BondFitInfo", "ReferenceSource"], ")"}, 5]
								];
								outTypes = {If[bp, "phbp", Nothing], "phi", If[bpt, "phbpt", Nothing], "phii", If[bipolar, "phbpi", Nothing]};

								(*double bond map, with fixed bonds dbond is the fitted map and dbondw the one used*)
								If[Length[sigs] > 2,
									If[KeyExistsQ[corr, "BondFit"],
										{dbond, dbondw} = {corr["BondFit"], sigs[[3]]};
										outTypes = Join[{"dbond", "dbondw"}, outTypes];
										,
										dbond = sigs[[3]];
										PrependTo[outTypes, "dbond"];
									]
								];

								(*echo phase correction map*)
								If[KeyExistsQ[corr, "PhaseCorrection"],
									phcal = corr["PhaseCorrection"];
									PrependTo[outTypes, "phcal"];
								];

								(*fat frequency shift map in ppm*)
								If[KeyExistsQ[corr, "FatShift"],
									(*-----*)AddToLog["Fat frequency shift included in the fit", 5];
									fatsh = corr["FatShift"];
									PrependTo[outTypes, "fatsh"];
									,
									(*-----*)If[ConfigLookup[datType, "Process", "DixonFatShift"] === True,
										AddToLog[{"Fat frequency shift skipped: needs at least 6 echoes, the data has", Length[echos]}, 5]]
								];

								(*with fixed T2 the fit gives R2', R2* adds the intrinsic water and fat R2 weighted by the fat fraction*)
								t2sInfo = If[fixT2,
									{t2prime, r2prime} = {t2star, r2star};
									{rel, amp} = {DixonRelaxivity, DixonAmplitudes} /. Options[DixonReconstruct];
									{r2w, r2f} = {1000. / rel[[1, 1]], 1000. Total[amp[[2]] / rel[[2]]] / Total[amp[[2]]]};
									ffc = Clip[fatfr, {0, 1}];
									r2star = Unitize[r2prime] (r2prime + (1 - ffc) r2w + ffc r2f);
									t2star = DivideNoZero[1., r2star];
									outTypes = Join[{"t2prime", "r2prime"}, outTypes];
									<|"InitEcho" -> n, "R2Water [1/s]" -> r2w, "R2Fat [1/s]" -> r2f,
										"Definition" -> "R2* = R2' + (1 - FF) R2Water + FF R2Fat, with R2' the fitted relaxation at fixed T2"|>
									,
									<|"InitEcho" -> n, "Definition" -> "fitted R2*"|>
								];

								,
								(*Dixon processing scrip for multi echo gradient echo complex data as used in Bochum cohort*)
								"Dixon-B",

								(*uwrap and convert B0 to hz*)
								(*-----*)AddToLog[{"Starting field map calculation"}, 4, True];
								(*split unwrap assumes two legs, switch off for single limb data*)
								b0i = ph[[All, -1]] - ph[[All, 1]];
								b0i = If[ConfigLookup[datType, "Process", "DixonUnwrapSplit"] =!= False,
									UnwrapSplit[b0i, mag, UnwrapDimension -> "3D", MonitorUnwrap -> False],
									Unwrap[b0i, UnwrapDimension -> "3D", MonitorUnwrap -> False]
								];
								b0i = b0i/(2 Pi (Last[echos] - First[echos]));
								phaseEchoes = {1, Length[echos]};
								t2sInfo = <|"Init" -> "T2Fit of the magnitude", "Definition" -> "fitted R2*"|>;
								(*calculate the t2 star from the two in phase images*)
								t2stari = T2Fit[mag, echos][[2]];

								debugBids[Dimensions/@{real,imag, b0i, t2stari}];
								debugBids[echos];

								(*perform the IDEAL dixon fit*)
								(*-----*)AddToLog["Starting Dixon reconstruction", 4, True];
								dixOpts = {DixonClipFraction -> True, DixonFieldStrength -> field, DixonPrecessions -> prec};
								{{watfr, fatfr}, {wat, fat}, {inph, outph},
									{{b0}, {t2star, r2star}}, itt, res} = DixonReconstruct[
										{real, imag}, echos, {b0i, t2stari}, Sequence @@ dixOpts];
							];

							(*check the precession sense of the fat model on the fitted data*)
							{precRatio, precResult} = DixonPrecessionCheck[{real, imag}, echos, fatfr,
								If[datType["Process", "Method"] === "Dixon-B", 0., phbp],
								DixonFieldStrength -> field, DixonPrecessions -> prec];
							(*-----*)AddToLog[{"Precession check:", precResult, "- residual ratio", Round[precRatio, 0.01]}, 5];

							(*settings used for the fit, exported with the data*)
							settingPro = <|
								"DixonSource" -> "QMRITools", "Denoise" -> OptionsToJSON[denOpts], "DixonFlippedEchos" -> flipped,
								"DixonPhaseEchos" -> phaseEchoes, "DixonPhaseSettings" -> OptionsToJSON[phaseOpts],
								"DixonSettings" -> OptionsToJSON[dixOpts], "DixonT2Star" -> JSONSafe[t2sInfo],
								"DixonPrecessionCheck" -> <|"Ratio" -> Round[precRatio, 0.001], "Result" -> precResult|>,
								"DixonCorrection" -> JSONSafe[KeyDrop[corr, {"PhaseCorrection", "BondFit", "FatShift"}]]
							|>;

							(*correct water and fat*)
							{wat, fat} = Abs[{wat, fat}];

							(*add outtypes present in both branches of dixon fitting*)
							outTypes = Join[{"real", "imag", "mag", "ph", "b0i", "t2stari",
								"b0", "t2star", "r2star", "inph", "outph", "wat", "fat",
								"watfr", "fatfr", "itt", "res", "snr", "sig"}, outTypes];
							scanOut = recOut;
						] (*close echo check*)
					] (*close nii check*)
				] (*close json check*)
			];(*close branch 2*)

			(*export the calculated data, check file and compress once, for whichever branch(es) produced data*)
			If[outTypes == {},
				(*no data to process found*)
				(*-----*)AddToLog[{"No data found for either branch, skipping: ", set}, 4]
				,
				(*data was found and processing done export what is needed *)
				(*-----*)AddToLog["Exporting the calculated data to:", 4];
				(*-----*)AddToLog[outFile,5];
				BidsExportNii@Table[
					{outFile<>"_"<>outName, ToExpression[con<>outName], dixVox, dixAff, MergeJSON[{json, procInfo, settingPro}]}
				, {outName, outTypes}];

				(*scanner maps next to the fit*)
				BidsExportNii@Table[
					{outFile<>"_"<>First[scanMap]<>"scan", Last[scanMap], recVox, recAff, MergeJSON[{recJson, procInfo, recSet}]}
				, {scanMap, scanOut}];

				MakeCheckFile[outFile, Sort@Join[
					{"Check"->"done", "Outputs" -> Join[outTypes, (First[#]<>"scan")& /@ scanOut], "SetProperties"->set},
					If[echos=!={}, {"EchoTimes"->echos}, {}]
				]];

				If[!compress, CompressNiiFiles[DirectoryName[outFile]]];
			];

			(*-----*)AddToLog["Finished processing", 3, True];
		];(*close dixon processing*)
	,

		_,
		(*-------------------------------------------*)
		(*-------------- Unknown megre --------------*)
		(*-------------------------------------------*)
		(*-----*)AddToLog[{"Unknown processing ", datType["Process"], "for datatype", datType["Type"]}, True, 3];
	]
]


(* ::Subsubsection::Closed:: *)
(*BidsProcessDwiPrep*)


BidsProcessDwiPrep[set_, {fol_, folOut_}, datType_, verCheck_, {keys_, procInfo_, mcomp_}] := Block[{
		con, diffFile, nfile, jsonFile, outFile, json, outTypes, grad, val, diffVox, mask, den, sig, snr, snr0, reg,
		filt, settingPre, regF, flip, per, split, rdim, raw, rmet, rician, denOpts, regOpts, aniso, diffAff, preProc
	},

	(*get the context for exporting*)
	con = Context[con];

	(*input file names*)
	diffFile = GenerateBidsFileName[fol, set];
	jsonFile = ConvertExtension[diffFile, ".json"];
	nfile = ConvertExtension[diffFile, ".nii"];

	(*output file names*)
	outFile = GenerateBidsFileName[folOut, set];
	debugBids[outFile];

	(*default settings*)
	settingPre = <||>;

	(*-------------------------------------------*)
	(*------- dwi pre -processing script --------*)
	(*-------------------------------------------*)

	(*check if pre-processing is already done*)
	preProc = False;
	If[CheckFile[outFile<>"_prep", "done", verCheck],
		(*if check file has label done and version is recent skip*)
		(*-----*)AddToLog["Pre-processing already done for: ", True, 3];
		(*-----*)AddToLog[outFile, 4],
		(*-----*)AddToLog["Starting pre-processing for data:", 3, True];
		(*-----*)AddToLog[diffFile, 4];

		If[!FileExistsQ[jsonFile],
			(*-----*)AddToLog["Could not find the needed JSON file",4],
			(*Check if needed nii Exist*)
			If[!(NiiFileExistQ[nfile] && FileExistsQ[ConvertExtension[nfile,".bval"]] && 
				FileExistsQ[ConvertExtension[nfile,".bvec"]]),
				(*-----*)AddToLog[{"Skipping, could not find .nii, .bval and .bvec"}, 4],
				(*-----*)AddToLog["Importing the data", 4];

				(*import the data*)
				json = ImportJSON[jsonFile];
				{raw, grad, val, diffVox, diffAff} = Most@BidsImportDiff[nfile];
				{raw, grad, val} = SortDiffusionData[NormalizeData[raw], grad, val];
				debugBids[{"Raw data dimensions", Dimensions[raw]}];

				(*gradient flip correction*)
				{flip, per} = ConfigLookup[datType, "Process", "FlipPermute"];
				settingPre = MergeConfig[settingPre, <| "FlipPermute" -> {flip, per} |>];
				(*-----*)AddToLog[{"Gradient flips used: ", flip, per}, 4];
				grad = FlipGradientOrientation[grad, flip, per];

				(*Denoise and SNR*)
				(*-----*)AddToLog["Starting dwi denoising", 4];
				mask = Mask[NormalizeMeanData[raw], ConfigLookup[datType, "Process", "Masking"], 
					MaskSmoothing->True, MaskComponents -> mcomp, MaskDilation->1];
				rician = ConfigLookup[datType, "Process", "RicianCorrection"];
				settingPre = MergeConfig[settingPre, <| "RicianCorrection" -> rician |>];
				denOpts = {Method -> "Similarity", PCAKernel -> 5, PCATolerance -> 0, PCARicianCorrect -> rician};
				settingPre = MergeConfig[settingPre, <| "Denoise" -> OptionsToJSON[denOpts] |>];
				{den, sig} = PCADeNoise[raw, mask, PCAOutput -> False, Sequence @@ denOpts];
				snr = SNRCalc[den, sig];
				snr0 = Mean@Transpose@First@SelectBvalueData[{snr, val}, {0, Max[{2, Min[val]}]}];
				debugBids[{"de-noised data dimensions", Dimensions[den]}];

				(*register data - 2D or 3D - each side separate*)
				(*-----*)AddToLog["Starting dwi motion and eddy correction", 4];
				rdim = ConfigLookup[datType, "Process", "RegistrationDimension"];
				rmet = ConfigLookup[datType, "Process", "RegistrationMethod"];
				split = ConfigLookup[datType, "Process", "SplitRegistration"];

				settingPre = MergeConfig[settingPre, <|
					"RegistrationDimension" -> rdim,
					"RegistrationMethod" -> rmet,
					"SplitRegistration" -> split
				|>];
				split = ConfigLookup[datType, "Process", "SplitRegistration"];
				regF = If[rdim==="2D", split = False; RegisterCardiacData, 
					If[split, RegisterDiffusionDataSplit, RegisterDiffusionData]];
				

				debugBids[{"Registration function", regF}];
				regOpts = {Iterations -> 300, NumberSamples -> 5000, MethodReg -> rmet, InterpolationOrderReg -> 1,
					BsplineSpacing -> {30, 30, 30}, BsplineDirections -> {0, 1, 1}};
				settingPre = MergeConfig[settingPre, <| "Registration" -> <|"Function" -> SymbolName[regF], "Settings" -> OptionsToJSON[regOpts]|> |>];
				reg = regF[{den, mask, diffVox}, PrintTempDirectory -> False, Sequence @@ regOpts];

				(*anisotropic filtering*)
				aniso = ConfigLookup[datType, "Process", "AnisotropicFilter"];
				(*-----*)AddToLog[If[aniso, "Starting anisotropic data smoothing", "No anisotropic data smoothing"], 4];
				filt = If[aniso, Unitize[reg] P2SDenoise[reg, mask], reg];
				settingPre = MergeConfig[settingPre, <| "AnisotropicFilter" -> If[aniso, "P2SDenoise", "None"] |>];

				(*export all the calculated data*)
				(*-----*)AddToLog["Exporting the calculated data to:", 4];
				(*-----*)AddToLog[outFile, 5];
				outTypes = {"raw", "den", "reg", "filt", "sig", "snr0", "snr"};

				BidsExportNii@Table[
					{outFile<>"_"<>outName, ToExpression[con<>outName], diffVox, diffAff, MergeJSON[{json, procInfo, settingPre}]}
				, {outName, outTypes}];
				Table[
					If[MemberQ[{"reg", "filt"}, outName], ExportBvalvec[{val, grad}, outFile<>"_"<>outName]]
				, {outName, outTypes}];

				(*export the check file*)
				MakeCheckFile[outFile<>"_prep", Sort@Join[
					{"Check"->"done", "Bvalue" -> val, "Gradient" -> grad, 
					"Outputs" -> outTypes, "SetProperties"->set},
					Normal@KeyTake[json, keys]
				]];

				(*compress the nii files if compression during ExportNii -> False*)
				If[!compress, CompressNiiFiles[DirectoryName[outFile]]];

				(*-----*)AddToLog["Finished pre-processing", 3, True];

				(*Set pre processing true, overrules check file for processing*)
				preProc = True;
			]
		]
	(*close preprocessing*)
	];

	preProc
]


(* ::Subsubsection::Closed:: *)
(*BidsProcessDti*)


BidsProcessDti[set_, {_, folOut_}, datType_, verCheck_, {keys_, procInfo_, mcomp_}, preProc_] := Block[{
		con, outFile, json, res, outTypes, niiFileP, jsonFileP, data, grad, val, diffVox, mask, reg, mean, s0i, fri,
		adci, pD, tens, s0, out, l1, l2, l3, md, fa, rd, field, settingPro, coil, off, int, dint, ivim, fasc, fascm,
		fbval, sel, norm, sigI, bv, init, ivimOpts, tensOpts, fascOpts, diffAff
	},

	(*get the context for exporting*)
	con = Context[con];

	(*output file name and default settings*)
	outFile = GenerateBidsFileName[folOut, set];
	settingPro = <||>;

	Switch[datType["Process", "Method"],

		"DTI",
		(*-------------------------------------------*)
		(*---------- dwi processing script ----------*)
		(*-------------------------------------------*)

		(*input file for processing*)
		niiFileP = ConvertExtension[GenerateBidsFileName[folOut, <|set, "suf"->{datType["Suffix"], "filt"}|>],".nii"];
		jsonFileP = ConvertExtension[niiFileP, ".json"];

		(*check if processing is already done, redo is prep is done*)					
		If[If[!preProc, CheckFile[outFile, "done", verCheck], False],
			(*if check file has label done and version is recent skip*)
			(*-----*)AddToLog["Processing already done for: ", True, 3];
			(*-----*)AddToLog[outFile, 4],
			(*-----*)AddToLog["Starting processing for data:", 3, True];
			(*-----*)AddToLog[niiFileP, 4];
			outTypes = {};

			If[!FileExistsQ[jsonFileP],
				(*-----*)AddToLog["Could not find the needed JSON file", 4];,

				(*Check if the needed nii files exist*)
				If[!(NiiFileExistQ[niiFileP]&&FileExistsQ[ConvertExtension[niiFileP,".bval"]]&&FileExistsQ[ConvertExtension[niiFileP,".bvec"]]),
					(*-----*)AddToLog[{"Skipping, could not find .nii, .bval and .bvec"}, 4],
					(*-----*)AddToLog["Importing the data", 4];

					(*import the data*)
					json = ImportJSON[jsonFileP];
					{data, grad, val, diffVox, diffAff} = Most@BidsImportDiff[niiFileP];
					mask = Mask[NormalizeMeanData[data], ConfigLookup[datType, "Process", "Masking"], 
						MaskSmoothing->True, MaskComponents -> mcomp, MaskClosing->2];
					data = MaskData[data, mask];

					(*perform gradient nonlinearity correction*)
					coil = ConfigLookup[datType, "Process", "GradientCorrection"];
					settingPro = Join[settingPro, <|"GradientCorrection"->coil|>];
					off = Lookup[json, "Offset", False];
					If[!StringQ[coil], coil = False,
						(*-----*)AddToLog[{"Using Gradient correction: ", coil}, 4];
						If[!VectorQ[off], coil = False;
							(*-----*)AddToLog["No offset defined in json, skipping grad correction" , 5],
							{int, dint} = MakeGradientDerivatives[diffVox, coil];
							coil = {diffVox, off, dint};
							outTypes = Join[{"field"}, outTypes];
						];
					];

					(*perform ivim correction*)
					ivim = ConfigLookup[datType, "Process", "IVIMCorrection"];
					settingPro = Join[settingPro, <|"IVIMCorrection"->ivim|>];
					If[ivim, (*-----*)AddToLog["Starting ivim calculation", 4];
						(*make initial guess for ivim*)
						{mean, bv} = MeanBvalueSignal[data, val];
						sigI = MeanSignal[mean];
						init = IVIMCalc[sigI, bv, {1, .05, .0015, .015}, IVIMFixed -> False, IVIMConstrained -> False];
						debugBids[{"IVIM Init", init}];
						(*actual ivim fitting*)
						ivimOpts = {IVIMConstrained -> True, IVIMFixed -> True};
						settingPro = Join[settingPro, <|"IVIMSettings" -> Join[OptionsToJSON[ivimOpts], <|"Init {S0, f, D, D*}" -> init|>]|>];
						{s0i, fri, adci, pD} = If[coil === False,
							(*use normal b-value*)
							IVIMCalc[data, val, init, Parallelize -> True, Sequence @@ ivimOpts],
							(*use gradient field corrected b-value*)
							IVIMCalc[data, {val, grad}, init, coil, Parallelize -> True, Sequence @@ ivimOpts]
						];
						debugBids[{"IVIM fit results", MinMax/@{s0i, fri, adci, pD}}];
						data = First@IVIMCorrectData[data, {s0i, fri, pD}, val, FilterMaps->False];
						adci = 1000 adci;
						outTypes = Join[{"mean", "adci", "fri", "s0i"}, outTypes];
					];

					(*perform the actual tensor calculation*)
					(*-----*)AddToLog["Starting tensor calculation", 4];
					tensOpts = {Method -> "iWLLS", RobustFit -> True};
					settingPro = Join[settingPro, <|"TensorSettings" -> OptionsToJSON[tensOpts]|>];
					{tens, s0, out} = Quiet@TensorCalc[data, grad, val, coil, FullOutput -> True,
						Parallelize -> True, MonitorCalc -> False, Sequence @@ tensOpts];
					If[coil === False, {out, res} = out, {out, res, field} = out];
					out = Total@Transpose@out;
					(*calculate tensor parameters*)
					{l1, l2, l3, md, fa} = ParameterCalc[tens];
					rd = Mean[{l2, l3}];

					(*perform fasciculation analysis*)
					fasc = ConfigLookup[datType, "Process", "FasciculationDetection"];
					settingPro = Join[settingPro, <|"FasciculationDetection"->fasc|>];
					If[fasc,
						(*-----*)AddToLog["Starting fasciculation analysis", 4];
						(*normalize the diffusion data based on the tensor, only volumes with b >= FasciculationBvalue {data, val, grad}*)
						fbval = ConfigLookup[datType, "Process", "FasciculationBvalue"];
						settingPro = Join[settingPro, <|"FasciculationBvalue"->fbval|>];
						reg = First@ImportNii[StringReplace[niiFileP, "filt" -> "reg"]];
						sel = SelectBvalueData[{reg, val, grad}, fbval];
						norm = NormalizeFasciculationData[sel[[1]], mask, {tens, sel[[3]], sel[[2]]}];
						(*perform activation analysis*)
						fascOpts = {IgnoreSlices -> {0, 0}, ActivationThreshold -> {3., .6}, ActivationIterations -> 10, ActivationBackground -> 10};
						settingPro = Join[settingPro, <|"FasciculationSettings" -> Join[OptionsToJSON[fascOpts], <|"ActivationSize" -> 4, "SizeMethod" -> "Voxels"|>]|>];
						fasc = First@FindActivations[norm, Sequence @@ fascOpts];
						{fasc, fascm} = SelectActivations[fasc, ActivationSize -> 4, SizeMethod -> "Voxels"];
						outTypes = Join[{"fasc", "fascm", "norm"}, outTypes];
					];

					(*export all the calculated data*)
					(*-----*)AddToLog["Exporting the calculated data to:", 4];
					(*-----*)AddToLog[outFile, 5];
					debugBids[Column[{json, settingPro}]];
					
					tens = Transpose[tens];
					outTypes = Join[{"data", "tens", "res", "out", "s0", 
						"l1", "l2", "l3", "md", "fa", "rd"}, outTypes];

					BidsExportNii@Table[
						{outFile<>"_"<>outName, ToExpression[con<>outName], diffVox, diffAff, MergeJSON[{json, procInfo, settingPro}]}
					, {outName, outTypes}];
					Table[
						If[outName === "data", ExportBvalvec[{val, grad}, outFile<>"_"<>outName]]
					, {outName, outTypes}];

					(*export the check file*)
					MakeCheckFile[outFile, Sort@Join[
						{"Check"->"done", "Bvalue" -> val, "Gradient" -> grad, 
							"Outputs" -> outTypes, "SetProperties"->set},
						Normal@KeyTake[json, keys]
					]];

					(*compress the nii files if compression during ExportNii -> False*)
					If[!compress, CompressNiiFiles[DirectoryName[outFile]]];

					(*-----*)AddToLog["Finished processing", 3, True];				
				]
			]
		(*close dti processing*)
		],

		_,
		(*-------------------------------------------*)
		(*--------------- Unknown dti ---------------*)
		(*-------------------------------------------*)
		(*-----*)AddToLog[{"Unknown processing ", datType["Process"], "for datatype", datType["Type"]}, True, 3];
	]
]


(* ::Subsubsection::Closed:: *)
(*BidsProcessMese*)


BidsProcessMese[set_, {fol_, folOut_}, datType_, verCheck_, {keys_, procInfo_, mcomp_}] := Block[{
		con, diffFile, nfile, jsonFile, outFile, json, echos, fatfr, wat, fat, res, outTypes, data, mask, sig, snr, s0,
		t2vox, t2w, t2f, b1, angle, ex, ref, thk, field, settingPro, shift, t2, pulse, cal, denOpts, epgOpts, calib,
		epgOut, t2Aff, fatMod, fatT2, b1Range, problem, realPulse, mapFile
	},

	(*get the context for exporting*)
	con = Context[con];

	Switch[datType["Process", "Method"],				

		"EPGT2"|"Exp",
		(*-------------------------------------------*)
		(*---------- EPG processing script ----------*)
		(*-------------------------------------------*)

		(*input file names*)
		diffFile = GenerateBidsFileName[fol, set];
		jsonFile = ConvertExtension[diffFile, ".json"];
		nfile = ConvertExtension[diffFile, ".nii"];

		(*output file names*)
		outFile = GenerateBidsFileName[folOut, set];

		(*check if files are already done*)
		If[CheckFile[outFile, "done", verCheck],
			(*if check file has label done and version is recent skip*)
			(*-----*)AddToLog["Processing already done for: ", True, 3];
			(*-----*)AddToLog[outFile, 4],
			(*-----*)AddToLog["Starting processing for data:", 3, True];
			(*-----*)AddToLog[diffFile, 4];

			(*Check if needed json Exist*)
			If[!FileExistsQ[jsonFile],
				(*-----*)AddToLog[{"Could not find the needed JSON file of", jsonFile}, 4];,
				(*Check if needed nii Exist*)
				If[!NiiFileExistQ[nfile],
					(*-----*)AddToLog[{"Could not find the data of", diffFile}, 4],

					(*check the fat model and the b1 range and what they need*)
					fatMod = ConfigLookup[datType, "Process", "EPGFatModel"];
					b1Range = ConfigLookup[datType, "Process", "EPGB1Range"];
					problem = Which[
						datType["Process", "Method"] =!= "EPGT2",
						"",
						fatMod =!= "EPG" &&
							!(fatMod === "Jcoupling" && ConfigLookup[datType, "Process", "Shift"] === True && 
								!VectorQ[ConfigLookup[datType, "Process", "Settings"], NumberQ]),
						"EPGFatModel has to be \"EPG\" or \"Jcoupling\", and \"Jcoupling\" needs the pulses in Settings and Shift true",
						!(VectorQ[b1Range, NumberQ] && Length[b1Range] === 2 && 0 < First[b1Range] < Last[b1Range] <= 2),
						"EPGB1Range has to be [min, max] between 0 and 2",
						fatMod === "Jcoupling" && !(0.3 <= First[b1Range] && Last[b1Range] <= 1),
						"EPGFatModel \"Jcoupling\" needs an EPGB1Range between 0.3 and 1",
						True,
						""
					];
					If[problem =!= "",
						(*-----*)AddToLog["Skipping, " <> problem, 4];
						MakeCheckFile[outFile, Sort@Join[{"Check" -> "error"}, Normal@datType]];
						Return[Null, Block]
					];

					(*-----*)AddToLog["Importing the data", 4];

					(*import the data*)
					json = ImportJSON[jsonFile];
					echos = json["EchoTime"];
					debugBids["importing: ", nfile];
					{data, t2vox, t2Aff} = BidsImportNii[nfile];

					If[ArrayDepth[data]=!=4,
						(*-----*)AddToLog["!!!!!!!!!!!!!!! SKIPPING - WRONG DATA DIMENSIONS !!!!!!!!!!!!!!!!!!!", 4];	
						debugBids["!!!!!!!!!!!!! Wrong data dimensions: ", Dimensions@data];
						,

						(*mask the background*)
						mask = Mask[NormalizeMeanData[data], ConfigLookup[datType, "Process", "Masking"], MaskSmoothing -> True, MaskComponents -> mcomp, MaskClosing -> 2];

						(*denoise and correct the Rician noise bias before the fit, the patch method gives an unbiased sigma*)
						(*-----*)AddToLog["Starting denoising and Rician bias correction", 4];
						denOpts = {PCAKernel -> 5, Method -> "Patch", PCARicianCorrect -> True};
						{data, sig} = PCADeNoise[MaskData[data, mask], mask, Sequence @@ denOpts];
						snr = SNRCalc[data[[All, 1]], sig];
						(*-----*)AddToLog[{"Median sigma and first echo SNR: ", Round[Median[Select[Flatten[sig], # > 0 &]], 0.01], Round[Median[Select[Flatten[snr], # > 0 &]], 0.1]}, 5];
						data = NormalizeData@data;
						settingPro = <|"Denoise" -> OptionsToJSON[denOpts]|>;

						Switch[datType["Process", "Method"],

							"EPGT2",

							(*determine the pulse profiles*)
							(*-----*)AddToLog["Calculating the slice profiles", 4];	
							{ex, ref} = ConfigLookup[datType, "Process", "Settings"];
							debugBids[{ex, ref, echos}];
							(*check if the profiles are given as numbers or as files*)
							angle = If[NumberQ[ex] && NumberQ[ref],
								shift = 0.;
								settingPro = Join[settingPro, <|"SliceProfile" -> "none, fixed flip angles"|>];
								{ex, ref},
								thk = json["SliceThickness"];
								(*field strength for the fat shift, zero if no shift*)
								field = If[ConfigLookup[datType, "Process", "Shift"] === True,
									Lookup[json, "MagneticFieldStrength", 3.],
									0.
								];
								pulse = GetPulseProfile[ex, ref,
									SliceRange -> 3 thk, SliceRangeSamples -> 6 thk, FatFieldStrength -> field
								];
								(*fat shift in profile samples, only given with a field strength*)
								shift = If[field > 0, pulse[[3]], 0.];
								settingPro = Join[settingPro, <|"SliceProfile" -> <|"SliceRange [mm]" -> 3 thk, "SliceRangeSamples" -> 6 thk, "FatFieldStrength [T]" -> field|>|>];
								If[field > 0,
									(*-----*)AddToLog[{"Shifting fat profile with: ", shift, " samples at ", field, " T"}, 4]
								];
								pulse[[1;;2]]
							];

							debugBids[Dimensions/@{data, t2vox}];

							(*calculate the water t2 map, the fit settings are exported with the data*)
							(*-----*)AddToLog["Starting EPG T2 calculation", 4];
							calib = ConfigLookup[datType, "Process", "EPGCalibrate"];
							fatT2 = ConfigLookup[datType, "Process", "EPGFatT2"];
							If[!NumberQ[fatT2], fatT2 = QMRITools`RelaxometryTools`Private`fatLipT2[fatMod]];
							(*real pulses need the pulse definitions and the positions of the slice profile, 0.25 mm steps*)
							realPulse = If[ConfigLookup[datType, "Process", "EPGPulseRelaxation"] === True && ListQ[ex] && ListQ[ref],
								{ex, ref, {3 thk, 0.25}},
								False
							];
							epgOpts = {
								DictT2IncludeWater -> True, EPGFitFat -> False, EPGCalibrate -> calib,
								EPGFitPoints -> 100, EPGFatShift -> shift,
								DictT2fValue -> fatT2, DictT2fRange -> {150, 250, 5},
								DictB1Range -> Append[b1Range, 0.02], DictT2Range -> {10, 60, 0.5},
								EPGRepetitionTime -> 1000 Lookup[json, "RepetitionTime", 0.],
								EPGFatModel -> fatMod, FatFieldStrength -> Lookup[json, "MagneticFieldStrength", 3.],
								EPGExchange -> ConfigLookup[datType, "Process", "EPGExchange"],
								EPGPulseRelaxation -> realPulse
							};
							(*without calibration the fit uses the fixed fat T2 and gives no calibration output*)
							epgOut = EPGT2Fit[data, 1000 echos, angle, MonitorCalc -> False, OutputCalibration -> True, Sequence @@ epgOpts];
							{{{t2w, t2f, b1}, {wat, fat, fatfr}, res}, cal} = If[calib, epgOut, {epgOut, "None, fixed fat T2"}];
							(*-----*)AddToLog[If[calib, {"Calibrated fat T2 and B1: ", cal}, {"Fixed fat T2: ", DictT2fValue /. epgOpts}], 4];
							settingPro = Join[settingPro, <|"EPGSettings" -> OptionsToJSON[epgOpts], "EPGCalibration" -> cal|>];

							outTypes = {"data", "t2w", "t2f", "b1", "wat", "fat", "fatfr", "res", "sig", "snr"};

							,
							"Exp",

							(*-----*)AddToLog["Starting exponential T2 fitting", 4];
							{s0, t2} = T2Fit[data, 1000 echos];
							settingPro = Join[settingPro, <|"T2FitSettings" -> OptionsToJSON[Options[T2Fit]]|>];

							outTypes = {"data", "t2", "s0", "sig", "snr"};
						];

						(*export all the calculated data*)
						(*-----*)AddToLog["Exporting the calculated data to:", 4];
						(*-----*)AddToLog[outFile, 5];		

						BidsExportNii@Table[
							{outFile<>"_"<>outName, ToExpression[con<>outName], t2vox, t2Aff, MergeJSON[{json, procInfo, settingPro}]}
						, {outName, outTypes}];

						(*export the scanner T2 map next to the fit*)
						mapFile = diffFile <> "_t2map";
						If[NiiFileExistQ[ConvertExtension[mapFile, ".nii"]],
							{data, t2vox, t2Aff} = BidsImportNii[ConvertExtension[mapFile, ".nii"]];
							BidsExportNii[outFile <> "_t2scan", data, t2vox, t2Aff, MergeJSON[{SourceJSON[mapFile], procInfo, <|"T2Source" -> "ScannerRecon"|>}]];
							outTypes = Append[outTypes, "t2scan"]
						];

						(*export the check file*)
						MakeCheckFile[outFile, Sort@Join[
							{"Check"->"done", "EchoTimes" -> echos, "Outputs" -> outTypes, "SetProperties"->set},
							Normal@KeyTake[json, keys]
						]];

						(*compress the nii files if compression during ExportNii -> False*)
						If[!compress, CompressNiiFiles[DirectoryName[outFile]]];

						(*-----*)AddToLog["Finished processing", 3, True];
					]
				]
			]
		(*close t2 processing*)
		],

		_,
		(*-------------------------------------------*)
		(*--------------- Unknown mese ---------------*)
		(*-------------------------------------------*)
		(*-----*)AddToLog[{"Unknown processing ", datType["Process"], "for datatype", datType["Type"]}, True, 3];
	]
]


(* ::Subsection:: *)
(*4. MuscleBidsMerge*)


(* ::Subsubsection::Closed:: *)
(*MuscleBidsMerge*)


Options[MuscleBidsMerge] = {ProcessSubjects->All, VersionCheck->False, BidsDateCheck->True, BidsShowLog->False};

SyntaxInformation[MuscleBidsMerge] = {"ArgumentsPattern" -> {_, _., _., OptionsPattern[]}};

MuscleBidsMerge[folder_?StringQ, opts:OptionsPattern[]] := MuscleBidsMerge[folder, GetConfig[folder], opts];


MuscleBidsMerge[folder_?StringQ, config_?AssociationQ, opts:OptionsPattern[]] := Block[{dir}, 
	debugBids["starting MuscleBidsMerge"];
	dir = Directory[]; SetDirectory[folder];
	MuscleBidsMerge[
		ConfigLookup[config, "folders", "derivedData"],(*the input folder for the data*)
		ConfigLookup[config, "folders", "mergeData"],(*the output folder for merging*)
		config["datasets"],(*what data merging*)
		opts];
	SetDirectory[dir];	
]


MuscleBidsMerge[datFol_?StringQ, merFol_?StringQ, datDis_?AssociationQ, opts:OptionsPattern[]] := BidsFolderLoop[datFol, merFol, datDis, Method->"MuscleBidsMerge", opts]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsMergeI*)


MuscleBidsMergeI[{folIn_, folOut_}, {datType_, allType_}, verCheck_] := Block[{
		nonQuant, multDim, native, binary, fol, parts, merge, fileCheck, 
		outFile, tarFile, tarStack, movStack, nStack, files, sameData, inputs,
		process, processMD, processAll, processNot, nSet, processStacks,
		overT, overM, pad, motion, reverse, split, metReg, settings, sup,
		target, cover, vox, voxTar, moving, movingMD, length, lengthMD, voxMov, names,
		posAll, posNat, posBin, posLin, posScale, overDrop, voxTarR, voxF, json,
		im, stacks, align, regTar, regMov, failed,
		geoT, geoM, geo, cfg, same, noPos, odd, voxC, affTar, affT, affN, affF, world, tarR, nzT, nzN, pcT, pcN, pc, nz, nWhole, whole, top
	},

	(*get the input settings*)
	debugBids["Starting MuscleBidsMergeI"];
	debugBids[{folIn, folOut}];
	debugBids[datType];

	(*muscle bids that are non quantitative of multi dimensional and or have to stay native*)
	nonQuant = {"inph", "outph", "wat", "fat", "inphscan", "outphscan", "watscan", "fatscan", "s0", "mean"};
	multDim = {"tens", "data", "filt", "fasc", "data", "reg"};
	native = {"tens", "fasc"};
	(*native types that have to stay 0 or 1*)
	binary = {"fasc"};

	(*get the outFile names*)
	{fol, parts} = PartitionBidsFolderName[folIn];
	merge = datType["Merging"];

	(*------------------ figure out the file names and check them ------------------*)

	outFile = BuildBidsNameFromConfig[{folOut, parts}, datType];
	debugBids[{parts, outFile}];

	(*target out file and input stack*)
	tarFile = BuildBidsNameFromConfig[{folOut, parts}, {datType, allType}, merge["Target"]];
	tarStack = BuildBidsNameFromConfig[{folOut, fol, parts}, {datType, allType}, merge["Target"]];
	fileCheck = AllTrue[NiiFileExistQ /@ tarStack, # &];
	debugBids[{datType["Class"], tarFile}];
	debugBids["target stack: ", Column@tarStack];
	debugBids[fileCheck];

	If[!fileCheck,
		(*-----*)AddToLog[{"Skipping merging since the target files could not be found"}, 3];
		Return[]];

	(*moving input stack*)
	movStack = BuildBidsNameFromConfig[{fol, parts}, datType, merge["Moving"]];
	fileCheck = AllTrue[NiiFileExistQ /@ movStack, # &];
	nStack = Length @ movStack;
	debugBids["moving stack: ", Column@movStack];

	If[!fileCheck,
		(*-----*)AddToLog[{"Skipping merging since the moving files could not be found"}, 3];
		Return[]];

	(*leave out the contrasts that do not exist for all stacks*)
	processAll = Select[merge["Process"], AllTrue[BuildBidsNameFromConfig[{fol, parts}, datType, #], NiiFileExistQ]&];
	processNot = Complement[merge["Process"], processAll];
	If[processNot =!= {},
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! Not merged, files missing:", StringRiffle[processNot, ", "], "!!!!!!!!!!!!!!!!!!!"}, 3]
	];
	If[processAll === {},
		(*-----*)AddToLog[{"Skipping merging since none of the process files could be found"}, 3];
		Return[]
	];

	(*process stack*)
	process = Select[processAll, !MemberQ[multDim, #] &];
	processMD = Select[processAll, MemberQ[multDim, #] &];
	length = Length @ process;
	processAll = Join[process, processMD];
	nSet = Length[processAll];
	processStacks = BuildBidsNameFromConfig[{fol, parts}, datType, #]& /@ processAll;
	debugBids["process stack: ", Column[Column/@processStacks]];

	(*start the merging, if check file has label done and version is recent skip*)
	(*-----*)AddToLog[{"Start joining ", nStack, "stacs for", nSet, "dataypes"}, 3];
	(*-----*)AddToLog[{"The types that will be merged are: "}, 3];
	(*-----*)AddToLog[{StringJoin@Riffle[processAll,", "]}, 4];

	(*the check files of the input stacks*)
	inputs = BidsStackChecks[outFile, DirectoryName[First@movStack]];
	debugBids["input checks: ", Column@inputs];
	If[!BidsInputsUsable[outFile, inputs, datType], Return[]];
	If[BidsDoneQ[outFile, "done", verCheck, inputs],
		(*-----*)AddToLog[{"Processing already done."}, 3];
		Return[]];

	(*------------------ figure out settings ------------------*)

	(*get the settings for the merging*) 
	overT = ConfigLookup[datType, "Merging", "Overlap"];
	pad = ConfigLookup[datType, "Merging", "Padding"];
	motion = ConfigLookup[datType, "Merging", "Motion"];
	reverse = ConfigLookup[datType, "Merging", "Reverse"];
	split = ConfigLookup[datType, "Merging", "SplitRegistration"];

	(*SplitRegistration is True, False or the number of top stacks kept whole*)
	If[!(BooleanQ[split] || (IntegerQ[split] && split > 0)),
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! WARNING - SplitRegistration must be true, false or a positive integer, the value", split, "is taken as true !!!!!!!!!!!!!!!!!!!"}, 4];
		split = True
	];

	If[pad > 0, 
		(*-----*)AddToLog[{"Padding overlap with: ", pad}, 5]];

	{overT, overM} = If[IntegerQ[overT], {overT, overT}, overT];

	(*------------------ stack order and overlap from the scanner position ------------------*)

	(*the target is a contrast of the moving dataset when the stack names only differ in the contrast, a merged target of another dataset keeps the config*)
	sameData = Length[tarStack] === nStack &&
		StringDelete[tarStack, "_" <> Last[merge["Target"]] <> ".nii" ~~ EndOfString] === StringDelete[movStack, "_" <> merge["Moving"] <> ".nii" ~~ EndOfString];
	geoM = BidsStackOrder[movStack];
	geoT = Which[
		sameData, geoM,
		NiiFileExistQ[tarFile], <||>,
		True, BidsStackOrder[tarStack]
	];
	debugBids["stack geometry: ", {geoM, geoT}];

	(*stacks with a gap can not be merged*)
	If[KeyExistsQ[geoM, "Error"] || KeyExistsQ[geoT, "Error"],
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING -", Lookup[geoM, "Error", geoT["Error"]], "!!!!!!!!!!!!!!!!!!!"}, 4];
		MakeCheckFile[outFile, Sort@Join[{"Check" -> "error"}, Normal@datType]];
		Return[]
	];

	(*scanner position of the target*)
	affTar = Which[
		NiiFileExistQ[tarFile] && !sameData, BidsAffine[tarFile],
		KeyExistsQ[geoT, "Affine"], geoT["Affine"],
		True, None
	];

	(*with a scanner position in only the moving or only the target data the config is used*)
	If[KeyExistsQ[geoM, "Order"] =!= MatrixQ[affTar],
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! Only the", If[MatrixQ[affTar], "target", "moving"], "data has a scanner position, the config is used. Convert all data the same way. !!!!!!!!!!!!!!!!!!!"}, 4]
	];

	(*scanner position of the merged data, not with padding or without a position of the moving data*)
	affT = If[pad > 0 || !KeyExistsQ[geoM, "Order"], None, affTar];

	(*another contrast or dataset as target is cut per moving stack at the same scanner position*)
	world = !sameData && KeyExistsQ[geoM, "Order"] && MatrixQ[affT];

	(*the scanner position wins over the config, the config is kept when it differs*)
	geo = KeyExistsQ[geoM, "Order"] && (world || KeyExistsQ[geoT, "Order"] && Length[geoT["Order"]] === nStack);
	cfg = <|
		"Order" -> (BidsStackLabel /@ movStack),
		"Overlap" -> {overT, overM},
		"Reverse" -> reverse
	|>;
	If[geo,
		tarStack = If[KeyExistsQ[geoT, "Order"], tarStack[[geoT["Order"]]], tarStack];
		movStack = movStack[[geoM["Order"]]];
		processStacks = #[[geoM["Order"]]] & /@ processStacks;
		{overT, overM, reverse} = {Lookup[geoT, "Overlap", overT], geoM["Overlap"], True};

		(*the config means the same when its order and reverse give the same sequence and all overlaps match*)
		same = Or[
			nStack === 1,
			And[
				(geoM["Order"] === Range[nStack] && cfg["Reverse"]) || (geoM["Order"] === Reverse[Range[nStack]] && !cfg["Reverse"]),
				AllTrue[Flatten[{overT}], # === cfg[["Overlap", 1]] &],
				AllTrue[overM, # === cfg[["Overlap", 2]] &]
			]
		];
		(*-----*)AddToLog[{"Stacks from the scanner position:", geoM["Table"][[All, "Stack"]], "overlap", overM, If[sameData, "", {"target overlap", overT}]}, 4];
		If[!same,
			(*-----*)AddToLog[{"!!!!!!!!!!!!!!! The config differs, using the scanner position. Config order", cfg["Order"],
				"overlap", cfg["Overlap"], "reverse", cfg["Reverse"], "!!!!!!!!!!!!!!!!!!!"}, 4]
		];
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!!", #, "!!!!!!!!!!!!!!!!!!!"}, 4] & /@ DeleteDuplicates[Join[geoM["Warnings"], If[sameData, {}, Lookup[geoT, "Warnings", {}]]]];
		,
		noPos = Join[Lookup[geoM, "NoPosition", {}], Lookup[geoT, "NoPosition", {}]];
		(*-----*)AddToLog[{"Stacks from the config,", Which[
			NiiFileExistQ[tarFile] && !sameData, "the target is a merged file of another dataset",
			noPos =!= {}, {"no scanner position in the stacks", DeleteDuplicates[noPos]},
			True, "the target stacks do not match the moving stacks"
		]}, 4]
	];
	If[world,
		(*-----*)AddToLog[{"The target is cut per stack at the scanner position of the stack"}, 4]
	];
	If[pad > 0 && geo,
		(*-----*)AddToLog[{"No scanner position in the merged files with Padding"}, 4]
	];

	If[MatchQ[overT, 0 | {0 ..}],
		pad = 0;
		motion = False
	];

	(*registration settings*)
	metReg = Switch[datType["InFolder"], 
		"dix", "rigid", 
		"quant", {"rigid", "affine"}, 
		_, {"rigid","affine","bspline"}
	];

	settings = <|
		"MergeVersion" -> QMRITools`$InstalledVersion,
		"Merge Target" -> merge["Target"],
		"Merge Moving" -> merge["Moving"],
		"Merge Overlap" -> {overT, overM},
		"Merge Padding" -> pad,
		"Merge Motion" -> motion,
		"Merge Reverse" -> reverse,
		"Merge Split" -> split,
		"Merge Method" -> metReg,
		"Merge Source" -> If[geo, "Geometry", "Config"],
		If[geo, "MergeStacks" -> geoM["Table"], Nothing],
		If[geo && !same, "Merge Config" -> cfg, Nothing]
	|>;

	debugBids["overlap and split: ", {overT, pad, split}];

	(*------------------ Importing off all data after checks ------------------*)


	(*import the Target data, import merged target if it exists else merge it*)
	(*-----*)AddToLog[{"Importing and processing the target data"}, 4];

	(*if target is same as moving never load target from disk*)
	If[NiiFileExistQ[tarFile] && !sameData,
		{target, voxTar} = ImportNii[tarFile];
		(*-----*)AddToLog[{"Splitting the primary datatype that already existed"}, 4];
		,
		(*remake target*)
		target = BidsParallelMap[ImportNii, tarStack];
		(*stop when a stack could not be read*)
		If[MemberQ[target, $Failed],
			(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - import failed for:", Pick[tarStack, target, $Failed], "!!!!!!!!!!!!!!!!!!!"}, 4];
			MakeCheckFile[outFile, Sort@Join[{"Check" -> "error"}, Normal@datType]];
			Return[]
		];
		{target, vox} = Transpose[target];
		voxTar = BidsCommonVox[vox];
		odd = Max[Abs[# - voxTar]] >= 0.001 & /@ vox;
		(*stacks with another voxel size and the target position are rescaled to the voxel size of most stacks*)
		If[Or @@ odd,
			(*-----*)AddToLog[{"Target stacks", BidsStackLabel /@ Pick[tarStack, odd], "are rescaled to", voxTar, "mm"}, 4];
			target = BidsRescaleStacks[target, vox, voxTar];
			affT = If[MatrixQ[affT], GeometryRescale[affT, Norm /@ Transpose[affT[[1 ;; 3, 1 ;; 3]]], voxTar], affT]
		];
		debugBids["voxel size per stack: ", {vox, voxTar}];
		(* make data real valued*)
		target = If[RealValuedNumberQ[target[[1, 1, 1, 1]]], target, Abs[target]];

		(*-----*)AddToLog[{"Joining the primary datatype", If[motion,"with","without"], "motion correction"}, 4];
		(*one target stack is the full target*)
		target = If[Length[tarStack] =!= 1,
			JoinSets[target, overT, voxTar, ReverseSets->reverse, MotionCorrectSets->motion,
				NormalizeSets->True, NormalizeOverlap->True, MonitorCalc->False],
			First@target
		];
		debugBids["target dimensions: ", Dimensions@target];
	];

	(*the target per moving stack, a split that does not fit gives the last stack the remaining slices*)
	If[!world && nStack === 1, target = {target}];
	If[!world && nStack =!= 1,
		cover = Quiet[Check[
			target = SplitSets[target, If[geo, geoT["SlicesRescaled"], nStack], overT, ReverseSets->reverse, PadOverlap->pad];
			True, False, SplitSets::cover], SplitSets::cover];
		If[!cover,
			(*-----*)AddToLog[{"!!!!!!!!!!!!!!! WARNING - the target does not split evenly into", nStack, "stacks with overlap", overT, ", the last stack gets the remaining slices !!!!!!!!!!!!!!!!!!!"}, 4]];
	];

	(*target slices can not be split at all*)
	If[target === $Failed,
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - the target can not be split into", nStack, "stacks with overlap", overT, "!!!!!!!!!!!!!!!!!!!"}, 4];
		MakeCheckFile[outFile, Sort@Join[{"Check" -> "error"}, Normal@datType]];
		Return[]
	];
	debugBids["target dimensions: ", Dimensions/@target];

	(*import the Moving data, import the multi dimm separately*)
	(*-----*)AddToLog[{"Importing and processing the moving data"}, 4];

	(*import the 3D moving data *)
	moving = BidsParallelMap[ImportNii, Flatten[processStacks]];
	(*stop when a stack could not be read*)
	If[MemberQ[moving, $Failed],
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - import failed for:", Pick[Flatten[processStacks], moving, $Failed], "!!!!!!!!!!!!!!!!!!!"}, 4];
		MakeCheckFile[outFile, Sort@Join[{"Check" -> "error"}, Normal@datType]];
		Return[]
	];
	{moving, vox} = Transpose[Transpose /@ Partition[moving, nStack]];

	voxMov = First@vox; (*voxel size per stack*)

	(*multi dim data has to be flattened*)
	movingMD = If[processMD==={}, lengthMD=0; {},	
		movingMD = moving[[length+1;;]];
		lengthMD = Length /@ movingMD[[All, 1, 1]]; (*4th dimensions of the multi dims*)
		Flatten[movingMD, {1, 4}]
	];
	names = Flatten[{process, ConstantArray[#[[1]], #[[2]]] & /@ Thread[{processMD, lengthMD}]}];

	(*redefine moving - make data real valued to prevent errors*)
	moving = Join[moving[[;;length]], movingMD];
	moving = If[RealValuedNumberQ[N@#[[1,1,1,1]]], #, Abs[#]] &/@ moving;

	(*stacks with another voxel size are rescaled to the voxel size of most stacks*)
	voxC = BidsCommonVox[voxMov];
	odd = Max[Abs[# - voxC]] >= 0.001 & /@ voxMov;
	If[Or @@ odd,
		(*-----*)AddToLog[{"Moving stacks", BidsStackLabel /@ Pick[movStack, odd], "are rescaled to", voxC, "mm"}, 4];
		moving = BidsRescaleStacks[#, voxMov, voxC] & /@ moving;
		voxMov = ConstantArray[voxC, Length[voxMov]]
	];

	debugBids["moving dimensions: ", Dimensions/@{moving, moving[[;;length]], movingMD}];
	debugBids["number of sets: ", {length, lengthMD}];
	debugBids["names: ", names];

	(*figure out the scaling of each contrast*)
	posAll = Range[Length[names]];
	posNat = Flatten[Position[names, _?(MemberQ[native, #] &), {1}]];
	posScale = Complement[posAll, posNat];
	posBin = Flatten[Position[names, _?(MemberQ[binary, #] &), {1}]];
	posLin = Complement[posNat, posBin];
	(*overlap of binary types, half of the overlapping slices is dropped from each stack*)
	overDrop[over_] := {0, Ceiling[#/2], Floor[#/2]}& /@ If[IntegerQ[over], ConstantArray[over, nStack - 1], over];
	voxTarR = First@voxMov;
	voxF = If[MemberQ[native, names[[#]]], voxTarR, voxTar]&;

	(*scanner position of the merged types, native types on the target rescaled to their voxel size*)
	affN = If[MatrixQ[affT], GeometryRescale[affT, voxTar, voxTarR], None];
	affF = If[MemberQ[native, names[[#]]], affN, affT]&;

	(*cut the full target per moving stack at its scanner position*)
	If[world,
		(*the native grid is the full target rescaled, the voxel size of the resized grid gives its position*)
		tarR = RescaleData[target, {voxTar, voxTarR}];
		voxTarR = voxTar Dimensions[target]/Dimensions[tarR];
		affN = GeometryRescale[affT, voxTar, voxTarR];
		{nzT, nzN} = Length /@ {target, tarR};

		(*target slices of each moving stack on both grids*)
		pcT = BidsTargetPieces[affT, nzT, geoM["Affines"], geoM["Slices"]];
		pcN = BidsTargetPieces[affN, nzN, geoM["Affines"], geoM["Slices"]];
		If[KeyExistsQ[pcT, "Error"] || KeyExistsQ[pcN, "Error"],
			(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING -", Lookup[pcT, "Error", pcN["Error"]], "!!!!!!!!!!!!!!!!!!!"}, 4];
			MakeCheckFile[outFile, Sort@Join[{"Check" -> "error"}, Normal@datType]];
			Return[]
		];
		(*-----*)AddToLog[{"Target slices per stack:", Thread[geoM["Table"][[All, "Stack"]] -> pcT["Ranges"]]}, 4];
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!!", #, "!!!!!!!!!!!!!!!!!!!"}, 4] & /@ DeleteDuplicates[Join[pcT["Warnings"], pcN["Warnings"]]];
		settings["Merge Pieces"] = Table[<|
			"Stack" -> geoM["Table"][[i, "Stack"]],
			"Target slices" -> pcT["Ranges"][[i]],
			"Native slices" -> pcN["Ranges"][[i]]
		|>, {i, nStack}];

		(*the target pieces*)
		target = target[[#[[1]] ;; #[[2]]]] & /@ pcT["Ranges"];
		tarR = tarR[[#[[1]] ;; #[[2]]]] & /@ pcN["Ranges"];
	];

	debugBids["moving before registr: ", Column[Dimensions /@ # & /@ moving]];
	debugBids["positions: ", {posScale, posLin, posBin}];

	(*import the json information*)
	json = (files=#; MergeJSON[ImportJSON[ConvertExtension[#, ".json"]]&/@files]) &/@ processStacks;
	debugBids["json dimensions: ", Dimensions@json];

	(*------------------ performing registration to target for all contrasts ------------------*)

	(*perform motion correction after target merging*)
	(*a target of the same dataset needs no registration, unless the stacks are motion corrected*)
	debugBids["go into registration: ", {motion, sameData, !(!motion && sameData)}];

	If[!(!motion && sameData), 
		(*-----*)AddToLog[{"Performing the registration for the all the datasets"}, 4];
		regTar = {Iterations -> 300, BsplineSpacing -> 20 voxTar, InterpolationOrderReg -> 1, NumberSamples -> 20000,
			MethodReg -> metReg, HistogramBins -> 128};
		regMov = {Iterations -> 300, BsplineSpacing -> 30 voxTar, InterpolationOrderReg -> 1, NumberSamples -> 20000,
			MethodReg -> metReg, BsplineDirections -> {1, 1, 0}, HistogramBins -> 128};
		settings = Join[settings, <|"Merge Registration" -> <|"MovingToTarget" -> OptionsToJSON[regTar], "TargetToStacks" -> OptionsToJSON[regMov]|>|>];
		im = First@FirstPosition[names, merge["Moving"]];
		debugBids["location moving contrast: ", im];

		(*the top stack and the number of top stacks registered whole*)
		top = If[reverse, nStack, 1];
		(*with a scanner position the whole stacks start at the superior end*)
		sup = If[geo && geoM["Affine"][[3, 1]] < 0, 1, top];
		nWhole = Which[split === False, nStack, IntegerQ[split], split, True, 1];

		(*the data of each stack, the top stack of the same dataset is the reference and is not registered*)
		stacks = Table[
			whole = Abs[i - sup] < nWhole;
			{i, moving[[All, i]], target[[i]], If[world, tarR[[i]], None], voxMov[[i]], whole}
		, {i, DeleteCases[Range[nStack], If[sameData, top, None]]}];

		(*-----*)AddToLog[{"Stacks: ", stacks[[All, 1]]}, 5];
		With[{voxs = {voxTar, voxTarR}, sets = {im, posScale, posLin, posBin}, padding = pad, regs = {regTar, regMov}},
			align = #[[1]] -> BidsAlignStack[Rest[#], voxs, sets, padding, regs]&
		];

		(*register the stacks in parallel*)
		stacks = BidsParallelMap[align, stacks];
		moving = Table[Lookup[stacks, i, moving[[All, i]]], {i, 1, nStack}];

		(*extract all parameters after registration*)
		debugBids["after dimensions before transpose: ", Dimensions/@moving];
		moving = Transpose[moving];
	];(*close motion moving*)

	(*------------------ actually join the data and reorder for multi dim ------------------*)

	debugBids["after dimensions: ", Dimensions@moving];
	debugBids["after registration: ", Column[Dimensions /@ # & /@ moving]];

	(*join the moving types*)
	(*-----*)AddToLog[{"Joining the data"}, 4];
	moving = Which[
		(*join the pieces on the full target grid of each type*)
		world,
		Table[
			{pc, nz} = If[MemberQ[posNat, p], {pcN, nzN}, {pcT, nzT}];
			BidsJoinPieces[If[MemberQ[nonQuant, names[[p]]], Ramp[moving[[p]]], moving[[p]]], pc["Ranges"], nz,
				JoinSets[#1, If[MemberQ[posBin, p], overDrop[#2], #2], voxF[p],
					MonitorCalc->False, MotionCorrectSets->False,
					PadOverlap->0, ReverseSets->True,
					NormalizeSets->MemberQ[nonQuant, names[[p]]],
					NormalizeOverlap->MemberQ[nonQuant, names[[p]]]
				]&
			]
		, {p, posAll}],
		nStack===1,
		moving[[All, 1]],
		True,
		debugBids["joining: ", posAll];
		JoinSets[
			If[MemberQ[nonQuant, names[[#]]], Ramp[moving[[#]]], moving[[#]]], 
			Which[
				MemberQ[posBin, #], overDrop[overM],
				MemberQ[posNat, #], overM,
				True, overT
			], voxF[#], 
			MonitorCalc->False, MotionCorrectSets->False, 
			PadOverlap->pad, ReverseSets->reverse, 
			NormalizeSets->MemberQ[nonQuant, names[[#]]], 
			NormalizeOverlap->MemberQ[nonQuant, names[[#]]]
		]&/@posAll
	];

	debugBids["after merging: ", Column[Dimensions /@ moving]];		

	(*collect the multi dim data and unflatten them*)
	If[movingMD =!= {},
		movingMD = moving[[length+1;;]];
		movingMD = Transpose[movingMD[[#[[1]];;#[[2]]]]] & /@ (
			{1, 0} + # & /@ Partition[Prepend[Accumulate[lengthMD], 0], 2, 1]);
		moving = Join[moving[[1;;length]], movingMD];
	];

	(*stop when a merged type has no valid data*)
	failed = Pick[processAll, ArrayQ[#, _, NumberQ]& /@ moving, False];
	If[failed =!= {},
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - merging failed for:", failed, "!!!!!!!!!!!!!!!!!!!"}, 4];
		MakeCheckFile[outFile, Sort@Join[{"Check" -> "error"}, Normal@datType]];
		Return[]
	];

	(*------------------ exporting the data ------------------*)

	(*export the joined data with the merged json*)
	(*-----*)AddToLog["Exporting the calculated data to:", 4];
	(*-----*)AddToLog[outFile, 5];
	BidsExportNii@Table[
		debugBids["Exporting: ", {processAll[[setNr]], voxF[setNr]}];
		{outFile<>"_"<>processAll[[setNr]], moving[[setNr]], voxF[setNr], affF[setNr],
		MergeJSON[{KeyDrop[json[[setNr]], "Geometry"], JSONSafe@settings, BidsGeometry[affF[setNr], moving[[setNr]]]}]}
	, {setNr, nSet}];

	(*make the check file*)
	MakeCheckFile[outFile, Sort@Join[{"Check"->"done", "Inputs"->BidsCheckInputs[inputs], "NotMerged"->processNot}, Normal@datType]];

	(*compress the nii files if compression during ExportNii -> False*)
	If[!compress, CompressNiiFiles[DirectoryName[outFile]]];

	(*-----*)AddToLog["Finished merging", 3, True];
]


(* ::Subsubsection::Closed:: *)
(*BidsAlignStack*)


BidsAlignStack[{mov_, tar_, tarN_, voxM_, whole_}, {voxT_, voxN_}, {im_, posScale_, posLin_, posBin_}, pad_, {regTar_, regMov_}] := Block[{
		mskm, mskt, native, targetR, msktR, func, reg, movp
	},
	(*make masks*)
	mskm = DilateMask[Mask[NormalizeData[mov[[im]]], 5], 5];
	mskt = DilateMask[Mask[NormalizeData[tar], 5], 5];

	(*make target in native space, only for the native types*)
	native = Join[posLin, posBin] =!= {};
	If[native,
		targetR = If[tarN === None, RescaleData[tar, {voxT, voxN}], tarN];
		msktR = DilateMask[Mask[NormalizeData[targetR], 5], 5]
	];

	(*move the target from anatomical to native space, whole or left and right separately*)
	func = If[whole, RegisterData, RegisterDataSplit];
	reg = ToPackedArray@N@func[
		{mov[[im]], mskm, voxM}, {tar, voxT},
		PrintTempDirectory -> False, Sequence @@ regTar];

	(*if padding enlarge the moving files*)
	movp = mov;
	If[pad > 0,
		reg = ArrayPad[reg, Ceiling@{{pad, pad}/2, 0, 0}];
		movp = ArrayPad[#, Ceiling@{{pad, pad}/2, 0, 0}]& /@ mov
	];
	movp = Transpose[movp];

	(*register back the target from native space to anatomy and transform the rest*)
	func = If[whole, RegisterDataTransform, RegisterDataTransformSplit];
	Flatten[(
		If[#[[1]]==={}, {},
			Transpose@ToPackedArray@N@Last@func[
				#[[2]], {reg, voxM}, {movp[[All, #[[1]]]], voxM},
				PrintTempDirectory -> False, DeleteTempDirectory -> True, TransformMethod -> #[[3]], Sequence @@ regMov
			]
		])& /@ {
			{posScale, {tar, mskt, voxT}, "Data"},
			{posLin, {targetR, msktR, voxN}, "Data"},
			{posBin, {targetR, msktR, voxN}, "Segmentation"}
		}
	, 1][[Ordering[Join[posScale, posLin, posBin]]]]
]


(* ::Subsection:: *)
(*5. MuscleBidsSegment*)


(* ::Subsubsection::Closed:: *)
(*MuscleBidsSegment*)


Options[MuscleBidsSegment] = {ProcessSubjects->All, VersionCheck->False, BidsDateCheck->True, BidsShowLog->False};

SyntaxInformation[MuscleBidsSegment] = {"ArgumentsPattern" -> {_, _., _., OptionsPattern[]}};

MuscleBidsSegment[folder_?StringQ, opts:OptionsPattern[]] := MuscleBidsSegment[folder, GetConfig[folder], opts];


MuscleBidsSegment[folder_?StringQ, config_?AssociationQ, opts:OptionsPattern[]] := Block[{dir, bidsDerivedFolder},
	debugBids["starting MuscleBidsSegment"]; 
	dir = Directory[]; SetDirectory[folder];
	(*derived folder for the inputs of old merged check files*)
	bidsDerivedFolder = ConfigLookup[config, "folders", "derivedData"];
	MuscleBidsSegment[
		ConfigLookup[config, "folders", "mergeData"],(*the input folder for the data, output is in same folder*)
		ConfigLookup[config, "folders", "mergeData"],
		config["datasets"],(*what data for segmentation*)
		opts];
	SetDirectory[dir];	
]


MuscleBidsSegment[datFol_?StringQ, outFol_?StringQ, datDis_?AssociationQ, opts:OptionsPattern[]] := BidsFolderLoop[datFol, outFol, datDis, Method->"MuscleBidsSegment", opts]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsSegmentI*)


(*file tag of each segmentation method, an unknown method gets its own name as tag*)
bidsSegTags = <|"Automatic" -> "auto", "MuscleMap" -> "musclemap", "Registration" -> "reg"|>;

BidsSegTag[met_] := Lookup[bidsSegTags, met, ToLowerCase[met]]


(*the segmentation methods of a dataset as strings, one method or a list*)
BidsSegMethods[datType_] := ToString /@ Flatten[{ConfigLookup[datType, "Segment", "Method"]}]


(*run one network segmentation method, gives {seg, json info}, seg is not numeric on failure*)
BidsSegmentRun["Automatic", {out_, vox_}, datType_] := Block[{segDim, location, segOpts, seg},
	segDim = ConfigLookup[datType, "Segment", "Dimensions"];
	If[!MemberQ[{"2D", "3D"}, segDim],
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! WARNING - Dimensions must be 2D or 3D, the value", segDim, "is taken as 3D !!!!!!!!!!!!!!!!!!!"}, 4];
		segDim = "3D"
	];
	location = ConfigLookup[datType, "Segment", "Location"];
	(*-----*)AddToLog[{"Segmenting location using dimensions: ", location, " - ", segDim}, 4];
	debugBids[{segDim, location, vox}];

	segOpts = {
		SegmentationDimension -> segDim,
		TargetDevice -> ConfigLookup[datType, "Segment", "Device"],
		MirrorInference -> ConfigLookup[datType, "Segment", "MirrorInference"]
	};
	seg = SegmentData[{out, vox}, location, Monitor -> False, Sequence @@ segOpts];
	{seg, <|
		"SegmentData" -> OptionsToJSON[segOpts],
		"SegmentationNetworks" -> JSONSafe@QMRITools`SegmentationTools`Private`SegmentationInfo[location, segDim]
	|>}
]

BidsSegmentRun["MuscleMap", {out_, vox_}, datType_] := Block[{env, segOpts, res},
	(*-----*)AddToLog[{"Segmenting with MuscleMap"}, 4];
	(*the environment that is used, so the json holds the real path*)
	env = ConfigLookup[datType, "Segment", "MuscleMapEnvironment"];
	If[env === Automatic, env = QMRITools`SegmentationTools`Private`FindMuscleMapEnv[] /. $Failed -> Automatic];
	segOpts = {TargetDevice -> ConfigLookup[datType, "Segment", "Device"], MuscleMapPythonEnvironment -> env};
	res = RunMuscleMap[{out, vox}, Sequence @@ segOpts];
	(*the MuscleMap json is merged in with prefixed keys, without its temporary file names*)
	If[res === $Failed, {$Failed, <||>},
		{First@res, Join[<|"RunMuscleMap" -> OptionsToJSON[segOpts]|>, KeyMap[
			"MuscleMap" <> StringJoin[Capitalize /@ StringSplit[#, "_"]]&,
			KeyDrop[Last@res, {"input_image", "output_image"}]
		]]}
	]
]


MuscleBidsSegmentI[{folIn_, folOut_}, {datType_, allType_}, verCheck_] := Block[{
		segType, checkFile, fol, segment, met, tag, res, info,
		parts, outFile, segFile, out, vox, seg, status,
		voxS, tar, mov, voxTar, voxMov, voxSeg, mask,
		procInfo, regOpts, srcFiles, inputs, aff
	},

	debugBids["Starting MuscleBidsSegmentI"];
	debugBids[datType];
	{fol, parts} = PartitionBidsFolderName[folIn];
	debugBids[folIn, folOut];
	debugBids[{fol, parts}];

	(*Check if segmentation is defined*)
	If[datType["Segment"] === Missing["KeyAbsent", "Segment"],	
		(*-----*)AddToLog[{"No Segmentations defined for this data"}, 3];
		debugBids["No segmentation defined"];
		Return[]
	];

	(*config settings and version that are added to every output json*)
	procInfo = JSONSafe@<|"SegmentSettings" -> Join[defaultConfig["Segment"], datType["Segment"]], "ProcessVersion" -> QMRITools`$InstalledVersion|>;

	(*Get the segmentation targets and its names*)
	segType = ConfigLookup[datType, "Segment", "Target"];
	debugBids[segType];
	If[ArrayDepth[segType]===1, segType = {segType}];

	(*the check files of the merged targets*)
	inputs = BidsCheckBase[BuildBidsNameFromConfig[{fol, parts}, {datType, allType}, #]]& /@ segType;
	debugBids["input checks: ", Column@inputs];

	(*each method has its own output and check file*)
	Do[
		tag = BidsSegTag[met];
		status = "done";

		(*Check if segmentation needs to be performed*)
		checkFile = ConvertExtension@BuildBidsNameFromConfig[{folOut, parts}, {datType, allType},
			{datType["Key"], "seg", tag, datType["Type"]}];
		debugBids[checkFile];
		If[!BidsInputsUsable[checkFile, inputs, datType], Continue[]];
		If[BidsDoneQ[checkFile, "done", verCheck, inputs],
			(*-----*)AddToLog[{"Segmentation already done for:", datType["Key"], "-", met}, 3];
			Continue[]
		];
		(*-----*)AddToLog[{"Segmentation method:", met}, 3];

		Which[
			(*unknown method*)
			!KeyExistsQ[bidsSegTags, met],
			(*-----*)AddToLog[{"!!!!! Unknown segmentation method:", met, "- use", StringRiffle[Keys@bidsSegTags, ", "], "- skipping"}, 4];
			status = "error",

			(*Register existing segmentation*)
			met === "Registration",
			segment = datType["Segment"];
			outFile = BuildBidsNameFromConfig[{folOut, parts}, {datType, allType},
				Join[{datType["Key"], "seg", tag}, segment["Target"]]];
			tar = BuildBidsNameFromConfig[{fol, parts}, {datType, allType}, segment["Target"]];
			mov = BuildBidsNameFromConfig[{fol, parts}, {datType, allType}, segment["Moving"]];
			seg = BuildBidsNameFromConfig[{fol, parts}, {datType, allType}, segment["Segmentation"]];
			srcFiles = FileNameTake[ConvertExtension[#, ".nii"]]& /@ <|"Target" -> tar, "Moving" -> mov, "Segmentation" -> seg|>;
			debugBids[Column[{outFile, seg, tar, mov}]];

			If[!AllTrue[{tar, mov, seg}, NiiFileExistQ],
				(*-----*)AddToLog[{"The registration files do not exist:", StringRiffle[Select[{tar, mov, seg}, !NiiFileExistQ[#]&], ", "]}, 4];
				status = "error"
				,
				(*Import and prepare the data, the segmentation gets the scanner position of the target*)
				{tar, voxTar, aff} = BidsImportNii[tar];
				tar = NormalizeData[Clip[tar, {0, Infinity}]];
				{mov, voxMov} = ImportNii[mov];
				mov = NormalizeData[Clip[mov, {0, Infinity}]];
				{seg, voxSeg} = ImportNii[seg];
				mask = Mask[NormalizeData[tar], 5, MaskSmoothing -> True, MaskDilation -> 5];
				voxS = ConfigLookup[datType, "Segment", "VoxSize"];
				If[voxS =!= Automatic,
					mov = RescaleData[mov, {voxMov, voxS}];
					voxMov = voxS;
				];
				debugBids[Column[Dimensions/@{seg, tar, mov}]];

				(*register the moving data to the target and transform the segmentation with it*)
				regOpts = {MethodReg -> {"rigid", "affine"}, NumberSamples -> 50000, HistogramBins -> 128, Resolutions -> 1, Iterations -> 200};
				seg = Last@RegisterDataTransform[{tar, mask, voxTar}, {mov, voxMov}, {seg, voxSeg}, Sequence @@ regOpts,
					PrintTempDirectory -> False, DeleteTempDirectory -> True, TransformMethod -> "Segmentation"];

				(*export the segmentation with a json of its sources and settings*)
				BidsExportNii[outFile, seg, voxTar, aff, MergeJSON[{procInfo, <|
					"SegmentationMethod" -> met, "SegmentationSource" -> srcFiles,
					"Registration" -> OptionsToJSON[regOpts], "VoxSize" -> voxMov
				|>, BidsGeometry[aff, seg]}]];
			],

			(*network segmentations, loop over the targets if more are specified*)
			True,
			Do[
				(*-----*)AddToLog[{"Performing segmentation for ", StringRiffle[segI, "_"]}, 3];

				(*get the correct filenames*)
				outFile = BuildBidsNameFromConfig[{folOut, parts}, {datType, allType},
					Join[{datType["Key"], "seg", tag}, segI]];
				segFile = BuildBidsNameFromConfig[{fol, parts}, {datType, allType}, segI];

				(*check if target file exists if so perform the segmentation*)
				If[!NiiFileExistQ[segFile],
					(*-----*)AddToLog[{"The segmentation file does not exist: ", segFile}, 4];
					status = "error"
					,
					{out, vox, aff} = BidsImportNii[segFile];
					{seg, info} = BidsSegmentRun[met, {out, vox}, datType];

					(*skip when the segmentation failed or has labels that are not numbers*)
					If[!ArrayQ[seg, _, NumericQ],
						(*-----*)AddToLog[{"!!!!! Segmentation failed for method", met, "on", StringRiffle[segI, "_"], "- skipping"}, 4];
						status = "error"
						,
						(*export the segmentation with a json of its source, settings and method*)
						BidsExportNii[outFile, seg, vox, aff, MergeJSON[{SourceJSON[segFile], procInfo, <|
							"SegmentationMethod" -> met, "SegmentationSource" -> FileNameTake[ConvertExtension[segFile, ".nii"]]
						|>, info}]];
					];
				];
			, {segI, segType}]
		];

		(*make the check file*)
		MakeCheckFile[checkFile, Sort@Join[{"Check" -> status, "Inputs" -> BidsCheckInputs[inputs]}, Normal@datType]];

		(*compress the nii files if compression during ExportNii -> False*)
		If[!compress, CompressNiiFiles[DirectoryName[checkFile]]];
	, {met, BidsSegMethods[datType]}];

	(*-----*)AddToLog["Finished the segmentation", 3, True];
]


(* ::Subsection:: *)
(*6. MuscleBidsTractography*)


(* ::Subsubsection::Closed:: *)
(*MuscleBidsTractography*)


Options[MuscleBidsTractography] = {ProcessSubjects->All, VersionCheck->False, BidsDateCheck->True, BidsTractographyMethod->"Full", BidsShowLog->False};

SyntaxInformation[MuscleBidsTractography] = {"ArgumentsPattern" -> {_, _., _., OptionsPattern[]}};

MuscleBidsTractography[folder_?StringQ, opts:OptionsPattern[]] := MuscleBidsTractography[folder, GetConfig[folder], opts];


MuscleBidsTractography[folder_?StringQ, config_?AssociationQ, opts:OptionsPattern[]] := Block[{dir, bidsDerivedFolder},
	debugBids["starting MuscleBidsTractography"];
	dir = Directory[]; SetDirectory[folder];
	(*derived folder for the inputs of old merged check files*)
	bidsDerivedFolder = ConfigLookup[config, "folders", "derivedData"];
	MuscleBidsTractography[
		ConfigLookup[config, "folders", "mergeData"],(*the input folder for the data, output is in same folder*)
		ConfigLookup[config, "folders", "mergeData"],
		config["datasets"],(*what data for tractography*)
		opts];
	SetDirectory[dir];	
]


MuscleBidsTractography[datFol_?StringQ, outFol_?StringQ, datDis_?AssociationQ, opts:OptionsPattern[]] := BidsFolderLoop[datFol, outFol, datDis, Method->"MuscleBidsTractography", opts]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsTractographyI*)


MuscleBidsTractographyI[{folIn_, folOut_}, {datType_, allType_}, verCheck_, met_] := Block[{
		tracto, tractType, tractSeg, tractStopLab, tractStopVal, outFile,
		tractTypeLab, fol, parts, checkFile, seed, lenS, segBone, tractSegLab,
		datfile, stopFile, tens, vox, dim, stop, ang, step, tracts, seeds, len, seg, curv,
		segFile, muscles, muscLabs, bones, context, leng, dens, flip, per, 
		voxSeg, dims, harm, tensH, con, amp, trkFileF, tensAff, segAff,
		procInfo, trackOpts, harmOpts, tsegOpts, trackInfo, harmInfo, tsegInfo, inputs
	},

	debugBids["Starting MuscleBidsTractographyI"];
	debugBids[datType];
	{fol, parts} = PartitionBidsFolderName[folIn];
	debugBids[{folIn, folOut}];
	debugBids[{fol, parts}];

	(* Extract tractography settings*)
	tracto = datType["Tractography"]; 
	If[tracto===Missing["KeyAbsent", "Tractography"],
		(*-----*)AddToLog[{"No tractography defined for this data"}, 3];
		Return[];
	];

	(*config settings and version that are added to every output json*)
	procInfo = JSONSafe@<|"TractographySettings" -> Join[defaultConfig["Tractography"], tracto], "ProcessVersion" -> QMRITools`$InstalledVersion|>;

	(* Extract tractography settings*)
	{flip, per} = ConfigLookup[datType, "Tractography", "FlipPermute"];
	len = ConfigLookup[datType, "Tractography", "TractLength"];
	ang = ConfigLookup[datType, "Tractography", "TractAngle"];
	step = ConfigLookup[datType, "Tractography", "TractStep"];
	seed = ConfigLookup[datType, "Tractography", "TractSeed"];
	lenS = ConfigLookup[datType, "Tractography", "SegmentLength"];
	harm = ConfigLookup[datType, "Tractography", "HarmonicDenoise"];
	(*highest muscle label, a number, a word or both as for the analysis labels*)
	segBone = BidsAnalysisLabels[ConfigLookup[datType, "Tractography", "BoneLabel"]];
	If[! ListQ[segBone] || ! IntegerQ[First[segBone]],
		(*-----*)AddToLog[{"!!!!!!!!!!!!!!! SKIPPING - BoneLabel must be a number, a word of", Keys[bidsLabelRange], "or both !!!!!!!!!!!!!!!!!!!"}, 3];
		Return[]
	];
	segBone = First[segBone];

	(*tract files and nii*)
	tractType = tracto["Target"];
	tractTypeLab = StringRiffle[tractType, "_"];

	checkFile = outFile = ConvertExtension@BuildBidsNameFromConfig[{folOut, parts}, 
		{datType, allType},	Join[tractType[[;;-2]], {"trk"}]];
	datfile = BuildBidsNameFromConfig[{folOut, parts}, {datType, allType}, tractType];

	(* stopping, ensure tractStopLab and tractStopVal are lists *)
	{tractStopLab, tractStopVal} = Transpose@tracto["Stopping"];
	If[ArrayDepth[tractStopLab]===1, tractStopLab = {tractStopLab}];
	If[ArrayDepth[tractStopVal]===1, tractStopVal = {tractStopVal}];
	stopFile = BuildBidsNameFromConfig[{folOut, parts}, {datType, allType}, #]& /@ tractStopLab;

	(*optional segmentation file*)
	tractSeg = tracto["Segmentation"];
	segFile = If[!ListQ[tractSeg], "No Seg File",
		tractSegLab = StringRiffle[tractSeg, "_"];
		BuildBidsNameFromConfig[{folOut, parts}, {datType, allType}, tractSeg]];

	(*the check files of the merged tensor and the segmentation*)
	inputs = Join[{BidsCheckBase[datfile]}, If[ListQ[tractSeg], {BidsCheckBase[BidsCheckBase[segFile]]}, {}]];
	debugBids["input checks: ", Column@inputs];
	If[!BidsInputsUsable[checkFile, inputs, datType], Return[]];

	(* If tractography and segmentation is already done, log the event *)
	debugBids[Column@{outFile, datfile, Column@stopFile, segFile}];
	If[BidsDoneQ[checkFile, "done", verCheck, inputs],
		(*-----*)AddToLog[{"Tractography and segmentation already done for:", tractTypeLab}, 3];
		Return[]];

	(* Check if tractography needs to be performed *)
	Which[
		BidsDoneQ[checkFile, "track", verCheck, inputs],
		(* If tractography is already done, log the event *)
		(*-----*)AddToLog[{"Tractography already done for:", tractTypeLab}, 3];
		,
		!(met === "Full" || met==="Tractography"),
		(*-----*)AddToLog[{"Skipping tractography because of method:", met}, 3];
		,
		True,
		(* If tractography is not done, log the event and proceed with the processing*)
		(*-----*)AddToLog[{"Starting the whole volume tractography"}, 3, True];
		(*-----*)AddToLog[{"The type that will be tracted is: ", tractTypeLab}, 4];

		(* Check if the tensor file and stop files exist *)
		Which[
			!NiiFileExistQ[datfile],
			(*-----*)AddToLog[{"The tensor file does not exist", datfile}, 4];
			,
			!And@@(NiiFileExistQ/@stopFile),
			(*-----*)AddToLog[{"Not all stop files exist not exist", stopFile}, 4];
			,
			True,
			(* If all files exist, proceed with the tractography processing*)
			(*-----*)AddToLog[{"Importing the needed data"}, 4];
			{tens, vox, tensAff} = BidsImportNii[datfile];
			tens = Transpose@ToPackedArray@N@tens;
			dim = Rest@Dimensions@tens;

			(* Import stop files *)
			stop = (
				{stop, voxSeg} = ImportNii[#];
				debugBids["Voxel sizes: ", {voxSeg, vox , Dimensions@stop}];
				If[voxSeg===vox, stop, PadToDimensions[RescaleData[stop, {voxSeg, vox}], dim]]
			)& /@ stopFile;
			debugBids["Data dimensions: ", Dimensions/@Join[stop, {tens}]];
			stop = Transpose[{stop, tractStopVal}];
			

			(* Perform tractography, the settings are exported with the tracts *)
			(*-----*)AddToLog[{"Starting the whole volume tractography"}, 4];
			trackOpts = {
				InterpolationOrder -> ConfigLookup[datType, "Tractography", "TractInterpolation"], StepSize -> step,
				TractMethod -> ConfigLookup[datType, "Tractography", "TractMethod"],
				MaxSeedPoints -> If[seed<1, Scaled[seed], seed], FiberLengthRange -> len, FiberAngle -> ang
			};
			{tracts, seeds} = FiberTractography[tens, vox, stop, Sequence @@ trackOpts,
				TensorFlips -> flip, TensorPermutations -> per, TractMonitor -> False, Parallelization -> True
			];
			trackInfo = <|
				"TractSource" -> FileNameTake[ConvertExtension[datfile, ".nii"]],
				"StopFiles" -> (FileNameTake[ConvertExtension[#, ".nii"]]& /@ stopFile), "StopValues" -> tractStopVal,
				"Tractography" -> OptionsToJSON[Join[trackOpts, {TensorFlips -> flip, TensorPermutations -> per}]]
			|>;

			(* Export the tractography results *)
			(*-----*)AddToLog[{"Exporting the whole volume tractography"}, 4];
			ExportTracts[outFile<>".trk", tracts, vox, dim, seeds];
			Export[outFile<>".json", MergeJSON[{SourceJSON[datfile], procInfo, trackInfo}]];

			(*perform harmonic denoising if needed*)
			Which[
				!NiiFileExistQ[segFile] && harm,
				(*-----*)AddToLog[{"The segmentation file does not exist which is needed for harmonic denoise: ", segFile}, 4];
				,
				harm,
				(*-----*)AddToLog[{"Performing harmonic tensor denoising"}, 4];
				(* get the segmentation data *)			
				{seg, voxSeg} = ImportNii[segFile];
				seg = RescaleSegmentation[seg, {voxSeg, vox}];

				{muscles, muscLabs} = SelectSegmentations[seg, Range[segBone], False];
				harmOpts = {MaxIterations -> 250, GradientStepSize -> {2, 1}, RadialBasisKernel -> 12, TensorFlips -> flip, TensorPermutations -> per};
				{tensH, con, amp} = HarmonicDenoiseTensor[tens, seg, vox, muscLabs, Sequence @@ harmOpts, Monitor -> False, Parallelize -> True];

				(*-----*)AddToLog[{"Starting the whole volume tractography on harmonic de-noised data"}, 4];
				stop = {{Dilation[Normal@Total@Transpose@muscles, 1], {0.9, 1.1}}};
				{tracts, seeds} = FiberTractography[tensH, vox, stop, Sequence @@ trackOpts, TractMonitor -> False, Parallelization -> True];
				harmInfo = <|
					"TractSource" -> FileNameTake[ConvertExtension[datfile, ".nii"]], "SegmentationSource" -> FileNameTake[ConvertExtension[segFile, ".nii"]],
					"HarmonicDenoise" -> OptionsToJSON[harmOpts], "StopMask" -> "muscle segmentation dilated by 1 voxel, range {0.9, 1.1}",
					"Tractography" -> OptionsToJSON[trackOpts]
				|>;

				(* Export the tractography results with their settings *)
				(*-----*)AddToLog[{"Exporting the whole volume tractography"}, 4];
				context = Context[context];
				tensH = Transpose@tensH;
				BidsExportNii@Table[
					{outFile<>"_"<>outName, ToExpression[context<>outName], vox, tensAff, MergeJSON[{SourceJSON[datfile], procInfo, harmInfo}]}
				, {outName, {"con", "amp", "tensH"}}];
				ExportTracts[outFile<>"_har.trk", tracts, vox, dim, seeds];
				Export[outFile<>"_har.json", MergeJSON[{SourceJSON[datfile], procInfo, harmInfo}]];
			];

			MakeCheckFile[checkFile, Sort@Join[{"Check" -> "track", "Inputs" -> BidsCheckInputs[inputs]}, Normal@datType]];

			(*compress the nii files if compression during ExportNii -> False*)
			If[!compress, CompressNiiFiles[DirectoryName[outFile]]];

			(*-----*)AddToLog["Finished the tractography", 3, True];
		];
	];

	(* Check if segmentation needs to be performed *)
	trkFileF = If[harm, outFile<>"_har.trk", outFile<>".trk"];
	Which[
		BidsDoneQ[checkFile, "seg", verCheck, inputs],
		(* If segmentation or tractography is already done, log the event *)
		(*-----*)AddToLog[{"Segmentation of tractography already done for:", tractSegLab}, 3];
		,
		!(met === "Full" || met==="Segmentation"),
		(*-----*)AddToLog[{"Skipping tractography segmentation because of method:", met}, 3];
		,
		True,
		(* If segmentation or tractography is not done, log the event and proceed with the processing *)
		(*-----*)AddToLog[{"Starting the tractography segmentation"}, 3, True];
		(*-----*)AddToLog[{"The tractography will be segmented using: ", tractSegLab}, 4];

		Which[
			!NiiFileExistQ[segFile],
			(*-----*)AddToLog[{"The segmentation file does not exist: ", segFile}, 4];
			,
			!FileExistsQ[trkFileF],
			(*-----*)AddToLog[{"The tracts file does not exist: ", trkFileF}, 4];
			,
			True,

			(*-----*)AddToLog[{"Importing the needed data"}, 4];
			(*import trk file if needed, if processing was done in same run this is skipped*)
			If[Dimensions[tracts] === {}, {tracts, vox, dim, seeds} = ImportTracts[trkFileF]];
			(* get the segmentation data *)			
			{seg, voxSeg, segAff} = BidsImportNii[segFile];
			{muscles, muscLabs} = SelectSegmentations[seg, Range[segBone], False];
			bones = Unitize[SelectSegmentations[seg, Range[segBone + 1, segBone + 33]]];
			dims = Dimensions@seg;

			debugBids[{{dims,voxSeg, dims voxSeg}, {dim, vox, dim vox}}];

			(*-----*)AddToLog[{"Segmenting the tracts"}, 4];
			(*perform fitting and segmentations of the tracts, the settings are exported with the maps*)
			tsegOpts = {FiberLengthRange -> lenS, FitTractSegments -> True};
			tracts = SegmentTracts[tracts, muscles, voxSeg, dims, Sequence @@ tsegOpts];
			tsegInfo = <|
				"TractSource" -> FileNameTake[trkFileF], "SegmentationSource" -> FileNameTake[ConvertExtension[segFile, ".nii"]],
				"BoneLabel" -> segBone, "SegmentTracts" -> OptionsToJSON[tsegOpts]
			|>;

			(*-----*)AddToLog[{"Analyzing the tracts"}, 4];
			(*Calculate tract parameters*)
			seed = SeedDensityMap[seeds, voxSeg, dims];
			dens = TractDensityMap[tracts, voxSeg, dims];
			leng = TractLengthMap[tracts, voxSeg, dims];
			ang = TractAngleMap[tracts, voxSeg, dims];
			curv = TractCurvatureMap[tracts, voxSeg, dims];

			(*-----*)AddToLog[{"Exporting the results and maps"}, 4];
			(*export stuff*)
			context = Context[context];
			BidsExportNii@Table[
				{outFile<>"_"<>outName, ToExpression[context<>outName], voxSeg, segAff, MergeJSON[{SourceJSON[segFile], procInfo, tsegInfo}]}
			, {outName, {"dens", "leng", "ang", "seed", "curv"}}];
			ExportTracts[outFile<>"_seg.trk", tracts, voxSeg, dims, seeds];
			Export[outFile<>"_seg.json", MergeJSON[{SourceJSON[segFile], procInfo, tsegInfo}]];

			(*export plot scene*)
			(*-----*)AddToLog[{"Exporting the scene"}, 4];
			Export[outFile<>"_plot.wxf",
				PlotSegmentedTracts[tracts, muscles, bones, dims, voxSeg, 
					OutputForm -> "All", Method -> "tube", MaxTracts -> 10000]
			];

			MakeCheckFile[checkFile, Sort@Join[{"Check"->"seg", "Inputs" -> BidsCheckInputs[inputs]}, Normal@datType]];

			(*compress the nii files if compression during ExportNii -> False*)
			If[!compress, CompressNiiFiles[DirectoryName[outFile]]];

			(*-----*)AddToLog["Finished the tractography segmentation", 3, True];
		];
	];

	If[CheckFile[checkFile, "seg", verCheck],
		MakeCheckFile[checkFile, Sort@Join[{"Check"->"done", "Inputs" -> BidsCheckInputs[inputs]}, Normal@datType]];

		(*compress the nii files if compression during ExportNii -> False*)
		If[!compress, CompressNiiFiles[DirectoryName[outFile]]];
	];
]


(* ::Subsection:: *)
(*7. MuscleBidsAnalysis*)


(* ::Subsubsection::Closed:: *)
(*MuscleBidsAnalysis*)


Options[MuscleBidsAnalysis] = {ProcessSubjects->All, VersionCheck->False, BidsDateCheck->True, BidsOutputImages->"All", BidsShowLog->False};

SyntaxInformation[MuscleBidsAnalysis] = {"ArgumentsPattern" -> {_, _., _., OptionsPattern[]}};

MuscleBidsAnalysis[folder_?StringQ, opts:OptionsPattern[]] := MuscleBidsAnalysis[folder, GetConfig[folder], opts];


MuscleBidsAnalysis[folder_?StringQ, config_?AssociationQ, opts:OptionsPattern[]] := Block[{dir, bidsDerivedFolder, ana, classes, keyed},
	debugBids["starting MuscleBidsAnalysis"];
	dir = Directory[]; SetDirectory[folder];
	(*derived folder for the inputs of old merged check files*)
	bidsDerivedFolder = ConfigLookup[config, "folders", "derivedData"];

	(*the dataset classes give the key entity of the input files of a multiple analysis*)
	classes = Lookup[#, "Class", "Volume"]& /@ Lookup[config, "datasets", <||>];
	(*the merged names carry the dataset key only when two datasets share Type and Suffix*)
	keyed = !DuplicateFreeQ[{Lookup[#, "Type"], Lookup[#, "Suffix", ""]}& /@ Values[Lookup[config, "datasets", <||>]]];
	ana = config["analysis"];
	ana = If[KeyExistsQ[ana, "Analysis"], ana, Association[#, "DataClass" -> classes, "KeyedInput" -> keyed]& /@ ana];

	MuscleBidsAnalysis[
		ConfigLookup[config, "folders", "mergeData"],(*the input folder for the data*)
		ConfigLookup[config, "folders", "analysis"],(*the output folder for analysis*)
		ana,(*what data for analysis*)
		opts];
	SetDirectory[dir];	
]


MuscleBidsAnalysis[datFol_?StringQ, anFol_?StringQ, datDis_?AssociationQ, opts:OptionsPattern[]] := Block[{data, name},
	(*loop over all folders*)
	BidsFolderLoop[datFol, anFol, datDis, Method->"MuscleBidsAnalysis", opts];

	(*processing for joining all generated datafiles*)
	data = Join @@ (Import /@ Select[FileNames["*.wxf", anFol, Infinity], 
		First[StringSplit[FileBaseName[#], "_"]] =!= "All" &]);
	name = FileNameJoin[{anFol, "All_"<>DateName[]}];

	(*export to summary data file*)
	Export[name <> ".xlsx", data];
	Export[name <> ".wxf", data];
]


(* ::Subsubsection::Closed:: *)
(*MuscleBidsAnalysisI*)


bidsLabelRange = <|"Body" -> 799, "Legs" -> 90, "Shoulder" -> 30, "Arm" -> 12|>;

BidsAnalysisLabels[lab_] := Block[{items, nr, wh},
	(*the labels setting is a number, a word or both, in any order*)
	items = Flatten[{lab}];
	nr = Cases[items, _Integer];
	wh = Cases[items, _String];
	If[items === {} || Length[nr] > 1 || Length[wh] > 1 || Length[nr] + Length[wh] =!= Length[items],
		Return[$Failed, Block]
	];
	(*the word defaults to Body, the number to the range of the word or to all labels*)
	wh = If[wh === {}, "Body", First[wh]];
	{If[nr === {}, Lookup[bidsLabelRange, wh, Automatic], First[nr]], wh}
]


BidsLabelIndex[lab_, labs_] := Block[{sp, pos},
	(*flat positions and values of all labelled voxels*)
	sp = SparseArray[Round@Flatten[lab]];
	pos = Flatten[sp["ExplicitPositions"]];
	(*voxel positions per label, empty for the labels that are not present*)
	pos[[#]] & /@ Lookup[PositionIndex[sp["ExplicitValues"]], labs, {}]
]


BidsMaskSeg[lab_, labs_, erosion_, trMask_, filtMask_] := Block[{im, labE, labF},
	(*erode the labels, a voxel is kept when all its neighbours have the same label*)
	labE = If[erosion,
		im = Image3D[lab, "Bit16"];
		lab (1 - Unitize[ImageData[MaxFilter[im, 1], "Bit16"] - ImageData[MinFilter[im, 1], "Bit16"]]),
		lab
	];
	(*the filtered labels, not eroded*)
	labF = lab filtMask;
	(*voxel positions per label of all, masks, masks restricted to the tract density, filtered and filtered restricted to the tract density*)
	BidsLabelIndex[#, labs] & /@ {lab, labE, labE trMask, labF, labF trMask}
]


BidsLabelSize[ind_, dim_, vox_] := Block[{nxy},
	(*voxels per slice*)
	nxy = Times @@ dim[[2;;]];
	{
		(*volume in cm^3*)
		N[(Times @@ vox) / 1000] (Length /@ ind),
		(*maximal cross section over the slices in cm^2*)
		N[(Times @@ vox[[2;;]]) / 100] (Max[0, Values@Counts[Quotient[# - 1, nxy]]] & /@ ind)
	}
]


(*mask statistics per label, with weights the tract density weighted statistics*)
BidsMaskStats[data_, ind_, wt_, mean_] := Block[{dat, w, val, wl, sel},
	dat = N@Flatten[data];
	w = If[wt === 1, 1, Flatten[wt]];
	Table[
		(*values and weights of the label voxels*)
		val = dat[[i]];
		wl = If[wt === 1, ConstantArray[1, Length[val]], w[[i]]];
		(*voxels without weight are excluded, zeros are only kept for the mean types*)
		sel = Unitize[wl] If[mean, 1, Unitize[val]];
		If[Total[sel] < 2,
			{Missing[], Missing[]},
			val = Pick[val, sel, 1];
			val = If[wt === 1, val, WeightedData[val, Pick[wl, sel, 1]]];
			If[mean, {Mean[val], StandardDeviation[val]}, {Median[val], InterquartileRange[val]}]
		]
	, {i, ind}]
]


(*a failed import throws, the analysis step then stops instead of using the data of the previous file*)
BidsAnalysisImport[file_?StringQ] := First@BidsAnalysisImport[{file}]

BidsAnalysisImport[files:{___?StringQ}] := Block[{maps, failed},
	maps = BidsParallelMap[ImportNii, files];
	(*stop at the first file that could not be read*)
	failed = Pick[files, maps, $Failed];
	If[failed =!= {}, Throw[First[failed], "BidsImport"]];
	maps
]

BidsImportFailed[check_, datDis_, file_] := (
	(*-----*)AddToLog[{"Import failed for:", file, ". Nothing is written for this step, the error check file makes it run again."}, 3, True];
	MakeCheckFile[check, Sort@Join[{"Check" -> "error"}, Normal@datDis]]
)


BidsImportSeg[file_, musNr_, dim_] := Block[{seg},
	(*import the segmentation*)
	seg = First@BidsAnalysisImport[file];
	seg = If[ArrayDepth[seg] === 4, seg[[All, 1]], seg];
	(*grid has to be the same as the default segmentation*)
	If[Dimensions[seg] =!= dim, Return[$Failed, Block]];
	(*only the labels of the default segmentation*)
	seg = SelectSegmentations[seg, musNr];
	(*the label volume and the default labels this segmentation does not have*)
	{seg, Complement[musNr, GetSegmentationLabels[seg]]}
]


MuscleBidsAnalysisI[{folIn_, folOut_}, datDis_, verCheck_, imOut_] := Block[{
		maskErosion, tractWeighting, anaSeg, fol, parts, segFile, fileName, partsO, fileNameO, checkFileX, checkFileI,
		n, what, seg, vox, vol, musNr, musName, sideName, sideNr, dataLabs, anaType, densLab, str,
		densFile, trType, trMask, ind, datfile, data, scale, tract, outFile, meanType, hasKey, keyIn,
		quantIm, segIm, tractIm, imRef, ref, crp, refC, size, pos, slices, make3DImage,
		quantJobs, failed, type, imFile, voxi, segPl, imTrk, trkfile, reffile,
		maps, lab, label, filt, filtMask, cross, volF, crossF, typeSuf,
		whatName, whatNr, labAll, labCfg, nMax, typeSeg, segFileO, segMiss, segO, segDim, segKey, sg, sgT, sgF,
		filtInfo, trInfo, anaFiles, anaMiss, src, trW, sgTF, wt, inputs
	},

	debugBids["Starting MuscleBidsAnalysisI"];
	debugBids[{folIn, folOut}];

	(*Options*)
	maskErosion = ConfigLookup[datDis, "Analysis", "MaskErosion"];
	tractWeighting = ConfigLookup[datDis, "Analysis", "TractWeighting"];

	(*----------- make the xls files -------------*)

	(*get the segmentation settings*)

	debugBids[datDis];

	hasKey = !(datDis["Key"]==="Default");
	(*input lists start with the dataset key only when the merged names carry it*)
	keyIn = hasKey && Lookup[datDis, "KeyedInput", True];
	{fol, parts} = PartitionBidsFolderName[folIn];
	typeSuf = BidsKeyName[datDis["Analysis", "Class"]];
	
	partsO = If[hasKey, Join[<|typeSuf -> StringStrip@datDis["Key"]|>, parts], parts];
	debugBids[{parts, partsO, hasKey, typeSuf}];

	If[hasKey,
		(*-----*)AddToLog[{"Multiple analysis - starting:", datDis["Key"]}, 2, True];
	];

	(*file name functions, the input key entity follows the class of its dataset*)
	fileName = If[keyIn,
		GenerateBidsFileName[fol, <|parts,
			BidsKeyName[Lookup[Lookup[datDis, "DataClass", <||>], #[[1]], datDis["Analysis", "Class"]]] -> StringStrip@#[[1]],
			"type" -> StringStrip@#[[2]], "suf" -> #[[3;;]]|>]&,
		GenerateBidsFileName[fol, <|parts, "type" -> First[#], "suf" -> Rest[#]|>]&
	];
	fileNameO = FileNameJoin[{GenerateBidsFolderName[folOut, #], GenerateBidsName[#]}]&;

	(*checkfiles image and xls*)
	partsO["suf"] = {"xls"}; 
	checkFileX = fileNameO[partsO];
	partsO["suf"] = {"img"};
	checkFileI = fileNameO[partsO];

	(*the check files of all merged, segmentation and tractography data*)
	inputs = StringDrop[#, -11]& /@ FileNames["*_check.json", folIn, Infinity];
	debugBids["input checks: ", Column@inputs];
	If[!BidsInputsUsable[checkFileX, inputs, datDis, False], Return[Null, Block]];

	anaSeg = datDis["Segmentation", "Type"];
	(*the labels setting is a number, a word or both, anything else is a config error*)
	labCfg = BidsAnalysisLabels[datDis["Segmentation", "Labels"]];
	If[labCfg === $Failed,
		(*-----*)AddToLog[{"Segmentation Labels in the analysis config should be a number, a word or both, for example 799, \"Body\" or [799, \"Body\"], it is:", 
			ToString[datDis["Segmentation", "Labels"], InputForm], ". Skipping the analysis."}, 3, True];
		MakeCheckFile[checkFileX, Sort@Join[{"Check" -> "error"}, Normal@datDis]];
		Return[Null, Block]
	];
	{n, what} = labCfg;
	debugBids[{anaSeg, n, what}];
	(*-----*)AddToLog[{"Segmentation file used for analysis is:", StringRiffle[StringStrip/@anaSeg, "_"]}, 3];

	(*Perform the segmentation analysis, what are the label names and volumes*)
	debugBids[{"Segmentation to xls analysis", parts}];
	segFile = fileName[anaSeg]<>".nii";

	Which[
		(*segmentation is already done*)
		BidsDoneQ[checkFileX, "done", verCheck, inputs],
		(*-----*)AddToLog[{"Skipping: the segmentation to xls analysis is already done "}, 4],

		(*no segmentation file exists*)
		!NiiFileExistQ[segFile],
		(*-----*)AddToLog[{"The segmentation file does not exist: ", segFile}, 4],

		(*segmentation file existes perform the analysis*)
		True,
		(*a failed import stops this step, no results are written*)
		Catch[
		(*-----*)AddToLog[{"Importing and processing the needed segmentation"}, 4];
		{seg, vox} = BidsAnalysisImport[segFile];
		seg = If[ArrayDepth[seg]===4, seg[[All, 1]], seg];
		segDim = Dimensions[seg];
		labAll = GetSegmentationLabels[seg];
		(*without a number all labels of the segmentation are used*)
		nMax = If[n === Automatic, Max[Append[labAll, 0]], n];
		(*the label volume with only the labels in range*)
		seg = SelectSegmentations[seg, Range[nMax]];
		musNr = GetSegmentationLabels[seg];

		(*no label in the range of the config, for example Legs labels 1-90 for a Body segmentation (101-910)*)
		If[musNr === {},
			(*-----*)AddToLog[{"No labels from 1 to", nMax, "found in the segmentation:",
				If[labAll === {}, "it is empty",
					"it has "<>ToString[Length[labAll]]<>" labels from "<>ToString[Min[labAll]]<>" to "<>ToString[Max[labAll]]
				]<>". Check Segmentation Labels in the analysis config and the Segment Location. Skipping the analysis."}, 3, True];
			MakeCheckFile[checkFileX, Sort@Join[{"Check" -> "error"}, Normal@datDis]];
			Return[Null, Block]
		];

		debugBids["Type segmentations"];
		(*segmentations that replace the default for some data types*)
		typeSeg = Lookup[datDis["Segmentation"], "TypeSegmentation", <||>];
		segFileO = fileName[#] <> ".nii" & /@ typeSeg;
		segMiss = Select[segFileO, !NiiFileExistQ[#] &];
		If[segMiss =!= <||>,
			(*-----*)AddToLog[{"The TypeSegmentation files do not exist:", StringRiffle[Values[segMiss], ", "], ". Skipping the analysis."}, 3, True];
			MakeCheckFile[checkFileX, Sort@Join[{"Check" -> "error"}, Normal@datDis]];
			Return[Null, Block]
		];
		(*-----*)AddToLog[{"Importing the TypeSegmentation files"}, 4];
		segO = BidsImportSeg[#, musNr, segDim] & /@ segFileO;
		If[MemberQ[segO, $Failed],
			(*-----*)AddToLog[{"The TypeSegmentation files for", StringRiffle[Keys@Select[segO, # === $Failed &], ", "], "do not have the grid of the default segmentation", ToString[segDim], ". Skipping the analysis."}, 3, True];
			MakeCheckFile[checkFileX, Sort@Join[{"Check" -> "error"}, Normal@datDis]];
			Return[Null, Block]
		];
		KeyValueMap[
			If[#2[[2]] =!= {},
				(*-----*)AddToLog[{"The segmentation for", #1, "does not have the labels", StringRiffle[ToString /@ #2[[2]], ", "], ", the values will be missing."}, 3, True]
			]&
		, segO];

		debugBids["Use Filter"];
		filt = ConfigLookup[datDis, "Analysis", "UseFilter"];
		If[filt =!= "None",
			(*-----*)AddToLog[{"Using filtering for parameter calculation"}, 4];
			{ran, filt} = filt;
			filtInfo = <|"File" -> FileNameTake[fileName[filt]<>".nii"], "Range" -> ran|>;
			{filt, vox} = BidsAnalysisImport[fileName[filt]<>".nii"];
			filtMask = Mask[filt, ran];
			filt = True;
			,
			filtMask = 1;
			filt = False;
			filtInfo = "None";
		];

		(*get the labels for analysis, see if and which need to be done using tract based analysis*)
		debugBids["data analysis"];
		(*labels to be analysed*)
		anaType = datDis["Analysis", "Types"];
		anaType = Flatten[Thread /@ anaType, 1];
		(*-----*)AddToLog[{"Analsysis will be performed for:", StringRiffle[StringStrip/@#, "_"]&/@anaType}, 3];

		(*Figure out the tract analysis*)
		debugBids["tract mask"];
		If[KeyExistsQ[datDis["Analysis"], "TractBased"],
			densLab = {If[keyIn, StringStrip@datDis["Analysis", "TractBased"][[1,1]], Nothing], "dwi", "dti", "trk", "dens"};
			densFile = fileName[densLab]<>".nii";
			trType = Flatten[Thread /@ datDis["Analysis", "TractBased"], 1];
			trType = Select[trType, MemberQ[anaType, #] &];
			(*-----*)AddToLog[{"The types with tract weighting will be:", StringRiffle[StringStrip/@#, "_"]&/@trType}, 3];
			(*-----*)AddToLog[{"Import tract mask:", StringRiffle[densLab, "_"]}, 4];
			(*the mask is the voxels with tracts, the density is only used as weights*)
			trW = BidsAnalysisImport[densFile][[1]];
			trMask = Unitize@trW;
			trInfo = <|"File" -> FileNameTake[densFile], "Types" -> (StringRiffle[StringStrip /@ #, "_"] & /@ trType), "Weighting" -> tractWeighting|>;
			,
			(*-----*)AddToLog[{"No tract bases analysis given"}, 4];
			trMask = trW = 1;
			trInfo = "None";
		];

		(*the voxels of each label for all masks, eroded, filtered and restricted to the tracts*)
		debugBids["label masks"];
		(*-----*)AddToLog[{"Making the label masks"}, 4];
		ind = BidsMaskSeg[seg, musNr, maskErosion, trMask, filtMask];
		(*the same for the segmentations of the data types*)
		segO = BidsMaskSeg[#[[1]], musNr, maskErosion, trMask, filtMask] & /@ segO;

		debugBids["Volumes and cross"];
		(*-----*)AddToLog[{"Calculating the volume of the segmentation"}, 4];
		{vol, cross} = BidsLabelSize[ind[[1]], segDim, vox];
		If[filt,
			{volF, crossF} = BidsLabelSize[ind[[4]], segDim, vox]
		];

		debugBids["names and labels"];

		(*switch to the correct segmentation label*)
		Which[
			what === "Legs", 
				(*-----*)AddToLog[{"Using the Legs for muscle labeling"}, 4];
				whatName = GetAssetLocation["MuscleLegLabels"];
				whatNr = GetAssetLocation["MusclesLegAllLabels"],
			what === "Arm", 
				(*-----*)AddToLog[{"Using the Arms for muscle labeling"}, 4];
				whatName = GetAssetLocation["MuscleArmLabels"];
				whatNr = GetAssetLocation["MusclesAllLabels"],
			what === "Body", 
				(*-----*)AddToLog[{"Using the Body for muscle labeling"}, 4];
				whatName = GetAssetLocation["MuscleLabels"];
				whatNr = GetAssetLocation["MusclesAllLabels"],
			what === "Shoulder", 
				(*-----*)AddToLog[{"Using the Shoulder for muscle labeling"}, 4];
				whatName = GetAssetLocation["MuscleShoulderLabels"];
				whatNr = GetAssetLocation["MusclesAllLabels"],
			FileExistsQ[what], 
				(*-----*)AddToLog[{"Using custom file for muscle labeling"}, 4];
				whatName = what;
				whatNr = None,
			True, 
				(*-----*)AddToLog[{"Unknown Label type: ", what}, 4];
				whatName = whatNr = None
		];

		(*convert segmentation nr to names, sides and label numbers*)
		If[whatName =!= None,
			musName = MuscleLabelToName[musNr, whatName];
			{musName, sideName} = Transpose[(str = StringSplit[#, "_"];
				If[Last[str] == "Left" || Last[str] == "Right",
					{StringRiffle[Most@str, "_"], Last@str},
					{StringRiffle[str, "_"], "Both"}
				]) & /@ musName];
			sideNr = sideName /. Thread[{"Left", "Right", "Both"} -> {1, 2, 3}];
			,
			musName = ConstantArray["Unknown", Length[musNr]];
			sideName = ConstantArray["Unknown", Length[musNr]];
			sideNr = ConstantArray[0, Length[musNr]];
		];
		If[whatNr =!= None,
			musNr = MuscleNameToLabel[musName, whatNr];
		];

		(*summarize the data labels for export later*)
		dataLabs = Join[
			Thread[{"subject", "subjectID", "session", "sessionID"} -> Transpose@ConstantArray[{
				parts["sub"], ToExpression[Last@StringCases[parts["sub"], NumberString]],
				parts["ses"], ToExpression[Last@StringCases[parts["ses"], NumberString]]}, Length[musNr]
			]],
			If[hasKey, {"type" -> ConstantArray[datDis["Key"], Length[musNr]]}, {}],
			{
				"muscle" -> musName, "muscleID" -> musNr, "side" -> sideName, "sideID" -> sideNr, 
				"volume" -> vol, "cross" -> cross
			},
			If[filt, {"volume_F" -> volF, "cross_F" -> crossF}, {}]
		];

		(*perform the actual data analysis *)
		(*-----*)AddToLog[{"Starting the data analysis:"}, 3, True];

		(*loop over all datatypes and perform the mask analysis, the used files go in the analysis json*)
		anaFiles = anaMiss = {};
		(*import all data that exists*)
		maps = Select[fileName[#]<>".nii"& /@ anaType, NiiFileExistQ];
		maps = AssociationThread[maps, First /@ BidsAnalysisImport[maps]];
		data = Flatten[Table[
			datfile = fileName[datType]<>".nii";
			debugBids["data file: ",datfile];
			data = Lookup[maps, datfile, None];
			Which[
				(*data does not exist so skip*)
				data === None,
				(*-----*)AddToLog[{"The data does not exist: ", StringRiffle[datType, "_"]}, 4];
				AppendTo[anaMiss, StringRiffle[StringStrip /@ datType, "_"]];
				Nothing,

				(*data is not on the grid of the segmentation so skip*)
				Dimensions[data] =!= segDim,
				(*-----*)AddToLog[{"The data", StringRiffle[StringStrip /@ datType, "_"], "has dimensions", ToString[Dimensions[data]],
					"and not those of the segmentation", ToString[segDim]<>", it is skipped."}, 3, True];
				AppendTo[anaMiss, StringRiffle[StringStrip /@ datType, "_"]];
				Nothing,

				(*data exists so perform the analysis*)
				True,
				debugBids[datType];
				(*tract maps are -1 without tracts, set to 0 so they are excluded as all other data*)
				If[MemberQ[datType, "trk"], data = Ramp[data]];
				(*figure out how to handle this type *)
				tract = MemberQ[trType, datType];
				wt = If[tract && tractWeighting, trW, 1];
				scale = Switch[datType[[-2;;]], {"dix", "fatfr"} | {"dix", "gof"} | {"t2", "fatfr"}, 100, {"dix", "t2star"} | {"dix", "t2prime"}, 1000, _, 1];
				meanType = (datType[[-2;;]] === {"trk", "seed"} || datType[[-2;;]] === {"trk", "dens"});
				(*-----*)AddToLog[{"Processing file "<>If[tract, "with", "without"]<>" tract weighting:", StringRiffle[StringStrip@datType, "_"]}, 4];

				(*the label voxels of the segmentation of this data type or the default*)
				segKey = SelectFirst[Keys[segO], MemberQ[datType, #] &, None];
				{sg, sgT, sgF, sgTF} = Rest@If[segKey === None, ind, segO[segKey]];
				(*-----*)AddToLog[{"Segmentation used for", StringRiffle[StringStrip@datType, "_"], "is:",
					StringRiffle[StringStrip /@ If[segKey === None, anaSeg, typeSeg[segKey]], "_"]}, 4];
				src = SourceJSON[datfile];
				AppendTo[anaFiles, <|"Type" -> StringRiffle[StringStrip /@ datType, "_"], "File" -> FileNameTake[datfile],
					"Segmentation" -> StringRiffle[StringStrip /@ If[segKey === None, anaSeg, typeSeg[segKey]], "_"],
					"Statistic" -> If[meanType, "MeanSTD", "MedianIQR"], "Scale" -> scale, "TractMasked" -> tract, "TractWeighted" -> wt =!= 1,
					"ProcessVersion" -> Lookup[src, "ProcessVersion", "unknown"], "MergeVersion" -> Lookup[src, "MergeVersion", "unknown"]|>];

				(*mask based analysis*)
				label = StringRiffle[datType[[-2;;]], "_"];
				Join[
					Thread[{label, label<>"_IQR"} -> Transpose[BidsMaskStats[scale data, If[tract, sgT, sg], wt, meanType]]],
					If[filtMask===1, {},
						Thread[{label<>"_F", label<>"_F_IQR"} -> Transpose[BidsMaskStats[scale data, If[tract, sgTF, sgF], wt, meanType]]]
					]
				]

			]
		, {datType, anaType}], 1];
		Clear[maps];

		(*merge the data and export*)
		partsO["suf"] = {};
		outFile = fileNameO[partsO];
		debugBids[{"exporting", outFile}];
		(*-----*)AddToLog[{"Data will be exported to:", DirectoryName@outFile}, 3, True];
		data = Dataset[Association /@ Transpose[Thread[#] & /@ Join[dataLabs, data]]];
		(*the check file is only made when both files are exported*)
		(*one json with the settings and all files used for the analysis*)
		src = JSONSafe@<|"AnalysisVersion" -> QMRITools`$InstalledVersion, "Date" -> DateString["ISODateTime"], "BidsParts" -> partsO,
			"AnalysisSettings" -> Join[defaultConfig["Analysis"], datDis["Analysis"]],
			"Segmentation" -> <|"File" -> FileNameTake[segFile], "Labels" -> {n, what}, "MaskErosion" -> maskErosion,
				"TypeSegmentation" -> (FileNameTake /@ segFileO)|>,
			"Filter" -> filtInfo, "TractMask" -> trInfo, "Data" -> anaFiles, "MissingData" -> anaMiss|>;
		If[AllTrue[{Export[outFile<>".xlsx", data], Export[outFile<>".wxf", data], Export[outFile<>".json", src, "JSON"]}, StringQ],
			MakeCheckFile[checkFileX, Sort@Join[{"Check"->"done", "Inputs"->BidsCheckInputs[inputs]}, Normal@datDis]],
			(*-----*)AddToLog[{"Export failed, no check file made for:", outFile}, 3]
		];

		(*compress the nii files if compression during ExportNii -> False*)
		If[!compress, CompressNiiFiles[DirectoryName[outFile]]];
		, "BidsImport", BidsImportFailed[checkFileX, datDis, #1]&]
	];

	(*----------- make the images -------------*)

	(*figure out which images to make based on setting*)
	{quantIm, segIm, tractIm} = Switch[imOut, 
		"All", {True, True, True},
		"Quantitative", {True, False, False},
		"Segmentation", {False, True, False},
		"Tractography", {False, False, True},
		_, {False, False, False}
	];
	debugBids[{"Image Analysis", {quantIm, segIm, tractIm}}];

	(*make images if needed*)
	Which[
		(*segmentation is already done*)
		BidsDoneQ[checkFileI, "done", verCheck, inputs],
		(*-----*)AddToLog[{"Skipping: the iamges are already done"}, 4],

		(*No images need to be made*)
		!AnyTrue[{quantIm, segIm, tractIm}, # &],
		(*-----*)AddToLog[{"No images will be made since option is set to None:"}, 3],

		(*making the images*)
		True,
		(*a failed import stops this step, the images made so far are kept*)
		Catch[
		(*-----*)AddToLog[{"Starting making the images:"}, 3];

		(*get the reference file and figure out image slice posisions*)
		imRef = datDis["Images", "Reference"];
		(*-----*)AddToLog[{"Checking the reference file for 2D images: ", StringRiffle[imRef, "_"]}, 4];
		reffile = fileName[imRef]<>".nii";
		debugBids[{reffile, NiiFileExistQ[reffile]}];

		(*quantIm and SegIm need refffile, check if there to get needed information.*)
		If[!NiiFileExistQ[reffile],
			(*-----*)AddToLog[{"No reference file skipping 2D quant and seg images."}, 4]; 
			quantIm = segIm = False;
			,
			(*get the ref data for the slice posisions and background of seg images*)
			{ref, vox} = BidsAnalysisImport[reffile];
			crp = FindCrop[ref, CropPadding -> 10];
			refC = ApplyCrop[ref, crp];
			size = Dimensions[refC] vox;

			pos = GetSlicePositions[GaussianFilter[refC, 15], vox, MakeCheckPlot -> False, 
				DropSlices -> {1, 1, 1}, PeakNumber -> {0, 1, 2}];
			debugBids[pos];
			pos[[1]] = Reverse[Range[0., 1., 1/(Ceiling[Divide @@ size[[;; 2]]] + 1)][[2 ;; -2]] size[[1]]];
			If[Length[pos[[3]]]===1, pos[[3]] = {1./3, 2/3} size[[3]]];
			debugBids[pos];
			slices = {crp, vox, pos};
		];

		(*3D image function needed for segmentation and tractography*)
		make3DImage = With[{gc = #, sc = 0.75}, 
			ImageResize[ImagePad[ImageCrop@Image[Graphics3D[Table[
				Translate[Rotate[(First@gc), -i 90 Degree, {0, 0, 1}, 0.5 Options[gc, PlotRange][[1, 2, All, 2]]], 
					{sc i Options[gc, PlotRange][[1, 2, 1, 2]], 0, 0}], 
				{i, 0, 3}], Background -> Lighter@Gray, ViewPoint -> {0, -2, .1}, ##] & @@ Join[{
					BoxRatios -> {sc 4, 1, 1} Options[gc, BoxRatios][[1, 2]], 
					PlotRange -> {sc 4, 1, 1} Options[gc, PlotRange][[1, 2]], 
					Options@gc
					}], ImageSize -> {Automatic, 2400}, ImageResolution -> 300], 
			{{60, 60}, {60, 60}}, Lighter@Gray], {Automatic, 2000}]
		]&;

		(*------------ quantiatavite images ------------*)

		If[!quantIm,
			(*-----*)AddToLog[{"Not making Quant images since setting is False."}, 4],
			(*-----*)AddToLog[{"Start making Quant images:"}, 4]; 

			debugBids["Making quantitative map images:"];
			(*collect the images that can be made*)
			quantJobs = Table[
				type = First@im;
				imFile = fileName[type]<>".nii";
				partsO["suf"] = If[keyIn, type[[2;;]], type];
				If[!NiiFileExistQ[imFile],
					(*-----*)AddToLog[{"Cant make image for because data does not exist: ", StringRiffle[StringStrip/@type, "_"]}, 5];
					Nothing,
					(*-----*)AddToLog[{"Making image for: ", StringRiffle[type, "_"]}, 5];
					{imFile, fileNameO[partsO]<>".jpg", Rest@im, slices}
				]
			, {im, Lookup[datDis["Images"], "QuantImages", {}]}];

			(*divide the images over the kernels and make them*)
			quantJobs = Table[
				quantJobs[[start ;; ;; bidsImageKernels]]
			, {start, Min[bidsImageKernels, Length[quantJobs]]}];
			failed = Select[Flatten@BidsParallelMap[Map[BidsQuantImage], quantJobs], StringQ];
			If[failed =!= {}, Throw[First[failed], "BidsImport"]];
		];

		(*------------ segmentation images ------------*)

		(*check if segmentation can be done*)
		debugBids[{segFile, NiiFileExistQ[segFile]}];
		If[!NiiFileExistQ[segFile], 
			(*-----*)AddToLog[{"Segmentation file does not exist."}, 4];
			segIm = False
		];

		If[!segIm,
			(*-----*)AddToLog[{"Not making Segment images since setting is False."}, 4],
			(*-----*)AddToLog[{"Start making segmentation images:"}, 4]; 
			debugBids["Making segment images:"];

			(*import the segmation*)
			{seg, voxi} = BidsAnalysisImport[segFile];

			(*make the 2D segmentation image*)
			(*-----*)AddToLog[{"Making 2D Segment image"}, 5]; 
			partsO["suf"] = If[keyIn, anaSeg[[2;;4]], anaSeg[[;;3]] ];
			Export[fileNameO[partsO]<>".jpg", 
				Bids2DImage@MakeSliceImages[BidsSliceData[ref, voxi, slices], {BidsSliceData[seg, voxi, slices], GetSegmentationLabels[seg]}, vox,
					ColorFunction -> {"BlackToWhite","RomaO"}, PlotRange -> Automatic, ClippingStyle -> Automatic, ImageSize -> 2400]
			, ImageResolution -> 300];

			(*make the 3D segmentation image*)
			(*-----*)AddToLog[{"Making 3D Segment image"}, 5];
			partsO["suf"] = Join[partsO["suf"], {"vol"}];
			segPl = PlotSegmentations[SelectSegmentations[seg, Range[n]], SelectSegmentations[seg, Range[n+1, n+30]], 
				voxi, ContourResolution -> 2 voxi];
			Export[fileNameO[partsO]<>".jpg", make3DImage@segPl, ImageResolution -> 300];

			(*make the grid segmentation image*)
			(*-----*)AddToLog[{"Making 2D Segment grid image"}, 5];
			partsO["suf"] = If[keyIn, anaSeg[[2;;4]], anaSeg[[;;3]] ];
			partsO["suf"] = Join[partsO["suf"], {"grid"}];
			{ref, crp} = AutoCropData[ref];
			{segPl, lab} = SplitSegmentations[ApplyCrop[seg, crp]];
			lab = BlockRandom[
				SeedRandom[12345];
				Join[RandomSample[Select[lab, # <= n &]], Select[lab, # > n &]]
			];
			segPl = MergeSegmentations[segPl, lab];
			Export[fileNameO[partsO]<>".jpg", 
				MakeChannelClassGrid[{ref}, segPl,
					Which[Length[ref] > 32, {4, 8}, Length[ref] > 18, {3, 6}, Length[ref] > 8, {2, 4}, True, {1, 3}]
				]
			, ImageResolution -> 300, ImageSize->{Automatic, 2000}];
		];

		(*------------ tractography images ------------*)

		(*check if tract image can be done*)
		imTrk = datDis["Images", "TractImages"];
		trkfile = fileName[imTrk]<>".wxf";
		debugBids[{trkfile, FileExistsQ[trkfile]}];
		If[!FileExistsQ[trkfile], 
			(*-----*)AddToLog[{"Tract file does not exist."}, 4];
			tractIm = False;
		];

		If[!tractIm,
			(*-----*)AddToLog[{"Not making Tract images since setting is False."}, 4],
			(*-----*)AddToLog[{"Start making tractography images:"}, 4]; 

			(*import the tractography, make the image and export*)
			(*-----*)AddToLog[{"Making 3D tract image"}, 5];
			debugBids["Making tract images:"];
			partsO["suf"] = Join[If[keyIn, imTrk[[2;;4]], imTrk[[;;3]]], {"vol"}];
			Export[fileNameO[partsO]<>".jpg", make3DImage@Import@trkfile, ImageResolution -> 300];
		];

		(*finalize image making*)
		(*-----*)AddToLog[{"Finished making the images"}, 3, True];
		MakeCheckFile[checkFileI, Sort@Join[{"Check"->"done", "Inputs"->BidsCheckInputs[inputs]}, Normal@datDis]];
		, "BidsImport", BidsImportFailed[checkFileI, datDis, #1]&]
	]
];


(* ::Subsubsection::Closed:: *)
(*BidsQuantImage*)


BidsSliceData[data_, voxD_, {crp_, vox_, pos_}] := Block[{slDat},
	(*slices of the three directions at the given positions*)
	slDat = GetSliceData[ApplyCrop[data, crp, {vox, voxD}], pos, voxD];
	{slDat[[1]], {slDat[[3, 1]], slDat[[2, 1]], Reverse[slDat[[3, 2]], 2]}, {}}
]


Bids2DImage[plots_] := Block[{ims, di},
	(*rasterize the slice plots once*)
	ims = Map[Image, plots[[;; 2]], {2}];
	di = Max[ImageDimensions[#][[2]] & /@ ims[[2]]]/4;
	ImagePad[ImageAssemble[ImageResize[#, {Automatic, di}] & /@ Join[
		{ImageAssemble[Transpose@{ImagePad[#, -5] & /@ ims[[1]]}, Spacings -> 20, Background -> White]},
		ImagePad[#, -5] & /@ ims[[2]]], Spacings -> 20, Background -> White,
		ImageResolution -> 300], 20, White
	]
]


BidsQuantImage[{imFile_, outName_, cols_, slices_}] := Block[{cFun, ran, lab, clip, imDat, voxi, img},
	(*get the color and styling function for the image*)
	{cFun, ran, lab} = Switch[Length@cols,
		0, {"BlackToWhite", Automatic, None},
		1, {cols[[1]], Automatic, None},
		2, {cols[[1]], cols[[2]], None},
		3, cols];
	clip = If[cFun === "BlackToWhite", Automatic, Black];

	(*import data, make the image and export, gives the file name when the import failed*)
	Catch[
		{imDat, voxi} = BidsAnalysisImport[imFile];
		img = Bids2DImage@MakeSliceImages[BidsSliceData[imDat, voxi, slices], voxi, 
			ColorFunction -> cFun, PlotRange -> ran, ClippingStyle -> clip, ImageSize -> 2400];
		(*add the legend*)
		If[lab =!= None,
			img = ImageAssemble[{
				{ImageCrop[img, ImageDimensions[img] - {0, 20}, {Left, Bottom}]}, 
				{LegendImage[cFun, First[ImageDimensions@img], lab]}}
			]
		];
		Export[outName, img, ImageResolution -> 300];
		None
	, "BidsImport", #1&]
]


(* ::Section:: *)
(*End Package*)


End[]

EndPackage[]
