(* ::Package:: *)

(* ::Title:: *)
(*QMRITools NiftiTools*)


(* ::Subtitle:: *)
(*Written by: Martijn Froeling, PhD*)
(*m.froeling@gmail.com*)


(* ::Section:: *)
(*Begin Package*)


BeginPackage["QMRITools`NiftiTools`", Join[{"Developer`"}, Complement[QMRITools`$Contexts, {"QMRITools`NiftiTools`"}]]];


(* ::Section:: *)
(*Usage Notes*)


(* ::Subsection::Closed:: *)
(*Functions*)


DcmToNii::usage =
"DcmToNii[] converts a dicom folder to nii, you will be prompted for the location of the folders. 
DcmToNii[{\"input\",\"output\"}] converts the \"input\" dicom folder to nii files which are place in the \"output\" folder.
For this function to work the dcm2niix.exe file should be present in the QMRITools application folder."


ImportNii::usage = 
"ImportNii[] prompts to select the nii file to import.
ImportNii[\"file\"] imports the nii file. 
The default output is {data, vox}, however using NiiMethod various outputs can be given.
The Nii import is also supported using the native Import function from Mathematica."


ImportNiiDiff::usage = 
"ImportNiiDiff[] will prompt for the *.nii, *.bvec and *.bval file to import.
ImportNiiDiff[*.nii] will import the *.nii file and automatically also imports the *.bvec and *.bval is they have the same name.
ImportNiiDiff[*.nii,*.bvec,*.bval] will import the given files.
The output will be {data,grad,bvec,vox}."

ImportNiiDix::usage = 
"ImportNiiDix[\"file\"] imports the dixon nii file which should contain all possible outputs given by the scanner and corrects them accordingly."

ImportNiiT2::usage = 
"ImportNiiT2[\"file\"] imports the t2 file which should contain the echos and the T2map calculated by the scanner and corrects them accordingly."

ImportNiiT1::usage = 
"ImportNiiT1[\"file\"] imports the t1 file which should contain the echos and the T1map calculated by the scanner and corrects them accordingly."

ImportExploreDTITens::usage = 
"ImportExploreDTITens[\"file\"] imports the *.nii export for the tensor from explore DTI."


ImportBvalvec::usage =
"ImportBvalvec[] will prompt to select the *.bval and *.bvec files.
ImportBvalvec[file] if file is either a *.bval or *.bvec it will automatically import the *.bval and *.bvec files.
ImportBvalvec[*.bvec,*.bval] imports the given *.bval and *.bvec files." 

ImportBval::usage = 
"ImportBval[] will prompt to select the *.bval file.
ImportBval[*.bval] imports the given *.bval file." 

ImportBvec::usage = 
"ImportBvec[] will prompt to select the *.bvec file.
ImportBvec[*.bvec] imports the given *.bvec file." 

ImportBmat::usage =
"ImportBmat[] will prompt to select the *.txt file containing the bmatrix.
ImportBmat[*.txt] imports the given *.txt file containing the bmatrix." 


ExportNii::usage = 
"ExportNii[data, vox] exports the nii file and will prompt for a file name.
ExportNii[data, vox, \"file\"] exports the nii file to the location \"file\"."


CorrectNiiOrientation::usage = 
"CorrectNiiOrientation[data,hdr] corrects the data orientation based on the nii header."

GetNiiOrientation::usage = 
"GetNiiOrientation[hdr] get the s-form and q-form orientations from a nii header."

MakeNiiOrientationS::usage = 
"MakeNiiOrientationS[off, vox] maxes the s-row values for nii header assuming not rot and Q.
MakeNiiOrientationS[off, vox, rot] maxes the s-row values for nii header using rotation rot.
MakeNiiOrientationS[off, vox, rot, Q] maxes the s-row values for nii header using rotation rot and skew Q."

MakeNiiOrientationQ::usage = 
"MakeNiiOrientationQ[rot] makes the q vector from rotation matrix rot."


ExportBval::usage = 
"ExportBval[bval] exports the diffusion bvalues to a *.bval format.
ExportBval[bval, \"file\"] exports the diffusion bvalues to \"file\" *.bval format."

ExportBvec::usage = 
"ExportBvec[grad] exports the diffusion gradients to a *.bvec format.
ExportBvec[grad, \"file\"] exports the diffusion gradients to \"file\" *.bvec format."

ExportBmat::usage = 
"ExportBmat[bmat] exports the diffusion bmatrix to a bmat file in *.txt format.
ExportBmat[bmat, \"file\"] exports the diffusion bmatrix to \"file\" in *.txt format."

ExportBvalvec::usage = 
"ExportBvalvec[{bval, grad}] exports the diffusion values and gradients to a *.bval and *.bvec format.
ExportBvalvec[{bval, grad}, \"file\"] exports the diffusion values and gradients to \"file\" to a *.bval and *.bvec format."


ExtractNiiFiles::usage =
"ExtractNiiFiles[] prompts for a folder. It then extracts all nii.gz files to .nii files in the selected folder.
ExtractNiiFiles[folder] extracts all nii.gz files to .nii files in folder."

CompressNiiFiles::usage =
"CompressNiiFiles[] prompts for a folder. It then compresses all nii files to .nii.gz files in the selected folder.
CompressNiiFiles[folder] compresses all nii files to .nii.gz files in folder."


NiiFileGeometry::usage =
"NiiFileGeometry[file] reads only the header of the nii file and gives {aff, dim}. aff is the 4x4 affine from the array index {z, y, x} of ImportNii to the scanner position in mm, dim the spatial size {z, y, x}.
A file without a scanner position gives None for aff, a file that can not be read gives {None, None}.
NiiFileGeometry[hdr] gives the same from a header that is already imported, e.g. the last output of ImportNii with NiiMethod \"header\"."

$NiiGzip::usage =
"$NiiGzip selects the external tool for .nii.gz files: ExportNii compresses with it and NiiFileGeometry reads only the header through it, which is much faster than the built-in GZIP.
Automatic (default) uses the bundled pigz on Windows and the built-in GZIP elsewhere. True uses pigz or gzip found on the system, a file path uses that tool, False always uses the built-in GZIP.
If the tool fails the built-in GZIP is used."

GeometryRescale::usage =
"GeometryRescale[aff, vox1, vox2] gives the affine of the data after RescaleData[data, {vox1, vox2}], to use in ExportNii with NiiOffset."

GeometryDefault::usage =
"GeometryDefault[dim, vox] gives the affine of the default ExportNii header for data with dimensions dim and voxel size vox, the centre of the field of view at world 0. It has the same form as the affine of ImportNii with NiiMethod \"geometry\"."

GeometryInfo::usage =
"GeometryInfo[aff, dim] gives the voxel size, the origin, the axis directions and the extent in mm of data with dimensions dim and affine aff, as an association."


(* ::Subsection::Closed:: *)
(*Options*)


NiiMethod::usage = 
"NiiMethod is an option for ImportNIi. Values can be \"data\", \"dataTR\", \"header\", \"scaling\", \"headerMat\", \"rotation\", \"geometry\", \"all\".
\"geometry\" gives {data, vox, aff} where aff is the 4x4 affine from the array index {z, y, x} (1-based) of the imported data to the scanner position in mm, or None if the file has no geometry."

NiiScaling::usage =
"NiiScaling is an option for ImportNii. It scales the nii values with scale slope and offset for quantitative data."

NiiLegacy::usage = 
"NiiLegacy is an option for ExportNii, if set True default orientations are set instead of unknown."

NiiSliceCode::usage = 
"NiiSliceCode is an option for Export nii. With this you can set the slice code of the nii file."

CompressNii::usage = 
"CompressNii is an option for DcmToNii and ExportNii. If set True .nii.gz files will be created."

UseSubFolders::usage = 
"UseSubFolders is an option for DcmToNii. If set True the nii conversion is done for each folder in the selected input folder."

MergeEchos::usage = 
"MergeEchos is an option for DcmToNii. If set True the echos are merged into one file."

NiiDataType::usage =
"NiiDataType is an option of ExportNii. The number type of Nii file can be \"Integer\", \"Real\", \"Complex\", or \"Automatic\"."

NiiOffset::usage = 
"NiiOffset is an option of ExportNii. Is {xOff, yOff, zOff} in voxels or the 4x4 affine aff given by ImportNii with NiiMethod \"geometry\"."

RotateGradients::usage = 
"RotateGradients is an option for ImportNiiDiff."

FlipBvec::usage = 
"FlipBvec is an option for ImportBvalvec."

PositiveZ::usage = 
"PositiveZ  is an option for ImportBvalvec."

UseVersion::usage =
"UseVersion is an option for DcmToNii. For windows it allows to switch between different versions of dcm2niix.exe.
Set to 1 for the default bundled version, an integer matching a dated \"DcmToNii-<version>\" asset (e.g. 25 for dcm2niix-20250506.exe),
or \"Own\" for a custom dcm2niix-own.exe build registered as the \"DcmToNii-Own\" asset in PacletInfo.wl."

DeleteOutputFolder::usage =
"DeleteOutputFolder is an option of DcmToNii. If the output folder already exists it will be deleted."

DecompressDcm::usage =
"DecompressDcm is an option for DcmToNii. If set True, all dcm files in the input folder are decompressed with dcmdjpeg.exe (DCMTK) before the conversion.
This is needed for JPEG2000 or JPEG-LS compressed dicom that dcm2niix cannot read. Only for Windows.
Note that the input files are overwritten, so use a copy of the data."


(* ::Subsection::Closed:: *)
(*Error Messages*)


DcmToNii::notFound = "dcm2nii.exe not found in $UserBaseDirectory or $BaseDirectory please install QMRITools in correct directory."

DcmToNii::type = "Input should be \"file\" or \"folder\"."

ImportNii::wht = "should be \"data\", \"dataTR\", \"header\", \"scaling\", \"headerMat\", \"rotation\", \"geometry\", \"all\"."

ImportNii::notFound = "the file `1` does not exist."

ImportNii::read = "The data of `1` could not be read, tried `2` time(s)."

ImportNii::qform = "The file has only a q-form, the x orientation of the array follows the unused s-form values. Convert with dcm2niix or export with QMRITools to be sure."

Import::niiHdr = "The file `1` has an invalid header.";

Export::niiType= "The type of the specified data is incompatible with the specified `1`.";

Export::niiRan="The range of the specified data `2` is incompatible with the specified `1`.";

Export::niiDat="The data should be an array of numbers.";

Export::niiHdr="The given header is invalid.";

Export::niiDim="`1` compatible with the dimensions of the input data.";

ExportNii::type = "NiiDataType should be \"Integer\", \"Real\", \"Complex\", or \"Automatic\"."

ExtractNiiFiles::fail = "`1` could not be extracted and is kept, the archive is damaged or the nii file already exists."

CompressNiiFiles::fail = "`1` could not be compressed and is kept."

ExportNii::mirror = "The NiiOffset affine has the array x axis along world +x. The file is correct in world space, but ImportNii gives the array back mirrored in x with a matching affine."


(* ::Section:: *)
(*Functions*)


Begin["`Private`"]


(* ::Subsection::Closed:: *)
(*Debug*)


debugNifti[x___] := DebugPrint["Nifti", x];


(* ::Subsection::Closed:: *)
(*DcmToNii*)


Options[DcmToNii] = {
	CompressNii -> True,
	UseVersion -> 1,
	UseSubFolders -> False, 
	DeleteOutputFolder -> False, 
	MonitorCalc -> True,
	MergeEchos -> True,
	DecompressDcm -> False
}

SyntaxInformation[DcmToNii] = {"ArgumentsPattern" -> {_.,_.,OptionsPattern[]}};

DcmToNii[opt:OptionsPattern[]]:=DcmToNii[{"",""},opt];

DcmToNii[inFol_?StringQ, outFol_?StringQ, opt:OptionsPattern[]] := DcmToNii[{inFol, outFol}, opt]

DcmToNii[{inFol_?StringQ, outFol_?StringQ}, opt:OptionsPattern[]] := Block[{
		fileFolIn, folOut, log, command, compress, dcm2niiExe, dcm2niiFol, delete,
		foldersIn, folders, foldersOut, dcm2nii, merge, mon, decExe
	},

	mon = OptionValue[MonitorCalc];

	(*generate a popup to select the file or folder*)
	fileFolIn = If[inFol=="", FileSelect["Directory", WindowTitle->"Select directory containing the dcm files"], inFol];
	If[fileFolIn == Null || fileFolIn === $Canceled, Return[$Failed]];
	folOut = If[outFol == "", FileSelect["Directory", WindowTitle->"Select directory to put nii files in"], outFol];
	If[fileFolIn == Null || folOut == Null || folOut === $Canceled, Return[$Failed]];

	If[OptionValue[UseSubFolders],
		(*find all sub folders and loop over them for the conversion*)
		foldersIn = Select[FileNames["*", fileFolIn], DirectoryQ];
		folders = Last[FileNameSplit[#]] & /@ foldersIn;
		foldersOut = FileNameJoin[{folOut, #}] & /@ folders;

		DcmToNii[#, UseSubFolders -> False, opt]&/@Transpose[{foldersIn, foldersOut}]

		,
		(*convert one input to one output folder*)

		(*should nii be compressed*)
		compress = If[OptionValue[CompressNii],"y","n"];

		(*find the dcm2nii exe*)	
		dcm2nii = GetAssetLocation[Switch[OptionValue[UseVersion],1,"DcmToNii",_,"DcmToNii-"<>ToString[OptionValue[UseVersion]]]];

		If[dcm2nii === $Failed, 
			Return[$Failed, Block],
			dcm2niiExe = Last@FileNameSplit@dcm2nii;
			dcm2niiFol = DirectoryName[dcm2nii];
		];

		If[mon, MonitorFunction["Using "<>dcm2niiExe<>", Chris Rorden's dcm2niix (https://github.com/rordenlab/dcm2niix)"]];

		(*decompress the dcm files in place*)
		If[OptionValue[DecompressDcm],
			decExe = GetAssetLocation["DcmDJpeg"];
			If[decExe === $Failed, Return[$Failed, Block]];
			If[mon, MonitorFunction["Decompressing dcm files with dcmdjpeg.exe (DCMTK)"]];
			RunProcess[{decExe, #, #}]& /@ FileNames["*.dcm", fileFolIn, Infinity];
		];

		If[DirectoryQ[folOut],
			delete = If[OptionValue[DeleteOutputFolder], 
				True,
				False
				(*ChoiceDialog["Output folder exists. If you continue the content will be deleted."]*)
			];
			If[delete, DeleteDirectory[folOut, DeleteContents->True]]
		];

		Quiet[CreateDirectory[folOut]];

		If[mon, MonitorFunction[Column@{fileFolIn,folOut}, "Input and output folder: "]];

		merge = If[OptionValue[MergeEchos], "y", "n"];

		(*create the cmd window command to run dcm2nii*)
		log = FileNameJoin[{folOut,"DcmToNiiLog.txt"}];

		command = Switch[$OperatingSystem,
			"Windows",
			First@FileNameSplit[dcm2niiFol]<>"\ncd "<>dcm2niiFol<>"\n"<>FileNameJoin[{".", dcm2niiExe}]<>" -f %s_%t_%p -z "<>
			compress<>" -m "<>merge<>" -v y -o \""<>folOut<>"\" \""<> fileFolIn<>"\" > \""<>log<>"\nexit\n"
			,
			"Unix",
			dcm2nii<>" -f %s_%t_%m_%n_%p -z "<>
			compress<>" -m "<>merge<>" -d 9 -o '"<>folOut<>"' '"<>fileFolIn<>"' > '"<>log<>"'\nexit\n"
			,
			"MacOSX",
			dcm2nii<>" -f %s_%t_%m_%n_%p -z "<>
			compress<>" -m "<>merge<>" -d 9 -o '"<>folOut<>"' '"<>fileFolIn<>"' > '"<>log<>"'\nexit\n"
		];

		debugNifti[command];

		(*perform the conversion*)
		Monitor[RunProcess[$SystemShell,"StandardOutput",command],ProgressIndicator[Dynamic[Clock[Infinity]], Indeterminate]];
	]
]


(* ::Subsection:: *)
(*General Nii Functions*)


(* ::Subsubsection::Closed:: *)
(*General Nii Definitions*)


unitsNii = {
	0 -> "DimensionlessUnit", 
	1 -> "Meters", 
	2 -> "Millimeters", 
	3 -> "Micrometers", 
	8 -> "Seconds",
	16 -> "Milliseconds", 
	24 -> "Microseconds", 
	32 -> "Hertz",
	40 -> "PartsPerMillion", 
	48 -> "Radians/Seconds"
};


directionsNii = {
	0 -> Undefined, 
	1 -> "x", 
	2 -> "y", 
	3 -> "z"
};


coordinateNii = {
	0 -> "None", 
	1 -> "Scanner Position", 
	2 -> "Coregistration", 
	3 -> "Normalized Talairach-Tournoux",
	4 -> "Normalized MNI152", 
	5 -> "Normalized standard template"};


dataTypeNii = {
	0 -> Undefined,
	1 -> "Bit",
	2 -> "Byte",
	4 -> "Integer16",
	8 -> "Integer32",
	16 -> "Real32",
	32 -> "Complex64",
	64 -> "Real64",
	128 -> {"Byte", "Byte", "Byte"}(*RGBColor*),
	256 -> "Integer8",
	512 -> "UnsignedInteger16",
	768 -> "UnsignedInteger32",
	1024 -> "Integer64",
	1280 -> "UnsignedInteger64",
	1536 -> "Real128",
	1792 -> "Complex128",
	2048 -> "Complex256",
	2304 -> {"Byte", "Byte", "Byte","Byte"}(*RGBA*)
};


typeSizeNii = {
	0 -> Undefined, 
	2->8, 
	4->16, 
	8->32, 
	16->32, 
	32->64, 
	64->64, 
	128->24, 
	256->8, 
	512->16, 
	768->32, 
	1024->64, 
	1280->64, 
	1536->128, 
	1792->128, 
	2048->256,
	2304->32
}; 


rangeNii = {
	Undefined -> Undefined,
	"Byte" -> {0, 255},
	"Integer16" -> {-32768, 32767},
	"Integer32" -> {-2147483648, 2147483647},
	"Real32" -> Undefined,
	"Complex64" -> Undefined,
	"Real64" -> Undefined, 
	{"Byte", "Byte", "Byte"} -> {0, 255},(*RGBColor*)
	"Integer8" -> {-128, 127},
	"UnsignedInteger16" -> {0, 65535},
	"UnsignedInteger32" -> {0, 4294967295},
	"Integer64" -> {-9223372036854775808, 9223372036854775807},
	"UnsignedInteger64" -> {0, 18446744073709551615},
	"Real128" -> Undefined,
	"Complex128" -> Undefined,
	"Complex256" -> Undefined,
	{"Byte", "Byte", "Byte","Byte"} -> {0,255}(*RGBA*)
};


typeCheckNii = Join[
	Thread[{Undefined, "Complex64", "Complex128", "Complex256"} ->  NumberQ],
	Thread[{"Byte" , "Integer8", "Integer16", "Integer32", "Integer64", "UnsignedInteger8", "UnsignedInteger16", "UnsignedInteger32", "UnsignedInteger64"} -> IntegerQ],
	Thread[{"Real32", "Real64", "Real128"} -> Internal`RealValuedNumberQ]
];


(*WXF element type code and byte size of the nii data types that can be read as raw bytes*)
wxfTypeNii = <|
	"Byte" -> {16, 1}, "Integer8" -> {0, 1}, "Integer16" -> {1, 2}, "Integer32" -> {2, 4}, "Integer64" -> {3, 8},
	"UnsignedInteger16" -> {17, 2}, "UnsignedInteger32" -> {18, 4}, "UnsignedInteger64" -> {19, 8},
	"Real32" -> {34, 4}, "Real64" -> {35, 8}
|>;


(* ::Subsubsection::Closed:: *)
(*NiiGzTool*)


$NiiGzip = Automatic;

(*bundled pigz, only on Windows unless switched on*)
NiiGzTool[] := NiiGzTool[$NiiGzip]

NiiGzTool[Automatic] := If[$OperatingSystem === "Windows", NiiGzTool[GetAssetLocation["pigz"]], None]

NiiGzTool[True] := SelectFirst[{GetAssetLocation["pigz"], "/opt/homebrew/bin/pigz", "/usr/local/bin/pigz",
	"/usr/bin/pigz", "/usr/bin/gzip", "/bin/gzip"}, StringQ[#] && FileExistsQ[#] &, None]

NiiGzTool[tool_?StringQ] := If[FileExistsQ[tool], tool, None]

NiiGzTool[_] := None


(*pigz compresses with more threads, gzip does not know the option*)
NiiGzThreads[tool_] := If[StringContainsQ[FileBaseName[tool], "pigz", IgnoreCase -> True], {"-p", "4"}, {}]


(* ::Subsubsection::Closed:: *)
(*NiiPipeHeader*)


NiiPipeHeader[file_?StringQ] := NiiPipeHeader[file, NiiGzTool[]]

NiiPipeHeader[file_, None] := $Failed

NiiPipeHeader[file_, tool_] := Block[{proc, str, bytes, size, tmp, hdr},
	(*unpack only the start of the file*)
	proc = Quiet@StartProcess[{tool, "-dc", file}];
	If[Head[proc] =!= ProcessObject, Return[$Failed, Block]];
	str = ProcessConnection[proc, "StandardOutput"];

	(*NIfTI-1 header with extension flag, more if the size says NIfTI-2*)
	bytes = TimeConstrained[ReadByteArray[str, 352], 10, $Failed];
	size = If[ByteArrayQ[bytes] && Length[bytes] === 352, FromDigits[#, 256] & /@ {Reverse@Normal@bytes[[;; 4]], Normal@bytes[[;; 4]]}, {}];
	If[MemberQ[size, 540], bytes = Join[bytes, Replace[TimeConstrained[ReadByteArray[str, 192], 10, $Failed], Except[_ByteArray] -> ByteArray[{}]]]];
	Quiet@KillProcess[proc];
	If[size === {}, Return[$Failed, Block]];

	(*read the header bytes with the normal header reader*)
	tmp = FileNameJoin[{$TemporaryDirectory, CreateUUID["QMRITools-hdr-"] <> ".nii"}];
	BinaryWrite[tmp, bytes];
	Close[tmp];
	hdr = Quiet["Header" /. ImportNiiHeader[tmp]];
	Quiet@DeleteFile[tmp];
	hdr
]


(* ::Subsubsection::Closed:: *)
(*NiiGzExport*)


NiiGzExport[exp_, file_] := NiiGzExport[exp, file, NiiGzTool[]]

NiiGzExport[exp_, file_, None] := False

NiiGzExport[exp_, file_, tool_] := Block[{tmp, nii, part, ok},
	(*uncompressed nii in a local temp folder*)
	tmp = CreateDirectory[];
	nii = FileNameJoin[{tmp, "data.nii"}];
	exp[nii];

	(*compress without the temp name and time in the gz header, the tool replaces data.nii by data.nii.gz*)
	ok = FileExistsQ[nii] && Quiet[RunProcess[Join[{tool, "-f", "-n"}, NiiGzThreads[tool], {nii}], "ExitCode"]] === 0;
	ok = ok && FileExistsQ[nii <> ".gz"];

	(*move next to the target under a temporary name, then rename so the target is never half written*)
	part = FileNameJoin[{DirectoryName[file], ".QMRITools-" <> CreateUUID[] <> ".part"}];
	ok = ok && Quiet[RenameFile[nii <> ".gz", part]] =!= $Failed;
	ok = ok && Quiet[RenameFile[part, file, OverwriteTarget -> True]] =!= $Failed;

	Quiet@DeleteFile[part];
	Quiet@DeleteDirectory[tmp, DeleteContents -> True];
	ok
]


(* ::Subsubsection::Closed:: *)
(*NiiReadWXF*)


(*little endian data of a known type as one packed array, a header in WXF format before the raw bytes*)
NiiReadWXF[stream_, type_, dim_, -1] /; KeyExistsQ[wxfTypeNii, type] := Block[{code, nb, head, bytes, data},
	{code, nb} = wxfTypeNii[type];
	nb = nb Times @@ dim;
	(*packed array for signed and real types, numeric array for unsigned types*)
	head = Join[{56, 58, If[code >= 16 && code < 32, 194, 193], code}, NiiVarInt[Length@dim], Flatten[NiiVarInt /@ dim]];
	bytes = ReadByteArray[stream, nb];
	If[!ByteArrayQ[bytes] || Length[bytes] =!= nb, Return[$Failed, Block]];

	data = Quiet@BinaryDeserialize[Join[ByteArray[head], bytes]];
	If[ArrayQ[data] || NumericArrayQ[data], ToPackedArray@N@Normal@data, $Failed]
]

NiiReadWXF[___] := $Failed


(*WXF variable length integer*)
NiiVarInt[n_] := Block[{dig},
	dig = Reverse@IntegerDigits[n, 128];
	dig + Append[ConstantArray[128, Length[dig] - 1], 0]
]


(* ::Subsubsection::Closed:: *)
(*IntegerChop*)


IntegerChop = # + Chop[#2 - #] &[Round@#, #] &;


(* ::Subsubsection::Closed:: *)
(*JoinCharacters*)


JoinCharacters = StringTrim@StringJoin@StringCases[Cases[#, _?StringQ], character_ /; MemberQ[CharacterRange[" ", "~"], character]]&;


(* ::Subsubsection::Closed:: *)
(*GetNiiHeaderValues*)


GetNiiHeaderValues[verNii_]:=GetNiiHeaderValues[verNii,""]
GetNiiHeaderValues[verNii_,file_] := Switch[verNii,
	1, {
		{"size", "Integer32", 1},
		{"data_Type", "Character8", 10},
		{"dbName", "Character8", 18},
		{"extents", "Integer32", 1},
		{"sessionError", "Integer16", 1},
		{"regular", "Character8", 1},
		{"dimInfo", "UnsignedInteger8", 1},
		{"dim", "Integer16", 8},
		{"intentP1", "Real32", 1},
		{"intentP2", "Real32", 1},
		{"intentP3", "Real32", 1},
		{"intentCode", "Integer16", 1},
		{"dataType", "Integer16", 1},
		{"bitPix", "Integer16", 1},
		{"sliceStart", "Integer16", 1},
		{"pixDim", "Real32", 8},
		{"voxOffset", "Real32", 1},
		{"scaleSlope", "Real32", 1},
		{"scaleInteger", "Real32", 1},
		{"sliceEnd", "Integer16", 1},
		{"sliceCode", "UnsignedInteger8", 1},
		{"xyztUnits", "UnsignedInteger8", 1},
		{"calMax", "Real32", 1},
		{"calMin", "Real32", 1},
		{"sliceDuration", "Real32", 1},
		{"tOffset", "Real32", 1},
		{"glMax", "Integer32", 1},
		{"glMin", "Integer32", 1},
		{"description", "Character8", 80},
		{"auxFile", "Character8", 24},
		{"qFormCode", "Integer16", 1},
		{"sFormCode", "Integer16", 1},
		{"quaternB", "Real32", 1},
		{"quaternC", "Real32", 1},
		{"quaternD", "Real32", 1},
		{"qOffsetX", "Real32", 1},
		{"qOffsetY", "Real32", 1},
		{"qOffsetZ", "Real32", 1},
		{"sRowx", "Real32", 4},
		{"sRowy", "Real32", 4},
		{"sRowz", "Real32", 4},
		{"intentName", "Character8", 16},
		{"magic", "Character8", 4},
		{"ECode", "Byte", 4}
	},
	2,{
		{"size", "Integer32", 1},
		{"magic", "Character8", 8},
		{"dataType", "Integer16", 1},
		{"bitPix", "Integer16", 1},
		{"dim", "Integer64", 8},
		{"intentP1", "Real64", 1},
		{"intentP2", "Real64", 1},
		{"intentP3", "Real64", 1},
		{"pixDim", "Real64", 8},
		{"voxOffset", "Integer64", 1},
		{"scaleSlope", "Real64", 1},
		{"scaleInteger", "Real64", 1},
		{"calMax", "Real64", 1},
		{"calMin", "Real64", 1},
		{"sliceDuration", "Real64", 1},
		{"tOffset", "Real64", 1},
		{"sliceStart", "Integer64", 1},
		{"sliceEnd", "Integer64", 1},
		{"description", "Character8", 80},
		{"auxFile", "Character8", 24},
		{"qFormCode", "Integer32", 1},
		{"sFormCode", "Integer32", 1},
		{"quaternB", "Real64", 1},
		{"quaternC", "Real64", 1},
		{"quaternD", "Real64", 1},
		{"qOffsetX", "Real64", 1},
		{"qOffsetY", "Real64", 1},
		{"qOffsetZ", "Real64", 1},
		{"sRowx", "Real64", 4},
		{"sRowy", "Real64", 4},
		{"sRowz", "Real64", 4},
		{"sliceCode", "Integer32", 1},
		{"xyztUnits", "Integer32", 1},
		{"intentCode", "Integer32", 1},
		{"intentName", "Character8", 16},
		{"dimInfo", "UnsignedInteger8", 1},
		{"unusedString", "Character8", 15},
		{"ECode", "Byte", 4}
	},
	_, If[file==="", Message[Export::niiVer], Message[Export::niiHdr, file]]; $Failed
];


(* ::Subsubsection::Closed:: *)
(*ConvertNiiExtension*)


ConvertNiiExtension[file_, channel_, imgHdr_] := Switch[imgHdr,
	"hdr",
	If[StringMatchQ[FileExtension[file], "img", IgnoreCase -> True],
		First[System`ConvertersDump`Decode[
			StringReplace[channel, 
			RegularExpression["img(?!.*img)"] -> "hdr", 
			IgnoreCase -> True], {Automatic}]],
		file
	],
	"img",
	If[StringMatchQ[FileExtension[file], "hdr", IgnoreCase -> True],
		First[System`ConvertersDump`Decode[
			StringReplace[channel, 
			RegularExpression["hdr(?!.*hdr)"] -> "img", 
			IgnoreCase -> True], {Automatic}]],
		file
	]
]


(* ::Subsubsection::Closed:: *)
(*ReplaceHeaderRule*)


ReplaceHeaderVal[hdr_, val_, rep_] := hdr /. {(val -> ___) -> (val -> rep)};
ReplaceHeaderRule[hdr_, val_, rep_] := hdr /. {(val -> ___) -> (val -> ((val /. hdr) /. rep))};


(* ::Subsubsection::Closed:: *)
(*DimInfo*)


DimInfo[inp_?IntegerQ] := ((FromDigits[Reverse[#], 2] & /@ Partition[Reverse[IntegerDigits[inp, 2, 8]], 2]) /. directionsNii)
DimInfo[inp_?ListQ] := FromDigits[Flatten@Reverse[IntegerDigits[#, 2, 2] & /@ (inp /. Reverse[directionsNii, 2])], 2]


(* ::Subsubsection::Closed:: *)
(*XyztUnits*)


XyztUnits[inp_?IntegerQ] := (FromDigits[Reverse[#], 2] & /@ Partition[Reverse[IntegerDigits[inp, 2, 8]][[;; 6]], 3] {1, 8} /. unitsNii)
XyztUnits[inp_?ListQ] := FromDigits[PadLeft[Flatten[Reverse[IntegerDigits[#, 2, 3] & /@ ((inp /. Reverse[unitsNii, 2])/{1, 8})]], 8], 2]


(* ::Subsubsection::Closed:: *)
(*ArrangeData*)


ArrangeData[data_] := ArrangeData[data, ArrayDepth[data]]

ArrangeData[data_, depth_] := Flatten[If[depth == 4, 
	Transpose[Reverse[Reverse[data, depth], depth - 1]], 
	Reverse[Reverse[data, depth], depth - 1]]
]


(* ::Subsection:: *)
(*ImportNii*)


(* ::Subsubsection::Closed:: *)
(*Register Import*)


ImportExport`RegisterImport["Nii",
	{
		"Header" :> ImportNiiHeader,
		"Data" -> ImportNiiInfo,
		"VoxelSize" -> ImportNiiInfo,
		"tr" -> ImportNiiInfo,
		"RotationMatrix" -> ImportNiiInfo,
		"Affine" -> ImportNiiInfo,
		"Units" -> ImportNiiInfo,
		"Scaling" -> ImportNiiInfo,
		ImportNiiDefault
	},
	{},
	"AvailableElements" -> {"Data", "Header", "VoxelSize", "tr", "RotationMatrix", "Affine", "Units", "Scaling"},
	"OriginalChannel" -> True,
	"Options" -> {NiiScaling}
];


(* ::Subsubsection::Closed:: *)
(*ImportNii*)


Options[ImportNii] = {NiiMethod -> "default", NiiScaling -> False};

SyntaxInformation[ImportNii] = {"ArgumentsPattern" -> {_., OptionsPattern[]}};

ImportNii [opts : OptionsPattern[]] := ImportNii["", opts];

ImportNii[fil_String: "", OptionsPattern[]] := Block[{file, what, out, output, opt, tries, try},

	what = OptionValue[NiiMethod];

	If[! MemberQ[{"default", "data", "dataTR", "header", "scaling", "headerMat", "rotation", "geometry", "all"}, what],
		Return[Message[ImportNii::wht];$Failed, Block]
		];

	(*select a file if none was given*)
	file = If[fil == "",
		FileSelect["FileOpen", {"*.nii.gz", "*.nii"}, "nifti files ", WindowTitle -> "Select the nii file to import"],
		(*check if given file exists if not check for .gz version*)
		If[FileExistsQ[fil], 
			fil, 
			file = fil <> ".gz";
			If[FileExistsQ[file], file, $Failed]
		]
	];

	(*stop if there is no file*)
	If[file == Null || file === $Canceled || file === $Failed, Message[Import::niiFil, fil];Return[$Failed, Block]];

	opt = NiiScaling->OptionValue[NiiScaling];

	(*import, a gz file is read again after a short pause when unpacking failed*)
	tries = If[StringEndsQ[file, ".gz"], 10, 1];
	output = $Failed;
	try = 0;
	While[output === $Failed && try < tries,
		If[try > 0, Pause[0.2]];
		output = Quiet[Switch[what,
			"data", Import[file, {"nii", "Data"}, opt],
			"header", Import[file, {"nii", {"Data", "VoxelSize", "Header"}}, opt],
			"headerMat", Import[file, {"nii", {"Data", "VoxelSize", "Header", "RotationMatrix"}}, opt],
			"dataTR", Import[file, {"nii", {"Data", "VoxelSize", "tr"}}, opt], 
			"rotation", Import[file, {"nii", {"Data", "VoxelSize", "RotationMatrix"}}, opt],
			"geometry", Import[file, {"nii", {"Data", "VoxelSize", "Affine"}}, opt],
			"scaling", Import[file, {"nii", {"Data", "VoxelSize", "Scaling"}}, opt],
			"all", out = Import[file, {"nii", {"Data", "VoxelSize", "Header", "tr", "Scaling", "RotationMatrix", "Units"}}, opt];
			If[out === $Failed, out, {out[[1]], out[[2]], out[[3 ;;]]}],
			_, Import[file, "nii", opt]
		], Import::expanderr];
		try++
	];

	(*report a file without data*)
	If[!(ArrayQ[output, _?(# > 1 &)] || MatchQ[output, {_?ArrayQ, ___}]),
		Message[ImportNii::read, file, try];
		Return[$Failed, Block]
	];

	(*remove temp files for gz format*)
	(*Quiet[DeleteFile[FileNames["*" <> FileBaseName[Last[FileNameSplit[file]]], $TemporaryDirectory]]];*)

	N@output
]


(* ::Subsubsection::Closed:: *)
(*GetNiiInformation*)


GetNiiInformation[hdr_] := Block[{type, size, dim, dDim, offSet, vox, voxU, tr, trU, slope, intercept, rotMat},
	dim = "dim" /. hdr;
	dDim = dim[[1]];
	dim = dim[[2 ;; dDim + 1]];
	size = Times @@ dim;

	type = "dataType" /. hdr;
	offSet = Round["voxOffset" /. hdr];

	vox = Reverse[("pixDim" /. hdr)[[2 ;; 4]]];
	tr = ("pixDim" /. hdr)[[5]];
	{slope, intercept} = {"scaleSlope", "scaleInteger"} /. hdr;

	rotMat = ({1, 1, -1} {"sRowx", "sRowy", "sRowz"} /. hdr)[[All, 1 ;; 3]]/ConstantArray[Reverse[vox], 3];
	rotMat = DiagonalMatrix[{1, -1, 1}] . ConstantArray[Diagonal[SignNoZero[rotMat]], 3] rotMat;

	{voxU, trU} = "xyztUnits" /. hdr;

	{{type, size, dim, offSet}, {vox, voxU, tr, trU, slope, intercept, rotMat, dDim}}
]


(* ::Subsubsection::Closed:: *)
(*ImportNiiDefault*)


Options[ImportNiiDefault] = {"Channel" -> Null, "ExtensionParsing" -> False, NiiScaling -> False, NiiInfo -> False, NiiFlip->True};

ImportNiiDefault[file_, opts : OptionsPattern[]] := Block[{hdr, data, byteOrder, dataInfo, info, scaling, flipx},
	hdr = ImportNiiHeader[file, opts];

	byteOrder = "ByteOrder" /. hdr;
	hdr = "Header" /. hdr;

	If[hdr === $Failed, Return[$Failed, Block]];

	(*get all the data and info*)
	{dataInfo, info} = GetNiiInformation[hdr];

	data = ImportNiiData[file, dataInfo, byteOrder, opts];

	(*flip dimensions, y always and x depending on the header*)
	flipx = NiiFlips[hdr, OptionValue[NiiFlip]];
	If[OptionValue[NiiFlip] && ("sFormCode" /. hdr) === "None" && ("qFormCode" /. hdr) =!= "None", Message[ImportNii::qform]];
	If[info[[8]] === 4, data = Transpose[data, {2, 1, 3, 4}]];
	data = Map[Reverse[#] &, data, {info[[8]] - 2}];
	If[flipx, data = Map[Reverse[#] &, data, {info[[8]] - 1}]];

	(*scale data*)
	scaling = If[info[[1]] =!= {"Byte", "Byte", "Byte"}, info[[6]] + info[[5]] # &, Identity];
	If[OptionValue[NiiScaling], data = scaling[data]];

	If[OptionValue[NiiInfo],
		{
			"Data" -> data,
			"VoxelSize" -> info[[1]],
			"tr" -> info[[3]],
			"RotationMatrix" -> info[[7]],
			"Affine" -> NiiAffine[hdr, flipx],
			"Units" -> info[[{2, 4}]],
			"Scaling" -> info[[5 ;; 6]]
		}
		,
		{data, info[[1]]}
	]
]


(* ::Subsubsection::Closed:: *)
(*ImportNiiInfo*)


ImportNiiInfo[file_, opts : OptionsPattern[ImportNiiDefault]] := ImportNiiDefault[file, NiiInfo -> True, opts]


(* ::Subsubsection::Closed:: *)
(*ImportNiiData*)


ImportNiiData[file_, {type_, size_, dim_, off_}, byteOrder_, OptionsPattern[ImportNiiDefault]] := Block[{datafile, stream, data},
	datafile = ConvertNiiExtension[file, OptionValue["Channel"], "img"];

	stream = OpenRead[datafile, BinaryFormat -> True];
	SetStreamPosition[stream, off];
	(*raw bytes in one go, else value by value*)
	data = NiiReadWXF[stream, type, Reverse@dim, byteOrder];
	If[data === $Failed,
		debugNifti["raw byte read not possible, reading values: ", type, ", byte order ", byteOrder];
		SetStreamPosition[stream, off];
		data = ArrayReshape[ToPackedArray@N@BinaryReadList[stream, type, size, ByteOrdering -> byteOrder], Reverse@dim]
	];
	Close[stream];

	data
]


(* ::Subsubsection::Closed:: *)
(*ImportNiiHeader*)


ImportNiiHeader[file_, OptionsPattern[ImportNiiDefault]] := Block[{stream, verNii, hdrFile, byteOrder, hdrValues, hdr, val},

	hdrFile = ConvertNiiExtension[file, OptionValue["Channel"], "hdr"];
	byteOrder = $ByteOrdering;

	stream = OpenRead[hdrFile, BinaryFormat -> True];

	(*determine version*)
	verNii = Switch[Quiet[BinaryRead[stream, "Integer32", ByteOrdering -> byteOrder]], 
		348, 1, 540, 2, _, Undefined
		];
	(*check for bite ordering*)
	If[verNii === Undefined,
		byteOrder *= -1;
		SetStreamPosition[stream, 0];
		verNii = Switch[Quiet[BinaryRead[stream, "Integer32", ByteOrdering -> byteOrder]], 
		348, 1, 540, 2, _, Undefined];
	];

	(*reset stream and read header in version is defined*)
	SetStreamPosition[stream, 0];

	hdrValues = GetNiiHeaderValues[verNii,file];
	If[hdrValues===$Failed, Close[stream]; Return[$Failed, Block]];

	(*read the header and convert all values to readable text and numbers*)
	hdr = (
		val = BinaryReadList[stream, #[[2]], #[[3]], ByteOrdering -> byteOrder];
		#[[1]] -> If[#[[3]] === 1, First@val, If[#[[2]] === "Character8", JoinCharacters@val, val]]
	) & /@ hdrValues;
	Close[stream];

	(*check if header is valid*)
	If[hdr[[-1, -1]] === EndOfFile, Message[Import::niiHdr, file]; Return[$Failed, Block]];

	(*replace values with readable text*)
	hdr = ReplaceHeaderVal[hdr,"dimInfo",DimInfo["dimInfo" /. hdr]];
	hdr = ReplaceHeaderVal[hdr,"xyztUnits",XyztUnits["xyztUnits" /. hdr]];
	hdr = ReplaceHeaderRule[hdr,"dataType",dataTypeNii];
	hdr = ReplaceHeaderRule[hdr,"qFormCode",coordinateNii];
	hdr = ReplaceHeaderRule[hdr,"sFormCode",coordinateNii];

	{"Header" -> hdr, "ByteOrder" -> byteOrder}
]


(* ::Subsection:: *)
(*Various Special Nii import functions*)


(* ::Subsubsection::Closed:: *)
(*ImportNiiDiff*)


Options[ImportNiiDiff]={RotateGradients->False, FlipBvec->True}

SyntaxInformation[ImportNiiDiff]= {"ArgumentsPattern" -> {_.,_.,_.,OptionsPattern[]}};

ImportNiiDiff[OptionsPattern[]]:=Block[{data,grad,bvec,vox,hdr,mat},
	{data,vox,hdr,mat}=ImportNii[NiiMethod -> "headerMat"];
	{bvec, grad}=ImportBvalvec[FlipBvec->OptionValue[FlipBvec]];
	{data,Round[If[OptionValue[RotateGradients],grad . Inverse[mat], grad],0.00001],bvec,vox}
]

ImportNiiDiff[file_String,OptionsPattern[]]:=Block[{data,grad,bvec,vox,hdr,mat},
	{data,vox,hdr,mat}=ImportNii[file,NiiMethod -> "headerMat"];
	{bvec, grad}=ImportBvalvec[file,FlipBvec->OptionValue[FlipBvec]];
	{data,Round[If[OptionValue[RotateGradients],grad . Inverse[mat], grad],0.00001],bvec,vox}
]

ImportNiiDiff[fileNii_String,fileVec_String,fileVal_String,OptionsPattern[]]:=Block[{data,grad,bvec,vox,hdr,mat},
	{data,vox,hdr,mat}=ImportNii[fileNii,NiiMethod -> "headerMat"];
	{bvec, grad} = ImportBvalvec[fileVal, fileVec,FlipBvec->OptionValue[FlipBvec]];
	{data,Round[If[OptionValue[RotateGradients],grad . Inverse[mat], grad],0.00001],bvec,vox}
]


(* ::Subsubsection::Closed:: *)
(*ImportNiiDix*)


ImportNiiDix[]:=Block[{dix, vox, scale, b0, real, imag, mag, phase}, 
	{dix, vox, scale} = ImportNii[NiiScaling -> False, NiiMethod -> "scaling"];
	{dix, b0, {real, imag, mag, phase}} = CorrectDixonData[dix, scale];
	{dix, b0, {real, imag, mag, phase}, vox}
]

ImportNiiDix[file_String]:=ImportNiiDix[file,False]

ImportNiiDix[file_String, new_]:=Block[{dix, vox, scale, b0, real, imag, mag, phase},  
	{dix, vox, scale} = ImportNii[file, NiiScaling -> False, NiiMethod -> "scaling"];
	{dix, b0, {real, imag, mag, phase}} =If[new, CorrectDixonDataNew[dix, scale], CorrectDixonData[dix, scale]];
	{dix, b0, {real, imag, mag, phase}, vox}
]


CorrectDixonData[data_, scale_] := Block[{data0, b0, echos, phase, mag, real ,imag, sl, ech},
	(*fat, in-phase, out-phase, water*)
	data0 = data[[All, 1 ;; 4]];
	b0 = (scale[[1]] (data[[All, -1]] + 0.5) + scale[[2]]) /. (scale[[2]] + 0.5 scale[[1]]) -> 0.;

	(*I,M,P,rot*)
	echos = data[[All, 5 ;; -2]];
	{sl, ech} = Dimensions[echos][[1;;2]]/{1,4};
	echos = Partition[Flatten[Transpose[echos], 1], 4*Length[data]];
	echos = Partition[#, 4] & /@ echos;

	(*convert I,P and rot to radians*)
	phase = N[(2 Pi echos[[3]] / 4094.) - Pi] /. N[-Pi] -> 0.;
	mag = 1000 echos[[2]] / 2047.;
	{real, imag} = 1000(echos[[{4, 1}]] - 2047.) / 4094.;
	(*Table[echos[[i]] = ((2 Pi echos[[i]]/4094.) - Pi) /. N[-Pi] -> 0., {i, {1, 3, 4}}];*)
	(*output*)
	{data0, b0, ToPackedArray/@{real, imag, mag, phase}}
]


CorrectDixonDataNew[data_, scale_] := Block[{data0, b0, echos, phase, mag, real ,imag, sl, ech},
	(*fat, in-phase, out-phase, water*)
	data0 = data[[All, -5 ;; -2]][[All, {4, 2, 3, 1}]];
	b0 = (scale[[1]] (data[[All, -1]] + 0.5) + scale[[2]]) /. (scale[[2]] + 0.5 scale[[1]]) -> 0.;

	(*I,M,P,rot*)
	echos = data[[All, ;; -6]];
	{sl, ech} = Dimensions[echos][[1;;2]]/{1,4};
	echos = Partition[Flatten[Transpose[echos], 1], ech sl];
	echos = Partition[#, ech] & /@ echos;

	(*convert I,P and rot to radians*)
	phase = N[(2 Pi echos[[4]] / 4094.) - Pi] /. N[-Pi] -> 0.;
	mag = 1000 echos[[1]] / 2047.;
	{real, imag} = 1000(echos[[{2, 3}]] - 2047.) / 4094.;

	(*output*)
	{data0, b0, ToPackedArray/@{real, imag, mag, phase}}
]


(* ::Subsubsection::Closed:: *)
(*ImportNiiT2*)


ImportNiiT2[]:=Block[{t2, t2Vox, t2Cor, fit},
	{t2, t2Vox} = ImportNii[NiiScaling -> False];
	{t2Cor, fit} = CorrectMapData[t2,1];
	{t2Cor, fit, t2Vox}
]

ImportNiiT2[file_]:=Block[{t2, t2Vox, t2Cor, fit},
	{t2, t2Vox} = ImportNii[file,NiiScaling -> False];
	{t2Cor, fit} = CorrectMapData[t2,1];
	{t2Cor, fit, t2Vox}
]


(* ::Subsubsection::Closed:: *)
(*ImportNiiT1*)


ImportNiiT1[] := Block[{t1, t1Vox, t1Cor, fit},
	{t1, t1Vox} = ImportNii[NiiScaling -> False];
	{t1Cor, fit} = CorrectMapData[t1];
	{t1Cor, fit, t1Vox}]

ImportNiiT1[file_] := Block[{t1, t1Vox, t1Cor, fit},
	{t1, t1Vox} = ImportNii[file,NiiScaling -> False];
	{t1Cor, fit} = CorrectMapData[t1, 2];
	{t1Cor, fit, t1Vox}]


(* ::Subsubsection::Closed:: *)
(*CorrectMapData*)


CorrectMapData[dataI_, maps_: 1] := Block[{slices, echos, data, map},
	{slices, echos} = Dimensions[dataI][[1 ;; 2]] - {0, maps};
	(*Flatten the data and remove the T2map*)
	data = Flatten[Transpose[dataI], 1];
	(**)
	map = data[[-maps slices ;;]];
	map = Partition[map, maps];
	(*partition to correct number of slices*)
	data = Partition[Drop[data, -maps slices], echos];
	data = Clip[NormalizeData[data], {0, Infinity}];

	{data, map}
]


(* ::Subsubsection::Closed:: *)
(*ImportExploreDTITens*)


ImportExploreDTITens[fil_String] := Block[{tens, vox, file},
	file = If[fil == "", FileSelect["FileOpen", {"*.nii"}, WindowTitle -> "Select the nii tensor file to import"], fil];
	If[file == Null, Return[]];
	{tens, vox} = ImportNii[file];
	tens = ((tens // Transpose)[[{4, 1, 6, 2, 5, 3}]]);
	{tens, vox}
]


(* ::Subsection:: *)
(*Importing values, vectors and matrix*)


(* ::Subsubsection::Closed:: *)
(*LineToList*)


LineToList[file_] := Block[{grads,tmp},
	grads = Import[file, "Lines"];
	grads = Transpose[(
	tmp = StringReplace[StringReplace[StringTrim[#], {" ".. -> ",", "\t" -> ",", "E" -> "*10^", "e" -> "*10^"}], "," .. -> ","];
	tmp = If[StringTake[tmp, -1] == ",", StringDrop[tmp, -1], tmp];
	tmp = ToExpression["{" <> tmp <> "}"]
	) & /@ grads]
]


(* ::Subsubsection::Closed:: *)
(*ImportBval*)


SyntaxInformation[ImportBval] = {"ArgumentsPattern" -> {_.}};

ImportBval[]:=ImportBval[FileSelect["FileOpen", {".bval"}, WindowTitle -> "Select *.bval"]]

ImportBval[file_?StringQ]:=Flatten[LineToList[file] ]//N


(* ::Subsubsection::Closed:: *)
(*ImportBvec*)


Options[ImportBvec]={FlipBvec->False, PositiveZ->False};

SyntaxInformation[ImportBvec] = {"ArgumentsPattern" -> {_.,OptionsPattern[]}};

ImportBvec[opts:OptionsPattern[]]:=ImportBvec[FileSelect["FileOpen", {".bvec"}, WindowTitle -> "Select *.bvec"], opts]

ImportBvec[file_?StringQ, OptionsPattern[]]:=Block[{grads},
	grads = Round[LineToList[file],0.00001];
	grads = If[OptionValue[FlipBvec], {1, -1, 1}RotateLeft[#]&/@grads, grads];
	grads = If[OptionValue[PositiveZ], If[Negative[#[[3]]],-#,#]&/@grads, grads];
	grads
]


(* ::Subsubsection::Closed:: *)
(*ImportBvalvec*)


Options[ImportBvalvec]={FlipBvec->False, PositiveZ->False};

SyntaxInformation[ImportBvalvec] = {"ArgumentsPattern" -> {_.,_.,OptionsPattern[]}};

ImportBvalvec[file_?StringQ,opts:OptionsPattern[]] := Block[{valFile, vecFile},
	valFile = ConvertExtension[file,".bval"];
	vecFile = ConvertExtension[file,".bvec"];
	ImportBvalvec[valFile,vecFile,opts]
]

ImportBvalvec[valFile__?StringQ,vecFile__?StringQ,opts:OptionsPattern[]] := {ImportBval[valFile],ImportBvec[vecFile,opts]}

ImportBvalvec[___,opts:OptionsPattern[]] := Block[{valFile, vecFile},
	valFile = FileSelect["FileOpen", {"*.bval"}, WindowTitle -> "Select *.bval"];
	vecFile = FileSelect["FileOpen", {"*.bvec"}, WindowTitle -> "Select *.bvec"];
	ImportBvalvec[valFile,vecFile,opts]
]


(* ::Subsubsection::Closed:: *)
(*ImportBmat*)


SyntaxInformation[ImportBmat] = {"ArgumentsPattern" -> {_.,_.}};

ImportBmat[] := ImportBmat[FileSelect["FileOpen", {"*.txt"}, WindowTitle -> "Select *.txt"]]

ImportBmat[fil_String] := Block[{bmatI},
	If[fil == Null, Return[]];
	bmatI = DeleteCases[#, ""] & /@ Import[fil, "Data"];
	Append[{-1, -1, -1, -1, -1, -1} #, 1] & /@ bmatI[[All, {4, 1, 6, 2, 5, 3}]]
]


(* ::Subsection:: *)
(*ExportNii*)


(* ::Subsubsection::Closed:: *)
(*Register Export*)


ImportExport`RegisterExport["Nii",
	ExportNiiDefault,
	"DefaultElement" -> "Data",
	"AvailableElements" -> {
		"Data", "Header", "VoxelSize", "Offset"
		},
	"OriginalChannel" -> True,
	"Options" -> {
		NiiDataType,
		NiiVersion
	}
];


(* ::Subsubsection::Closed:: *)
(*ExportNii*)


Options[ExportNii]={NiiDataType->Automatic,CompressNii->True, NiiOffset->Automatic, NiiLegacy->True, NiiSliceCode->0}

SyntaxInformation[ExportNii] = {"ArgumentsPattern" -> {_,_,_., OptionsPattern[]}};

ExportNii[dato_, voxI_, opts:OptionsPattern[]] := ExportNii[dato, voxI, "" ,opts]

ExportNii[dato_, voxI_, fil_, OptionsPattern[]] := Block[{fileOut, data, type, off, leg, sl, elem, val, exp},

	fileOut = If[fil == "", 
		FileSelect["FileSave",{"*.nii"},"nifti",WindowTitle->"Select the destination file"], 
		ConvertExtension[fil,".nii"]
	];
	If[fileOut == Null || fileOut === $Canceled || fileOut === $Failed, Return[$Failed, Block]];

	(*if number type is integer, Round data*)
	type=OptionValue[NiiDataType];
	data = ToPackedArray@Switch[type, _String?(StringContainsQ["Integer" | "Byte"]), Round[Normal@dato], _, N[Normal@dato]];
	(*for legacy reasons still allow Integer and Real*)
	type = type/.{"Integer"->"Integer16","Real"->"Real32"};
	off = OptionValue[NiiOffset];
	leg = OptionValue[NiiLegacy];
	sl = OptionValue[NiiSliceCode];

	(*the import always gives the array x axis along world -x*)
	If[MatrixQ[off, NumericQ] && Dimensions[off] === {4, 4} && off[[1, 3]] > 10^-10, Message[ExportNii::mirror]];

	(*the elements to export, with or without the geometry*)
	{elem, val} = If[off === Automatic,
		{{"Data", "VoxelSize"}, {data, voxI}},
		{{"Data", "VoxelSize", "Offset"}, {data, voxI, off}}
	];
	exp = Export[#1, val, Join[#2, {"Nii", elem}], NiiDataType->type, NiiLegacy->leg, NiiSliceCode->sl]&;

	(*compress the file with the external tool, else with the built-in GZIP*)
	If[OptionValue[CompressNii],
		fileOut = fileOut <> ".gz";
		If[!NiiGzExport[exp[#, {}]&, fileOut],
			debugNifti["export with the built-in GZIP: ", fileOut];
			exp[fileOut, {"GZIP"}]
		],
		exp[fileOut, {}]
	];
]


(* ::Subsubsection::Closed:: *)
(*ExportNiiDefault*)


Options[ExportNiiDefault] = {NiiDataType -> Automatic, NiiLegacy->False, NiiSliceCode->0, NiiVersion -> 1, "Channel" -> Null, "ExtensionParsing" -> False}

ExportNiiDefault[file_, rule_, opts : OptionsPattern[]] := Block[{ver, data, header, type, stream},
	(*only NIfTI-1 export, the NIfTI-2 header code is kept but not used*)
	ver = 1;
	(*make the nii header*)
	header = MakeNiiHeader[rule, ver, opts];
	If[header === $Failed, Return[$Failed, Block]];
	{header, type} = header;
	(*get the data*)
	data = "Data" /. rule;
	(*write to file*)
	stream = OpenWrite[file, BinaryFormat -> True];
	BinaryWrite[stream, #[[1]], #[[2]]] & /@ header;
	BinaryWrite[stream, ArrangeData[data], type];
	Close[stream];
]


(* ::Subsubsection::Closed:: *)
(*MakeNiiHeader*)


MakeNiiHeader[rule_, ver_, OptionsPattern[ExportNiiDefault]] := Block[{
		vox, dim, nDim, type, range, data, header, headerInp, voxInp, headerDef, off, sl, 
		rotS, rot, rotQ, code, sCode, qCode, qb, qc, qd, sx, sy, sz, offs, xOffQ, yOffQ, zOffQ, smat, qfac
	},

	type = OptionValue[NiiDataType];
	sl = OptionValue[NiiSliceCode];

	(*get the data*)
	data = "Data" /. rule;
	(*check if data if number array*)
	If[! ArrayQ[data, _, NumberQ], Message[Export::niiDat]; Return[$Failed, Block]];

	(*get data properties*)
	nDim = ArrayDepth[data];
	dim = Dimensions[data];

	type = type /. (Automatic :> DetectDataType[data]);
	range = type /. rangeNii;

	(*Check data type and range*)
	If[! ArrayQ[data, _, type /. typeCheckNii], If[! ArrayQ[IntegerChop[data], _, type /. typeCheckNii], Message[Export::niiType, type]; Return[$Failed, Block]]];
	If[ListQ[range] && (Min[data] < range[[1]] || Max[data] > range[[2]]), Message[Export::niiRan, MinMax[data]]; Return[$Failed, Block]];
	If[type == {"Byte", "Byte", "Byte"} && Last[dim] != 3, Message[Export::niiDim, type]; Return[$Failed, Block]];

	(*is header given as input and is header a list of rules,
	if given an valid use header*)
	header = "Header" /. rule;
	headerInp = MatchQ[header, {_Rule ..}];

	(*check if valid header*)
	If[headerInp,
		headerInp = AllTrue[{Length[header] === 44 | Length[header] === 38}];
		If[! headerInp, Message[Export::niiHdr]; Return[$Failed, Block]]
	];

	(*is vox given as input and is header a list 3 number,
	vox is given use vox (override in header) else use default 1x1x1*)
	vox = "VoxelSize" /. rule;
	voxInp = MatchQ[vox, {_?NumberQ, _?NumberQ, _?NumberQ}];
	(*if no voxel is given default*)
	vox = If[voxInp, vox, {1.,1.,1}];

	(*check if a offset is given*)
	off = "Offset" /. rule;
	qfac = If[sl===2, -1., 1.];
	Which[
		(*geometry is given as the affine of the array index*)
		MatrixQ[off, NumericQ] && Dimensions[off] === {4, 4},
		(*nii affine of the exported voxel order, ArrangeData reverses x and y*)
		smat = off . Inverse[NiiIndexMatrix[{dim[[-1]], dim[[-2]]}, True]];
		{sx, sy, sz} = smat[[1 ;; 3]];
		{xOffQ, yOffQ, zOffQ} = smat[[1 ;; 3, 4]];
		(*q-form rotation, mirrored data gets qfac -1*)
		rot = Transpose[Normalize /@ Transpose[smat[[1 ;; 3, 1 ;; 3]]]];
		qfac = If[Det[rot] < 0, -1., 1.];
		rot[[All, 3]] = qfac rot[[All, 3]];
		{qb, qc, qd} = MakeNiiOrientationQ[rot];
		sCode = qCode = "Scanner Position" /. Reverse[coordinateNii, 2];
		,
		ListQ[off] && !VectorQ[off],
		(*offsets are given*)
		If[Length[off]===3,
			(*one off for s and q form*)
			{code, off, rot} = off;
			sCode = qCode = code /. Reverse[coordinateNii, 2];

			{xOffQ ,yOffQ, zOffQ} = off;
			{qb, qc, qd} = MakeNiiOrientationQ[rot];
			{sx, sy, sz} = MakeNiiOrientationS[off, vox, rot];
			,
			(*separate off for s and q form*)
			{{sCode, offs, rotS} , {qCode, {xOffQ ,yOffQ, zOffQ}, rotQ}} = off;
			{sCode, qCode} = {sCode, qCode} /. Reverse[coordinateNii, 2];

			{qb, qc, qd} = MakeNiiOrientationQ[rotQ];
			{sx, sy, sz} = MakeNiiOrientationS[offs, vox, rotS]
		],
		(*no offsets are given use default values, centre of the field of view at the world origin*)
		True,
		offs = If[VectorQ[off] && Length[off]===3, off, -({dim[[-1]], dim[[-2]], dim[[1]]} - 1)/2];
		{xOffQ ,yOffQ, zOffQ} = N[Reverse[vox] offs];
		{qb, qc, qd} = {0., 0., 0.};
		{sx, sy, sz} = MakeNiiOrientationS[{xOffQ ,yOffQ, zOffQ}, vox];

		(*code 2 marks the default as not a scanner position, viewers show it like code 1*)
		If[OptionValue[NiiLegacy],
			sCode = qCode = "Coregistration" /. Reverse[coordinateNii, 2];
			,
			sCode = qCode = "None" /. Reverse[coordinateNii, 2];
		];
	];

	headerDef = {
		"size" -> Switch[ver, 1, 348, 2, 540],
		"data_Type" -> StringPadRight["", 10],
		"dbName" -> StringPadRight["", 18],
		"extents" -> 0,
		"sessionError" -> 0,
		"regular" -> "r",
		"dimInfo" -> DimInfo[{"x", "y", "z", Undefined}],(*input*)

		"dim" -> PadRight[Flatten[{nDim, If[nDim == 4, dim[[{4, 3, 1, 2}]], Reverse[dim]]}], 8, 1],(*input*)
		"intentP1" -> 0.,
		"intentP2" -> 0.,
		"intentP3" -> 0.,
		"intentCode" -> 0,
		"dataType" -> type /. Reverse[dataTypeNii, 2],(*input*)
		"bitPix" -> type /. Reverse[dataTypeNii, 2] /. typeSizeNii,(*input*)
		"sliceStart" -> 0,
		"pixDim" -> PadRight[Flatten[{qfac, Reverse[vox]}], 8, 0],(*input*)
		"voxOffset" -> Switch[ver, 1, 352, 2, 544],
		"scaleSlope" -> 1.,
		"scaleInteger" -> 0.,
		"sliceEnd" -> 0,
		"sliceCode" -> sl,
		"xyztUnits" -> XyztUnits[{"Millimeters", "Seconds"}],(*input*)
		"calMax" -> 0.,
		"calMin" -> 0.,
		"sliceDuration" -> 0.,
		"tOffset" -> 0.,
		"glMax" -> 0,
		"glMin" -> 0,

		"description" -> StringPadRight["Created with QMRITools " <> ToString[QMRITools`$InstalledVersion], 80, FromCharacterCode[0]],(*input*)
		"auxFile" -> StringPadRight["None", 24, FromCharacterCode[0]],
		"qFormCode" -> qCode,
		"sFormCode" -> sCode,
		"quaternB" -> qb,
		"quaternC" -> qc,
		"quaternD" -> qd,
		"qOffsetX" -> xOffQ,
		"qOffsetY" -> yOffQ,
		"qOffsetZ" -> zOffQ,
		"sRowx" -> sx,
		"sRowy" -> sy,
		"sRowz" -> sz,
		"intentName" -> StringPadRight["", 16],
		"magic" -> StringPadRight[Switch[ver, 1, "n+1", 2, "n+2"], 4, FromCharacterCode[0]],
		"ECode" -> {0, 0, 0, 0}
	};

	header = GetNiiHeaderValues[ver] /. headerDef;
	{header, type}
]


(* ::Subsubsection::Closed:: *)
(*DetectDataType*)


DetectDataType[input_] := Block[{data, min, max},
	data = Flatten[input];
	Switch[Head[Total[data]],
		Integer,
		{min, max} = MinMax[data];
		If[min >= 0 && max <= 18446744073709551615,
			(*positive integer*)
			Switch[Total@Boole[# >= max & /@ {255, 65535, 4294967295, 18446744073709551615}],
				4, "Byte",
				3, "UnsignedInteger16",
				2, "UnsignedInteger32",
				1, "UnsignedInteger64"
			],
			If[max <= 9223372036854775807 && min >= -9223372036854775807,
				(*signed integer*)
				Switch[Total@Boole[(max <= # && min >= -#) & /@ {127, 32767, 2147483647, 9223372036854775807}],
					4, "Integer8",
					3, "Integer16",
					2, "Integer32",
					1, "Integer64"
				],
				(*else real*)
				"Real32"
			]
		],
		Real, "Real32",
		Rational, "Real32",
		Complex, "Complex64",
		_, "Real32"
	]
]


(* ::Subsection::Closed:: *)
(*CorrectNiiOrientation*)


SyntaxInformation[CorrectNiiOrientation] = {"ArgumentsPattern" -> {_,_}};

CorrectNiiOrientation[data_, hdr_] := Block[{rev},
	rev = Flatten[Position[Sign[Reverse[Diagonal[{"sRowx", "sRowy", "sRowz"} /. hdr]]], -1]];
	If[ArrayDepth[data] == 4, rev = rev /. {2 -> 3, 3 -> 4}];
	If[rev =!= {}, Fold[Reverse, data, rev], data]
]


(* ::Subsection:: *)
(*GetNiiOrientation*)


(* ::Subsubsection::Closed:: *)
(*GetNiiOrientation*)


SyntaxInformation[GetNiiOrientation] = {"ArgumentsPattern" -> {_}};

GetNiiOrientation[hdr_] := {GetNiiOrientationS[hdr], GetNiiOrientationQ[hdr]}

GetNiiOrientationS[hdr_] := Block[{sCode, mat, Ts, rotS, Ss, Qs, sOff},
	(*get s-form information*)
	sCode = "sFormCode" /. hdr;
	mat = {"sRowx", "sRowy", "sRowz", {0., 0., 0., 1.}} /. hdr;
	Table[If[Total[mat[[i]]] === 0., mat[[i, i]] = 1.], {i, 1, 4}];	
	{Ts, rotS, Ss, Qs} = DecomposeAffineMatrix[mat];
	sOff = Ts[[1 ;; 3, 4]];
	{sCode, sOff, (rotS . Qs)}
]

GetNiiOrientationQ[hdr_] := Block[{qCode, qOff, qRot},
	(*get q-form information*)
	qCode = "qFormCode" /. hdr;
	qOff = {"qOffsetX", "qOffsetY", "qOffsetZ"} /. hdr;
	qRot = {"quaternB", "quaternC", "quaternD"} /. hdr;
	qRot = QuaternionVectorToRotationMatrix[qRot];
	qRot = N@Append[PadRight[#, 4] & /@ qRot, {0, 0, 0, 1}];
	{qCode, qOff, qRot}
]



(* ::Subsubsection::Closed:: *)
(*MakeNiiOrientationS*)


MakeNiiOrientationS[sOff_, vox_] := MakeNiiOrientationS[sOff, vox, IdentityMatrix[4], IdentityMatrix[4]]

MakeNiiOrientationS[sOff_, vox_, rot_, q_] := MakeNiiOrientationS[sOff, vox, rot . q]

MakeNiiOrientationS[sOff_, vox_, rq_] := Block[{t, s},
	(*t = N@IdentityMatrix[4];
	t[[1 ;; 3, 4]] = sOff;*)
	s = N@DiagonalMatrix[Append[Reverse[vox], 1]];
	t = (rq . s);
	t[[1 ;; 3, 4]] = sOff;

	N@Chop[t][[1;;3]]
]

MakeNiiOrientationQ[qRot_] := RotationMatrixToQuaternionVector[qRot[[1 ;; 3, 1 ;; 3]]]


(* ::Subsection:: *)
(*Nii geometry*)


(* ::Subsubsection::Closed:: *)
(*NiiFlips*)


NiiFlips[hdr_, flip_] := If[flip, Positive[("sRowx" /. hdr)[[1]] + 10^-10], True]


(* ::Subsubsection::Closed:: *)
(*NiiIndexMatrix*)


NiiIndexMatrix[{nx_, ny_}, fx_] := N@{
	If[fx, {0, 0, -1, nx}, {0, 0, 1, -1}],
	{0, -1, 0, ny},
	{1, 0, 0, -1},
	{0, 0, 0, 1}
}


(* ::Subsubsection::Closed:: *)
(*NiiAffine*)


NiiAffine[hdr_, flipx_] := Block[{dim, pix, mat, rot, quat, qfac, old},
	dim = ("dim" /. hdr)[[2 ;; 4]];
	pix = ("pixDim" /. hdr)[[2 ;; 4]];

	(*voxel to world matrix from the s-form, else the q-form*)
	mat = Which[
		("sFormCode" /. hdr) =!= "None",
		Append[{"sRowx", "sRowy", "sRowz"} /. hdr, {0, 0, 0, 1}],
		("qFormCode" /. hdr) =!= "None",
		quat = {"quaternB", "quaternC", "quaternD"} /. hdr;
		qfac = If[("pixDim" /. hdr)[[1]] < 0, -1, 1];
		rot = QuaternionToRotationMatrix[Prepend[quat, Sqrt[Max[0, 1 - quat . quat]]]] . DiagonalMatrix[{1, 1, qfac} pix];
		Append[MapThread[Append, {rot, {"qOffsetX", "qOffsetY", "qOffsetZ"} /. hdr}], {0, 0, 0, 1}],
		True,
		Return[None, Block]
	];

	(*default header of QMRITools exports has no real geometry: form code 2, or an old code 1 with n/2 offset in voxels or mm*)
	old = StringContainsQ["description" /. hdr, "Created with QMRITools"] && (
		MemberQ[{"sFormCode", "qFormCode"} /. hdr, "Coregistration"] || (
			Max[Abs[mat[[1 ;; 3, 1 ;; 3]] - DiagonalMatrix[pix]]] < 10^-4 &&
			AnyTrue[{dim/2, pix dim/2}, Max[Abs[mat[[1 ;; 3, 4]] - #]] < 10^-3 &]
		)
	);
	If[old, Return[None, Block]];

	(*from the array index of the imported data to the world*)
	N[mat . NiiIndexMatrix[dim[[1 ;; 2]], flipx]]
]


(* ::Subsubsection::Closed:: *)
(*NiiFileGeometry*)


SyntaxInformation[NiiFileGeometry] = {"ArgumentsPattern" -> {_}};

NiiFileGeometry[file_?StringQ] := Block[{fil, hdr},
	(*the nii file of any file name, or its gz version*)
	fil = ConvertExtension[file, ".nii"];
	fil = If[FileExistsQ[fil], fil, fil <> ".gz"];

	(*read only the header, of a gz file through the external tool if possible*)
	hdr = If[FileExistsQ[fil] && StringEndsQ[fil, ".gz"], NiiPipeHeader[fil], $Failed];
	If[!MatchQ[hdr, {_Rule ..}] && FileExistsQ[fil],
		debugNifti["header read with the built-in import: ", fil];
		hdr = Quiet@Import[fil, {"nii", "Header"}]
	];
	If[!MatchQ[hdr, {_Rule ..}], Return[{None, None}, Block]];
	NiiFileGeometry[hdr]
]

NiiFileGeometry[hdr:{_Rule ..}] := {
	(*affine of the imported array index and the spatial size {z, y, x}*)
	NiiAffine[hdr, NiiFlips[hdr, True]],
	Reverse[("dim" /. hdr)[[2 ;; 4]]]
}


(* ::Subsubsection::Closed:: *)
(*GeometryRescale*)


SyntaxInformation[GeometryRescale] = {"ArgumentsPattern" -> {_, _, _}};

GeometryRescale[aff_, voxOld_, voxNew_] := Block[{sc, mat},
	(*edge aligned as RescaleData*)
	sc = voxNew/voxOld;
	mat = DiagonalMatrix[Append[sc, 1]];
	mat[[1 ;; 3, 4]] = (1 - sc)/2;
	N[aff . mat]
]


(* ::Subsubsection::Closed:: *)
(*GeometryDefault*)


SyntaxInformation[GeometryDefault] = {"ArgumentsPattern" -> {_, _}};

GeometryDefault[dim_, vox_] := Block[{n, voxN, mat},
	(*nii order {x, y, z} of the spatial dimensions*)
	n = {dim[[-1]], dim[[-2]], dim[[1]]};
	voxN = Reverse[vox];
	(*nii affine of the default header, centred*)
	mat = DiagonalMatrix[Append[voxN, 1]];
	mat[[1 ;; 3, 4]] = -voxN (n - 1)/2;
	(*from the array index of the imported data to the world*)
	N[mat . NiiIndexMatrix[n[[1 ;; 2]], True]]
]


(* ::Subsubsection::Closed:: *)
(*GeometryInfo*)


SyntaxInformation[GeometryInfo] = {"ArgumentsPattern" -> {_, _}};

GeometryInfo[aff_, dims_] := Block[{dim, cols, corners, rnd},
	(*spatial size {z, y, x}, also for 4D data*)
	dim = If[Length[dims] === 4, dims[[{1, 3, 4}]], dims];
	cols = Transpose[aff[[1 ;; 3, 1 ;; 3]]];
	rnd = N[Round[#1 #2]/#2] &;

	(*world position of the corner voxel centers*)
	corners = (aff . Append[#, 1])[[1 ;; 3]] & /@ Tuples[Transpose[{{1, 1, 1}, dim}]];

	<|
		"VoxelSize" -> rnd[Norm /@ cols, 1000],
		"Origin" -> rnd[aff[[1 ;; 3, 4]] + Total[cols], 10],
		"AxisDirections" -> AssociationThread[{"z", "y", "x"}, rnd[Normalize /@ cols, 1000]],
		"Extent" -> AssociationThread[{"x", "y", "z"}, rnd[MinMax /@ Transpose[corners], 10]]
	|>
]


(* ::Subsection:: *)
(*Exporting values, vectors and matrix*)


(* ::Subsubsection::Closed:: *)
(*ExportBval*)


SyntaxInformation[ExportBval] = {"ArgumentsPattern" -> {_,_.}};

ExportBval[bv_] := ExportBval[bv, ""]

ExportBval[bv_,fil_String] := Block[{file,bve},

	file = If[fil == "", FileSelect["FileSave", {"*.bval"}, "bval file", WindowTitle -> "Select the destination file"], fil];
	If[file === Null, Return[]];
	file = ConvertExtension[file, ".bval"];

	bve = StringJoin[ToString[#] <> " " & /@ bv];
	Export[file, bve, "Text"]
]


(* ::Subsubsection::Closed:: *)
(*ExportBvec*)


Options[ExportBvec] = {
	FlipBvec -> False, 
	PositiveZ -> False
};

SyntaxInformation[ExportBvec] = {"ArgumentsPattern" -> {_,_.,OptionsPattern[]}};

ExportBvec[grad_, opts:OptionsPattern[]] := ExportBvec[grad, "", opts]

ExportBvec[grad_, fil_String, OptionsPattern[]] := Block[{file,grade,grads},
	file = If[fil == "", FileSelect["FileSave", {"*.bvec"}, "bvec file", WindowTitle -> "Select the destination file"], fil];
	If[file === Null, Return[]];
	file = ConvertExtension[file, ".bvec"];

	grads = grad;
	grads = If[OptionValue[FlipBvec], {1, 1, -1}RotateLeft[#]&/@grads, grads];
	grads = If[OptionValue[PositiveZ], If[Negative[#[[3]]],-#,#]&/@grads, grads];

	grade = StringJoin[(ToString[#] <> " " & /@ #)] & /@ Transpose[Round[grads, 0.00001]];
	Export[file, grade, "Text"]
]


(* ::Subsubsection::Closed:: *)
(*ExportBmat*)


SyntaxInformation[ExportBmat] = {"ArgumentsPattern" -> {_,_.}};

ExportBmat[bmat_] := ExportBmat[bmat, ""]

ExportBmat[bmat_, fil_String] := Block[{bmatOut, file},
	file = If[fil == "", FileSelect["FileSave", {"*.txt"}, "txt file", WindowTitle -> "Select the destination file"], fil];
	If[file == Null, Return[]];
	file = If[StringTake[file, -4] == ".txt", file, file <> ".txt"];
	bmatOut = If[Length[bmat[[1]]]==7,
		StringReplace[ToString[-{1,1,1,1,1,1}#&/@Round[bmat[[All, {2,4,6,1,5,3}]], 0.0001]], {"{{" -> "","}}" -> "", "}, {" -> "\n", ", " -> "\t\t"}],
		StringReplace[ToString[{1,1,1,1,1,1}#&/@Round[bmat[[All, {2,4,6,1,5,3}]], 0.0001]], {"{{" -> "","}}" -> "", "}, {" -> "\n", ", " -> "\t\t"}]
	];
	Export[file, bmatOut]
]


(* ::Subsubsection::Closed:: *)
(*ExportBvalvec*)


SyntaxInformation[ExportBvalvec] = {"ArgumentsPattern" -> {_,_.,OptionsPattern[]}};

Options[ExportBvalvec] = Options[ExportBvec]

ExportBvalvec[{bv_, grad_}, opts:OptionsPattern[]] := Block[{file},
	file = FileSelect["FileSave", {"*.bval"}, "bval file", WindowTitle -> "Select the destination file"];
	If[file === Null, Return[]];
	ExportBvalvec[{bv, grad}, file, opts]
]

ExportBvalvec[{bv_, grad_}, fil_String, opts:OptionsPattern[]] := (
	ExportBval[bv, fil];
	ExportBvec[grad, fil, opts];
)


(* ::Subsection:: *)
(*Compress and Extract*)


(* ::Subsubsection::Closed:: *)
(*ExtractNiiFiles*)


Options[ExtractNiiFiles] = {MonitorCalc -> False}

SyntaxInformation[ExtractNiiFiles] = {"ArgumentsPattern" -> {_.,_.,OptionsPattern[]}};

ExtractNiiFiles[opt:OptionsPattern[]] := ExtractNiiFiles[Infinity, opt]

ExtractNiiFiles[folder_?StringQ, opt:OptionsPattern[]] := ExtractNiiFiles[folder, Infinity, opt]

ExtractNiiFiles[lim_?(!OptionQ[#]&), opt:OptionsPattern[]] := ExtractNiiFiles[FileSelect["Directory", WindowTitle -> "Select directory containing the nii files"], lim, opt]

ExtractNiiFiles[folder_?StringQ, lim_?(!OptionQ[#]&), OptionsPattern[]] := Block[{files, file},
	files = FileNames["*.nii.gz", folder, lim];
	If[OptionValue[MonitorCalc], PrintTemporary[Dynamic[file]]];
	(*extract next to the archive and delete the archive, only when the nii was made*)
	Do[
		If[Quiet[ExtractArchive[file, StringDrop[DirectoryName[file], -1]]] === $Failed,
			Message[ExtractNiiFiles::fail, file],
			DeleteFile[file]
		]
	, {file, files}];
]


(* ::Subsubsection::Closed:: *)
(*CompressNiiFiles*)


Options[CompressNiiFiles] = {MonitorCalc -> False}

SyntaxInformation[CompressNiiFiles] = {"ArgumentsPattern" -> {_.,_.,OptionsPattern[]}};

CompressNiiFiles[opt:OptionsPattern[]] := CompressNiiFiles[Infinity, opt]

CompressNiiFiles[folder_?StringQ, opt:OptionsPattern[]] := CompressNiiFiles[folder, Infinity, opt]

CompressNiiFiles[lim_?(!OptionQ[#]&), opt:OptionsPattern[]] := CompressNiiFiles[FileSelect["Directory", WindowTitle -> "Select directory containing the nii files"], lim, opt]

CompressNiiFiles[folder_?StringQ, lim_?(!OptionQ[#]&), OptionsPattern[]] := Block[{files, file, made},
	files = FileNames["*.nii", folder, lim];
	If[OptionValue[MonitorCalc], PrintTemporary[Dynamic[file]]];
	(*replace an old archive and delete the nii, only when the archive was made*)
	Do[
		made = Quiet[CreateArchive[file, file <> ".gz", OverwriteTarget -> True]];
		If[StringQ[made] && FileType[file <> ".gz"] === File,
			DeleteFile[file],
			Message[CompressNiiFiles::fail, file]
		]
	, {file, files}];
]


(* ::Section:: *)
(*End Package*)


End[]

EndPackage[]
