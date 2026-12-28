(* ::Package:: *)

(* ::Title:: *)
(*QMRITools SegmentationTools*)


(* ::Subtitle:: *)
(*Written by: Martijn Froeling, PhD*)
(*m.froeling@gmail.com*)


(* ::Section:: *)
(*Begin Package*)


BeginPackage["QMRITools`SegmentationTools`", Join[{"Developer`"}, Complement[QMRITools`$Contexts, {"QMRITools`SegmentationTools`"}]]];


(* ::Section:: *)
(*Usage Notes*)


(* ::Subsection::Closed:: *)
(*Functions*)

CopyTrainedNetwork::usage =
"CopyTrainedNetwork[fileIn, loc] copy a trained network to final location.
CopyTrainedNetwork[fileIn, loc, dim] does the same but appends dim to the network name, used for the \"2D\" or \"3D\" segmentation network variants.
loc can be \"HeadNeck\", \"Shoulder\", \"Torso\", \"Hip\", \"UpperLeg\", \"LowerLeg\", \"Arm\", or \"PosSide\" to copy the body 
position/side classification network."


GetNeuralNet::usage = 
"GetNeuralNet[name] loads a pre-trained neural net by asset name. The net is cached within a session.
GetNeuralNet[file] loads a net from a file path directly.
GetNeuralNet[net] passes through an existing NetGraph or NetChain unchanged.
GetNeuralNet[\"Clear\"] clears the session cache."


DiceSimilarity::usage = 
"DiceSimilarity[ref, pred] gives the Dice Similarity between 1 and 0 of segmentations ref and pred for class equals 1.
DiceSimilarity[x, y, class] gives the Dice Similarity of segmentations ref and pred for class.
DiceSimilarity[x, y, {class, ..}] gives the Dice Similarity of segmentations ref and pred for the list of gives classes."

JaccardSimilarity::usage = 
"JaccardSimilarity[ref, pred] gives the Jaccard Similarity between 1 and 0 of segmentations ref and pred for class equals 1.
JaccardSimilarity[x, y, class] gives the Jaccard Similarity of segmentations ref and pred for class.
JaccardSimilarity[x, y, {class, ..}] gives the Jaccard Similarity of segmentations ref and pred for the list of gives classes."

SurfaceDistance::usage = 
"SurfaceDistance[ref, pred] gives the surface distance of segmentations ref and pred for class 1, assuming isotropic unit 
voxels. Use the vox argument for correct physical distances.
SurfaceDistance[ref, pred, class] gives the surface distance for the given integer class.
SurfaceDistance[ref, pred, {class, ..}] gives the surface distance for each class in the list.
SurfaceDistance[ref, pred, class, vox] gives the surface distance in millimeters using voxel size vox.
SurfaceDistance[ref, pred, {class, ..}, vox] does the same for a list of classes.
The Method option controls the distance metric: \"Mean\", \"Median\", \"RMS\", \"HD\", \"HD95\" (default), or \"Std\". A list of 
methods can be given to return multiple metrics at once."

CompareSegmentations::usage =
"CompareSegmentations[ref, pred, vox] compares the segmentations ref and pred for all labels that are present in both, using the voxel size vox.
CompareSegmentations[ref, pred, labs, vox] compares only the labels labs.
CompareSegmentations[segs, vox] with segs an association of named segmentations compares every pair of segmentations for the labels present in all of them.
The output is a Dataset with a row per label and a column per measure, for the association input it is an association with an entry \"name1 vs name2\" per pair.
The measures are set with the Method option, which can be \"Dice\", \"Jaccard\" or any method of SurfaceDistance (\"Mean\", \"Median\", \"RMS\", \"HD\", \"HD95\", \"Std\"), or a list of these."

CommonLabels::usage =
"CommonLabels[{seg1, seg2, ..}] gives the labels, without background 0, that are present in all of the segmentations."

MakeDistanceMap::usage = 
"MakeDistanceMap[mask] makes a distance map of the given mask in voxels. The distance map is positive inside the mask and negative outside the mask.
MakeDistanceMap[mask, vox] makes a distance map of the given mask in the same unit as vox. The distance map is positive
inside the mask and negative outside the mask."


SegmentData::usage =
"SegmentData[data] segments the data using the default \"Body\" method.
SegmentData[data, what] segments using the specified anatomical region. With full body output labels what can be \"Body\", \"LegsBody\",
\"LegsHipBody\", \"HipBody\", \"UpperLegsBody\", \"LowerLegsBody\", or \"ShoulderBody\". With legacy output labels what can be \"Legs\",
\"LegsHip\", \"UpperLegs\", \"LowerLegs\", \"Hip\", \"Shoulder\", or \"Arm\".
SegmentData[{data, vox}] and SegmentData[{data, vox}, what] additionally give the voxel size of data. Unless vox is {1, 1, 1}, data is rescaled before 
segmentation to {vox[[1]], 1.5, 1.5} for SegmentationDimension -> \"2D\" or to {6, 1.5, 1.5} for \"3D\".
If NetworkOutput -> \"Both\" returns {segmentation, confidence}, any other value always returns just the segmentation."

$SegmentationLabels::usage =
"$SegmentationLabels is an association of all valid values for what in SegmentData to the name of the labels asset of its output, see GetAssetLocation."

ApplySegmentationNetwork::usage =
"ApplySegmentationNetwork[data, net] segments data using net. Data can be an array or a nii file path. Net can be a network name, file, or NetGraph.
ApplySegmentationNetwork[data, net, node] returns the network output at the specified intermediate node rather than the final segmentation.
ApplySegmentationNetwork[{datFol, outFol}, net] processes all nii files in datFol and saves results to outFol.
ApplySegmentationNetwork[{{datFol, outFol}, {inTag, outTag}}, net] uses custom file tags to find input and name output files."

NetworkOutput::usage =
"NetworkOutput is an option for ApplySegmentationNetwork. Can be \"Segmentation\" (default) to return the segmentation, \"Confidence\" to return the
per-voxel class confidence (see ClassConfidence), \"Both\" to return {segmentation, confidence}, or \"Volume\" for a network that outputs a
reconstructed volume rather than class probabilities (e.g. a self-supervised pretrained network), which merges patches without ClassDecoder."

ClassifyData::usage = 
"ClassifyData[data, method] classifies the input data using the Body classification network. 
Method \"Body\" returns {side, positions}. Any method containing \"Side\" returns the detected side only. 
Any other method returns the raw network output.
ClassifyData[{data, vox}, method] additionally gives the voxel size, used for the slice ranges of the positions. Without vox {5, 1, 1} mm is assumed.
ClassifyData[{data, vox, mask}, method] uses the given mask instead of making one."


ShowTrainLog::usage =
"ShowTrainLog[folder] shows an interactive plot of the training log stored in folder as JSON files. \
When the subfolders of folder hold training logs, a menu selects the training run to show.
ShowTrainLog[folder, min] filters rounds with fewer than min progress entries. Default is 5.
The interface allows selecting metrics, toggling log scale, Gaussian filtering, and live folder reloading."


TrainSegmentationNetwork::usage =
"TrainSegmentationNetwork[{inFol, outFol}] trains a segmentation network from scratch. Training data should be wxf files in inFol. 
inFol can also be a list of folders, in which case wxf files from all folders are used. Progress is saved each round to outFol.
TrainSegmentationNetwork[{inFol, outFol}, netCont] continues training. netCont can be \"Start\" to restart, a NetGraph, a wlnet file, 
or a previous outFol to continue from the last saved network.
Loss functions can be All or a subset of {\"Dice\", \"Jaccard\", \"Tversky\", \"MSD\", \"CE\", \"Focal\", \"TopK\"}.
If MaskedPretraining -> True self supervised pretraining is done instead: the network gets a single output channel, only the MSD and MAE
losses are used, and the training data is masked and noise filled as generated by GetTrainData with MaskedPretraining -> True."

FreezeEncoderLayers::usage =
"FreezeEncoderLayers[net] freezes the \"start\" stem node and the first 3 encoder blocks of net (\"enc_1\" .. \"enc_3\") for transfer learning,
returning a LearningRateMultipliers spec to pass to NetTrain.
FreezeEncoderLayers[net, n] freezes \"start\" plus the first n encoder blocks instead.
FreezeEncoderLayers[net, n, includeStart] controls whether \"start\" is included, default True \[Dash]
set to False if the input channel count differs from the pretrained net, since \"start\" is then freshly initialized and must stay trainable."

GetTrainData::usage =
"GetTrainData[data, batch size, patch] creates a training batch of size batch size with patch size patch. 
The input data can be out of memory in the form of a list of \"*wxf\" files that contain the data, segmentation and voxel size or a list of \"*.nii\" 
files in the form {{\"data.nii\", \"segmentation.nii\"}..}. The input data can be in memory in a list in the form {{data, segmentation, vox}..}
GetTrainData[data, batch size, patch, nClass] If nClass is set to an value n > 0 the segmentations are decoded in n classes.
If MaskedPretraining -> True the target becomes the clean data itself and the input is masked with noise filled blocks, for self supervised pretraining."

PrepareTrainingData::usage = 
"PrepareTrainingData[inFolder, outFolder] prepares the data in de inFolder for training a neural network for segmentation and outputs in outFolder.
PrepareTrainingData[{labFolder, datFolder}, outFolder] does the same but the labels are stored in labFolder and data is stored in datFolder."

MakeTrainData::usage =
"MakeTrainData[{data1, data2, n}] makes multi contrast training data by blending the co-registered 3D datasets data1 and data2 in n linear steps
from data1 to data2. Each blend is normalized and the result is masked. The output is a 4D dataset where each blend is a channel.
MakeTrainData[{{data1, data2, n}, ..}] does the same for multiple pairs and joins all blends as channels, e.g. {{outph, inph, 6}, {wat, fat, 5}}.
The output can be used as data for PrepareTrainingData, during training a random channel is selected for each sample which acts as contrast augmentation."


CheckSegmentation::usage=
"CheckSegmentation[seg] checks the segmentation for errors and returns a vector of two numbers, the first indicates if the segmentation has 
more than one region, the second indicates if it has holes."

DataToPatches::usage =
"DataToPatches[data, patchSize] creates non-overlapping patches covering data with minimal overlap.
DataToPatches[data, patchSize, n] creates patches with n additional overlap steps per dimension.
DataToPatches[data, patchSize, pts] extracts patches at the given pre-computed ranges pts.
DataToPatches[data, pts] extracts patches at ranges pts without resizing.
Output is {patches, ranges} where ranges can be passed to PatchesToData."

FindPatchDim::usage =
"FindPatchDim[net, dim] finds the largest patch size for the network net that fits within 8 GB for data of dimensions dim {z, y, x}.
FindPatchDim[net, dim, lim] uses a maximum memory of lim GB.
FindPatchDim[net, dim, lim, dev] uses the memory need of target device dev, which can be \"CPU\" (default) or \"GPU\".
Output is {memory in GB, patch size}."

PatchesToData::usage =
"PatchesToData[patches, ranges] reconstructs data from patches at the given ranges.
PatchesToData[patches, ranges, dim] reconstructs into an array of dimensions dim. Overlapping patches are averaged.
PatchesToData[patches, ranges, dim, labels] reconstructs segmentation patches. For each label only the largest connected component is kept 
and overlapping labels are resolved. Returns a merged integer segmentation."


AugmentTrainingData::usage = 
"AugmentTrainingData[{data, seg}, vox] augments data and segmentation consistently. 
AugmentTrainingData[{data, seg}, vox, aug] controls augmentation. aug can be True/False for all, or an association with any of the 
keys \"Flip\", \"Rotate\", \"Scale\", \"Noise\", \"Blur\", \"Bias\" (unspecified keys default to True).
AugmentTrainingData[data, vox] augments data only, returning the data without segmentation."

AugmentImageData::usage = 
"AugmentImageData[image, {rotate, flip}] augments the input image by rotating between -180 and 180 degrees and flipping. 
The inputs rotate and flip can be set to True or False.
AugmentImageData[{image, ..}, {rotate, flip}] same but for a list of images."


MakeChannelImage::usage = 
"MakeChannelImage[data] makes a cross-sectional image of the channels data of a training dataset generated by GetTrainData.
MakeChannelImage[data, vox] same but with the aspect ratio determined by vox."

MakeClassImage::usage = 
"MakeClassImage[label] makes a cross-sectional image of the classes label of a training dataset generated by GetTrainData
MakeClassImage[label, {b, n}] same but with explicit definition of background value b and number of classes n. 
MakeClassImage[data, vox] same but with the aspect ratio determined by vox.
MakeClassImage[label, {b, n}, vox] same with explicit definition and aspect ratio definition."

MakeChannelClassImage::usage = 
"MakeChannelClassImage[data, label] makes a cross-sectional image of the channels data overlaid with a cross-sectional 
image of the classes label of a training dataset generated.
MakeChannelClassImage[data, label, {off,max}] same but with explicit definition of background value b and number of classes n. 
MakeChannelClassImage[data, label, vox] same but with the aspect ratio determined by vox.
MakeChannelClassImage[data, label, {off,max}, vox] same with explicit definition and aspect ratio definition."

MakeChannelClassGrid::usage =
"MakeChannelClassGrid[data, label] makes a 3 x 3 grid of cross-sectional images of the channels data overlaid with a cross-sectional 
image of the classes label of a training dataset generated.
MakeChannelClassGrid[data, label, n] makes a n x n.
MakeChannelClassGrid[data, label, {n, m}] makes a n x m."

MakeChannelGrid::usage =
"MakeChannelGrid[data] makes a 3 x 3 grid of cross-sectional images of the channels data of a training dataset generated by GetTrainData.
MakeChannelGrid[data, n] makes a n x n.
MakeChannelGrid[data, {n, m}] makes a n x m."


SplitDataForSegmentation::usage = 
"SplitDataForSegmentation[data] splits data for \"Legs\" segmentation, detecting left/right side and upper/lower leg position 
automatically using a classification network.
SplitDataForSegmentation[data, what] splits for the specified region. What can be any region accepted by SegmentData, i.e. \"Body\",
\"LegsBody\", \"LegsHipBody\", \"HipBody\", \"UpperLegsBody\", \"LowerLegsBody\", \"ShoulderBody\", \"Legs\", \"LegsHip\", \"UpperLegs\",
\"LowerLegs\", \"Hip\", \"Shoulder\", or \"Arm\".
SplitDataForSegmentation[data, seg] splits both data and segmentation identically for \"Legs\".
SplitDataForSegmentation[data, seg, what] does the same for the specified region.
In all cases data can also be {data, vox}, vox is used for the slice ranges of the locations. Without vox {5, 1, 1} mm is assumed.
With {data, vox, mask} the mask is used for the classification instead of making one.
Output is {{patches, ranges, dim}, locations}."


MuscleLabelToName::usage =
"MuscleLabelToName[{lab, ..}] converts list of lab, which need to be integers to names using the file GetAssetLocation[\"MusclesLegLabels\"].
MuscleLabelToName[{lab, ..}, file] does the same but uses a user defined ITKSnap label definition file."

MuscleNameToLabel::usage = 
"MuscleNameToLabel[{name, ..}] converts list of muscle names to integer labels using the file GetAssetLocation[\"MusclesLegLabels\"]
MuscleNameToLabel[{name, ..}, file] does the same but uses a user defined ITKSnap label definition file."

ImportITKLabels::usage = 
"ImportITKLabels[] loads the default MusclesLegLabels asset.
ImportITKLabels[file] imports an ITKSnap label file by path or asset name.
ImportITKLabels[file, \"Labels\"] returns label integer -> name replacement rules.
ImportITKLabels[file, \"Names\"] returns name -> label integer replacement rules.
ImportITKLabels[file, \"List\"] returns {names, labels} as separate lists."

SegmentDataGUI::usage = 
"SegmentDataGUI[] is a function that creates a graphical user interface (GUI) for segmenting data. 
It prompts the user to enter the paths for the input and output files, and allows them to select the segmentation type." 


RunMuscleMap::usage = 
"RunMuscleMap[file] will run MuscleMap segmentation on the selected nii file. 
RunMuscleMap[{data, vox}] will run MuscleMap segmentation of the data. Using TargetDevice \"GPU\" (default) or \"CPU\" the device is selected. Using Monitor -> True reports the steps while running.

RunMuscleMap[] is based on DOI: 10.3390/jimaging10110262."


(* ::Subsection::Closed:: *)
(*Options*)


LoadTrainingData::usage =
"LoadTrainingData is an option for TrainSegmentationNetwork. If set to True the training data is loaded from the disk."

UseParallelKernels::usage =
"UseParallelKernels is an option for TrainSegmentationNetwork. If set to True (default), producer kernels are launched
as raw WSTP links, data loading and batch augmentation run on these separate kernels while NetTrain runs concurrently
on its own kernel, which can substantially speed up training when augmentation is the bottleneck. If set to \"Parallel\",
the older shared-queue Parallel-framework kernel pool is used instead. If set to {True, n} or {\"Parallel\", n} at most
n producer kernels are used, useful for debugging on a small scale. If set to False batches are generated in-process."

MonitorInterval::usage =
"MonitorInterval is an option for TrainSegmentationNetwork. It defines how often the training is monitored."

L2Regularization::usage =
"L2Regularization is an option for TrainSegmentationNetwork. It defines the L2 regularization factor."

MultiChannel::usage =
"MultiChannel is an option for TrainSegmentationNetwork. Multi channel training is not yet implemented and the option currently has no effect.
Networks always have a single input channel, for 4D training data a random channel is selected for each sample."

FreezeEncoderDepth::usage =
"FreezeEncoderDepth is an option for TrainSegmentationNetwork. If set to an integer n, freezes the first n 
encoder blocks of a pretrained input network so their weights are not updated during training, useful for transfer learning 
from a pretrained encoder. Only applies when netCont is not \"Start\".
Default is None, which trains all layers."


PatchesPerSet::usage =
"PatchesPerSet is an option for GetTrainData. Defines how many random patches per dataset are created within the batch."

AugmentData::usage = 
"AugmentData is an option for GetTrainData and TrainSegmentationNetwork. If set True the training data is augmented.
It can also be set to \"2D\" or \"3D\" to control if augmentation is done through plane or only in-plane."

PadData::usage =
"PadData is an option for GetTrainData and TrainSegmentationNetwork.. If set to an integers the that number of slices on the top and bottom of the
data can be made 0. This is done to learn cut of datasets."

MaskedPretraining::usage =
"MaskedPretraining is an option for GetTrainData and TrainSegmentationNetwork. If set to True self supervised masked-pretraining data/mode is used instead
of segmentation data: the target becomes the clean data itself and the input is masked with noise filled blocks."

PatchSize::usage =
"PatchSize is an option for TrainSegmentationNetwork. Defines the patch size used in the network training."

RoundLength::usage =
"RoundLength is an option for TrainSegmentationNetwork. Defines how many batches will be seen during each training round."

RestartLearningCycle::usage =
"RestartLearningCycle is an option for TrainSegmentationNetwork. If set to True and continuing training from a previous run, the one-cycle
learning rate schedule (including its warmup) is restarted from 0 and fit to the remaining rounds, instead of resuming mid-cycle where the
previous run left off."


MaxMemorySize::usage = 
"MaxMemorySize is an option for SegmentData and ApplySegmentationNetwork. Defines the maximum memory a patch can use in GB.
Automatic uses 32 GB for the CPU and 6 GB for the GPU.
Lower values give more and smaller patches, which is slower but can recover a missed muscle."

SegmentationDimension::usage = 
"SegmentationDimension is an option for SegmentData. The default value is \"3D\" but can also be set to \"2D\" to used 2D slice by slice segmentation."

MirrorInference::usage = 
"MirrorInference is an option for SegmentData and ApplySegmentationNetwork. If True the network is also applied to the left-right mirrored data
and the class probabilities of both are averaged. Doubles the network time. Only use for networks trained with flip augmentation."

DataPadding::usage = 
"DataPadding is an option for ApplySegmentationNetwork. Defines how much to pad the data patches in all directions."


SplitOverlap::usage = 
"SplitOverlap is an option of SplitDataForSegmentation. Has to be a value between 0 and 0.2 and defines how much the left
and right side overlap."


PatchNumber::usage = 
"PatchNumber is an option for DataToPatches. Can be an integer value >= 0. The larger the number the more overlap the patches have.
The minimal number of patches in each direction is calculated, and then for each dimension the given number is added."

PatchPadding::usage = 
"PatchPadding is an option for DataToPatches. Can be an integer value >= 0. It pads the chosen patch size with the given number."


LabelTag::usage = 
"LabelTag is an option for PrepareTrainingData. It defines the tag used in the filenames of the label data."

DataTag::usage = 
"DataTag is an option for PrepareTrainingData. It defines the tag used in the filenames of the data."

OutputTag::usage = 
"OutputTag is an option for PrepareTrainingData. It defines the tag that will be added to the output training data."

InputLabels::usage = 
"InputLabels is an option for PrepareTrainingData. Can be set to a list of integers corresponding to the labels to be used from the given segmentation."

OutputLabels::usage = 
"OutputLabels is an option for PrepareTrainingData. Can be set to a list of integers. The used label number will be replaced by these numbers."

TestRun::usage = 
"TestRun is an option for PrepareTrainingData. If set to True the data is not saved only analyzed."

CleanUpSegmentations::usage = 
"CleanUpSegmentations is an option for PrepareTrainingData. If set to True the segmentations are cleaned up by removing holes 
reducing to one volume and smoothing."

TrainVoxelSize::usage =
"TrainVoxelSize is an option for PrepareTrainingData. It defines the voxel size of the training data. When set to 
Automatic the voxel size is that of the data."

SegmentationsPerSlice::usage = 
"SegmentationsPerSlice is an option for PrepareTrainingData. It defines how many segmentations should be present in a slice 
for it to be used in the training data."


DistanceRange::usage =
"DistanceRange is an option for MakeDistanceMap. It defines the range of the distance map outside the segmentation in voxels.
Values can be Automatic, All, or a integer value. If All the distance map is calculated for the whole image. If 0 the 
distance map is only calculated inside the segmentation."


MuscleMapPythonEnvironment::usage =
"MuscleMapPythonEnvironment is the path to the conda environment of the MuscleMap installation. Fhe folder should contain the python.exe file."

MuscleMapPath::usage = 
"MuscleMapPath is the path to the MuscleMap code that is cloned from github and installed according to the muscle map readme."

MuscleMapLabels::usage =
"MuscleMapLabels is an option for RunMuscleMap. If False the MuscleMap labels are converted to the QMRITools \"MuscleLabels\" numbering. If True the original MuscleMap labels are returned."


(* ::Subsection::Closed:: *)
(*Error Messages*)


TrainSegmentationNetwork::net = "The net input is not \"Start\", a network, a network file, or a previous train folder."

TrainSegmentationNetwork::cont = "Could not find a previous network in the specified folder."

TrainSegmentationNetwork::inp = "The string input given is not a network file or a directory."

TrainSegmentationNetwork::itt = "Not enough iterations specified for training. Remaining iterations are less than 5."

TrainSegmentationNetwork::loss = "Unknown loss function should be one of {\"Dice\", \"MSD\", \"Tversky\", \"CE\", \"Jaccard\", \"Focal\", \"TopK\"."

TrainSegmentationNetwork::nofiles = "No training data files found."

TrainSegmentationNetwork::empty = "No training data files found in `1`, the folder is missing or empty and is skipped."

TrainSegmentationNetwork::nullbatch = "A producer link returned Null instead of a training batch."


SurfaceDistance::met = "Method `1` not recognized";


CompareSegmentations::met = "Method `1` not recognized, it should be one of `2`.";


ApplySegmentationNetwork::node = "The node ``` is not part of the network"


SegmentData::net = "Could not load the `2` segmentation network for `1`."


ImportITKLabels::file = "`1` is not a file or a known asset."

ImportITKLabels::nolab = "`1` has no ITK-SNAP label lines."


RunMuscleMap::noEnv = "Could not automatically locate the MuscleMap conda environment in the usual conda locations. Specify \"PythonEnv\" explicitly.";

RunMuscleMap::noScript = "Could not automatically locate mm_segment.py via pip. Specify \"ScriptPath\" explicitly.";

RunMuscleMap::badEnv = "Python environment `1` does not exist.";

RunMuscleMap::badScript = "Script path `1` does not exist.";

RunMuscleMap::noOutFol = "Could not create output folder `1`.";

RunMuscleMap::runFail = "MuscleMap process failed with exit code `1`. See log: `2`.";

RunMuscleMap::noOutput = "MuscleMap ran successfully but expected output file `1` was not found.";

(* ::Section:: *)
(*Functions*)


Begin["`Private`"] 


(* ::Subsection::Closed:: *)
(*Locations and grouping*)


$BodyPositionClasses = {"LowerLegs", "Knee", "UpperLegs", "Hip", "Torso", "Shoulder", "HeadNeck"};


(*voxel size in mm assumed if none is given, rather too small than too big such that the ranges of the locations are not cut*)
$DefaultVoxelSize = {5., 1., 1.};


(*Offset is in mm and shifts the start and end of the slices found by the PositionClasses*)
$SegmentationLocations = <|
	"LowerLegs" -> <|"Net2D" -> "SegLegMuscle2D", "Net3D" -> "SegLegMuscle3D",
		"TrainLabels" -> "LegLowerTrainLabels", "PositionClasses" -> {"LowerLegs", "Knee"}, 
		"Offset" -> {0, 30}|>,
	"UpperLegs" -> <|"Net2D" -> "SegThighMuscle2D", "Net3D" -> "SegThighMuscle3D",
		"TrainLabels" -> "LegUpperTrainLabels", "PositionClasses" -> {"Knee", "UpperLegs"}, 
		"Offset" -> {-30, 210}|>,
	"Hip" -> <|"Net2D" -> "SegHipMuscle2D", "Net3D" -> "SegHipMuscle3D",
		"TrainLabels" -> "HipTrainLabels", "PositionClasses" -> {"Hip", "Torso"}, 
		"Offset" -> {-150, 30}|>,
	"Torso" -> <|"Net2D" -> Missing["NotImplemented"], "Net3D" -> Missing["NotImplemented"],
		"TrainLabels" -> "TorsoTrainLabels", "PositionClasses" -> {"Hip", "Torso", "Shoulder"}, 
		"Offset" -> {-30, 0}|>,
	"Shoulder" -> <|"Net2D" -> "SegShoulderMuscle2D", "Net3D" -> "SegShoulderMuscle3D",
		"TrainLabels" -> "ShoulderTrainLabels", "PositionClasses" ->{"Torso", "Shoulder", "HeadNeck"}, 
		"Offset" -> {-30, 0}|>,
	"HeadNeck" -> <|"Net2D" -> Missing["NotImplemented"], "Net3D" -> Missing["NotImplemented"],
		"TrainLabels" -> "HeadNeckTrainLabels", "PositionClasses" -> {"Shoulder", "HeadNeck"}, 
		"Offset" -> {-30, 0}|>,
	"Arm" -> <|"Net2D" -> Missing["NotImplemented"], "Net3D" -> "SegArmMuscle3D",
		"TrainLabels" -> "ArmTrainLabels" (*no PositionClasses/Offset*)|>
|>;


$SegmentationGroups = <|
	(*output to full body labels*)
	"Body" -> <|"Locations" -> {"LowerLegs", "UpperLegs", "Hip", "Shoulder"}, "Split" -> "Auto",
		"Classify" -> "Position", "OutputLabels" -> "MuscleLabels"|>,
	"LegsBody" -> <|"Locations" -> {"LowerLegs", "UpperLegs"}, "Split" -> "Find",
		"Classify" -> "Position", "OutputLabels" -> "MuscleLabels"|>,
	"LegsHipBody" -> <|"Locations" -> {"LowerLegs", "UpperLegs", "Hip"}, "Split" -> "Find",
		"Classify" -> "Position", "OutputLabels" -> "MuscleLabels"|>,
	"HipBody" -> <|"Locations" -> {"UpperLegs", "Hip"}, "Split" -> "Auto",
		"Classify" -> "Position", "OutputLabels" -> "MuscleLabels"|>,
	"UpperLegsBody" -> <|"Locations" -> {"UpperLegs"}, "Split" -> "Find",
		"Classify" -> "Side",  "OutputLabels" -> "MuscleLabels"|>,
	"LowerLegsBody" -> <|"Locations" -> {"LowerLegs"}, "Split" -> "Find",
		"Classify" -> "Side",  "OutputLabels" -> "MuscleLabels"|>,
	"ShoulderBody" -> <|"Locations" -> {"Shoulder"}, "Split" -> "Auto",
		"Classify" -> "Side",  "OutputLabels" -> "MuscleLabels"|>,

	(*Output to legacy leg labels*)
	"Legs" -> <|"Locations" -> {"LowerLegs", "UpperLegs"}, "Split" -> "Find",
		"Classify" -> "Position", "OutputLabels" -> "MuscleLegLabels"|>,
	"LegsHip" -> <|"Locations" -> {"LowerLegs", "UpperLegs", "Hip"}, "Split" -> "Find",
		"Classify" -> "Position", "OutputLabels" -> "MuscleLegLabels"|>,
	"UpperLegs" -> <|"Locations" -> {"UpperLegs"}, "Split" -> "Find",
		"Classify" -> "Side",  "OutputLabels" -> "MuscleLegLabels"|>,
	"LowerLegs" -> <|"Locations" -> {"LowerLegs"}, "Split" -> "Find",
		"Classify" -> "Side",  "OutputLabels" -> "MuscleLegLabels"|>,
	"Hip" -> <|"Locations" -> {"Hip"}, "Split" -> "Auto",
		"Classify" -> "Side",  "OutputLabels" -> "MuscleLegLabels"|>,

	(*Output to legacy shoulder labels*)
	"Shoulder" -> <|"Locations" -> {"Shoulder"}, "Split" -> "Auto",
		"Classify" -> "Side",  "OutputLabels" -> "MuscleShoulderLabels"|>,

	(*Output to arm labels*)
	"Arm" -> <|"Locations" -> {"Arm"}, "Split" -> "Auto",
		"Classify" -> "None", "OutputLabels" -> "MuscleArmLabels"|>
|>;

$SegmentationLabels = Association[# -> $SegmentationGroups[#, "OutputLabels"]& /@ Keys[$SegmentationGroups]];


(*the networks, classifier and labels SegmentData uses for a group, for reporting in the output json*)
SegmentationInfo[what_, dim_] := Block[{grp, asset},
	grp = $SegmentationGroups[what];

	(*asset name with the file it resolves to, the file name holds the network version*)
	asset = If[StringQ[#], <|"Asset" -> #, "File" -> If[StringQ[#], FileNameTake[#], "missing"]&@GetAssetLocation[#]|>, "NotImplemented"]&;

	If[!AssociationQ[grp], <|"Group" -> what, "Error" -> "unknown segmentation group"|>,
		<|
			"Group" -> what, "Dimension" -> dim, "Locations" -> grp["Locations"], "Split" -> grp["Split"],
			"Classify" -> grp["Classify"], "Classifier" -> If[grp["Classify"] === "None", "None", asset["Body"]],
			"Networks" -> AssociationMap[asset[$SegmentationLocations[#, "Net" <> dim]]&, grp["Locations"]],
			"OutputLabels" -> grp["OutputLabels"]
		|>
	]
]


(* ::Subsection::Closed:: *)
(*CopyTrainedNetwork*)


CopyTrainedNetwork[file_, loc_] := CopyTrainedNetwork[file, loc, ""]

CopyTrainedNetwork[file_, loc_, dim_] := Block[{fileIn, fileOut, name},
	(*network file name for the location*)
	name = Switch[loc,
		"HeadNeck", "N1_HeadNeck_",
		"Shoulder", "N2_Shoulder_",
		"Torso", "N3_Torso_",
		"Hip", "N4_Hip_",
		"UpperLeg", "N5_UpperLeg_",
		"LowerLeg", "N6_LowerLeg_",
		"Arm", "N7_Arm_",
		"PosSide", "Body_Pos_Side",
		_, Return[$Failed]
	];
	fileOut = FileNameJoin[{First[PacletFind["QMRITools"]]["Location"], "NeuralNetworks", name <> dim <> ".wlnet"}];

	(*newest network in a folder or the given network file*)
	fileIn = Which[
		DirectoryQ[file], Last[SortBy[FileNames["*.wlnet", file], FileDate], $Failed],
		FileExtension[file] === "wlnet", file,
		True, $Failed
	];
	If[fileIn === $Failed, Return[$Failed]];
	CopyFile[fileIn, fileOut, OverwriteTarget -> True]
]


(* ::Subsection::Closed:: *)
(*GetNeuralNet*)


SyntaxInformation[GetNeuralNet] = {"ArgumentsPattern" -> {_}};

(*allows for caching and clearing while GetNeuralNet remains protected*)
GetNeuralNet["Clear"] := (
	ClearAll[GetNeuralNetI];
	GetNeuralNetI[name_] := NeuralNetFunc[name]
)

GetNeuralNet[net : (_NetChain | _NetGraph)] := net

GetNeuralNet[name_?StringQ] := GetNeuralNetI[name]

GetNeuralNetI[name_] := NeuralNetFunc[name]

(*only a loaded network is cached, so a fixed network file is found without a restart*)
NeuralNetFunc[name_] := Block[{net},
	net = Which[
		FileExistsQ[name], Import[name],
		FileExistsQ[GetAssetLocation[name]], Import[GetAssetLocation[name]],
		True, $Failed
	];
	If[MatchQ[net, _NetGraph | _NetChain], GetNeuralNetI[name] = net, $Failed]
]


(* ::Subsection:: *)
(*Muscle Names*)


(* ::Subsubsection::Closed:: *)
(*ImportITKLabels*)


SyntaxInformation[ImportITKLabels] = {"ArgumentsPattern"->{_., _.}};

ImportITKLabels[x___]:=ImportITKLabelsI[x]

ImportITKLabelsI[] := ImportITKLabelsI["MuscleLegLabels"];

ImportITKLabelsI[file_]:=ImportITKLabelsI[file, "List"]

ImportITKLabelsI[file_, outType_] := Block[{fileL, lines, muscleNames, muscleLabels},
	fileL = If[FileExistsQ[file], file, GetAssetLocation[file]]; 
	If[fileL === $Failed, Return[Message[ImportITKLabels::file, file]; $Failed]];
	(*only lines that start with a label number and have a quoted name, the text is never evaluated*)
	lines = Select[Import[fileL, "Lines"], StringMatchQ[#, Whitespace ... ~~ DigitCharacter .. ~~ Whitespace ~~ ___ ~~ "\"" ~~ ___ ~~ "\"" ~~ ___] &];
	If[lines === {}, Return[Message[ImportITKLabels::nolab, fileL]; $Failed]];

	(*extract names, the last quoted text without numbers, and the label numbers*)
	muscleNames = StringRiffle[Capitalize[ToLowerCase[Select[StringSplit[Last[StringCases[#, "\"" ~~ n : Except["\""] ... ~~ "\"" :> n]]],
		! StringMatchQ[#, DigitCharacter ..] &]]], "_"] & /@ lines;
	muscleLabels = FromDigits[First[StringSplit[#]]] & /@ lines;

	(*output*)
	Switch[outType,
		"Labels", Thread[muscleLabels->muscleNames],
		"Names", Thread[muscleNames->muscleLabels],
		_, {muscleNames, muscleLabels}
	]
]


(* ::Subsubsection::Closed:: *)
(*MuscleLabelToName*)


SyntaxInformation[MuscleLabelToName] = {"ArgumentsPattern"->{_, _.}};

MuscleLabelToName[num_] := MuscleLabelToName[num, "MuscleLegLabels"]

MuscleLabelToName[num_, file_] := num /. ImportITKLabels[file, "Labels"]


(* ::Subsubsection::Closed:: *)
(*MuscleNameToLabel*)


SyntaxInformation[MuscleNameToLabel] = {"ArgumentsPattern"->{_, _.}};

MuscleNameToLabel[name_] := MuscleNameToLabel[name, "MuscleLegLabels"]

MuscleNameToLabel[name_, file_] := name /. ImportITKLabels[file, "Names"]


(* ::Subsection:: *)
(*ClassifyData*)


(* ::Subsubsection::Closed:: *)
(*ClassifyData*)


Options[ClassifyData] = {
	TargetDevice -> "CPU",
	Monitor -> False
};


SyntaxInformation[ClassifyData] = {"ArgumentsPattern" -> {_, _, OptionsPattern[]}};

ClassifyData[dat_?ArrayQ, met_, opts:OptionsPattern[]] := ClassifyData[{dat, $DefaultVoxelSize}, met, opts]

ClassifyData[{dat_?ArrayQ, vox_?VectorQ}, met_, opts:OptionsPattern[]] := ClassifyData[{dat, vox, 
	Mask[NormalizeData[dat], 10, MaskSmoothing -> True, MaskClosing -> 5, SmoothIterations -> 1]}, met, opts]

ClassifyData[{dat_?ArrayQ, vox_?VectorQ, mask_?ArrayQ}, met_, OptionsPattern[]] := Block[{
		dev, mon, net, imSize, ims, class, side
	},

	dev = OptionValue[TargetDevice];
	mon = OptionValue[Monitor];

	(*get the network*)
	net = GetNeuralNet["Body"];
	If[net === $Failed, Return[$Failed]];
	imSize = NetDimensions[NetReplacePart[net, "Input"->None], "Input"][[2;;]];

	(*convert data*)
	ims = MakeClassifyImage[MaskData[dat, mask], ImageSize -> imSize];

	(*perform classification*)
	class = net[ims, TargetDevice -> dev];
	side = Last@Keys@Sort@Counts@class["Side"];
	Switch[met,
		"Side", side,
		"Body", {side, FindBodyPos[class["Position"], mon, False, First@vox]},
		_, class
	]
]


(* ::Subsubsection::Closed:: *)
(*FindLegPos*)


FindBodyPos[class_] := FindBodyPos[class, False, False]

FindBodyPos[class_, mon_]:=FindBodyPos[class, mon, False]

FindBodyPos[class_, mon_, debug_] := FindBodyPos[class, mon, debug, First@$DefaultVoxelSize]

FindBodyPos[class_, mon_, debug_, thick_] := Block[{selection, locations, locationsR, len, classI, classN, n, xVars, eVars, dVars,
	pad, x, e, d, cons, sol, classF, offset, what, lab, pos, found, classIn, plot},

	(*pull per-location classifier ranges and offsets from the central location table*)
	locations = Thread[Range[Length[$BodyPositionClasses]] -> $BodyPositionClasses];
	locationsR = Reverse /@ locations;

	(*legacy networks classify as "Lower"/"Upper" instead of "LowerLegs"/"UpperLegs"*)
	classIn = class /. {"Lower" -> "LowerLegs", "Upper" -> "UpperLegs"};

	len = Length@classIn;
	pad = Max[{5, Round[0.05 len]}];

	(*create a smoothed and padded list of label numbers*)
	classI = Round@MedianFilter[classIn /. locationsR, 1];
	(*classI = Round[classIn /. locationsR];*)
	classN = Round@MedianFilter[ArrayPad[ArrayPad[classI, {pad, 0}, Min[classI]], {0, pad}, Max[classI]], 1];
	(*classN = Round@ArrayPad[ArrayPad[classI, {pad, 0}, Min[classI]], {0, pad}, Max[classI]];*)
	n = Length[classN];

	(*define the model parameters*)
	xVars = Table[x[i], {i, n}]; (*solution at each position*)
	dVars = Table[d[i], {i, n - 1}]; (*jump indicators*)
	eVars = Table[e[i], {i, n}]; (*error between data and solution*)

	(*largest gap-free run of observed labels; the fit is confined to it*)
	(*best = MaximalBy[Split[Sort@DeleteDuplicates[classN], #2 - #1 == 1 &], Length][[1]];*)

	(*define the fit constrains*)
	cons = Join[
		(*define start and end and keep all x within the trusted run*)
		Table[Min[classN] <= x[i] <= Max[classN], {i, n}],
		(*{x[1] == Min[best], x[n] == Max[best]},
		Table[Min[best] <= x[i] <= Max[best], {i, n - 1}],*)
		
		(*define jumps and force them between 0 and 1, and at most one jump within 4 slices*)
		Table[x[i + 1] - x[i] == d[i], {i, n - 1}],
		Table[0 <= d[i] <= 1, {i, n - 1}],
		Table[Total[dVars[[i ;; i + 2]]] <= 1, {i, n - 1 - 2}],

		(*define the minimization error (L1) at each point*)
		Table[x[i] - classN[[i]] <= e[i], {i, n}],
		Table[classN[[i]] - x[i] <= e[i], {i, n}]
	];

	(*perform the fitting where everything should be integers*)
	sol = LinearOptimization[Total[eVars], cons, (Join[xVars, eVars, dVars] \[Element] Integers)];
	classF = ArrayPad[xVars /. sol, {-pad, -pad}];

	If[debug, 
		plot = Show[ListPlot[classI, PlotStyle->PointSize[Large]],ListLinePlot[classF, PlotStyle->Red]];
		MonitorFunction[plot, "Fit"];
	];

	(*figure out which slices belong to which body pos*)
	selection = Select[{#, $SegmentationLocations[#, "PositionClasses"]}& /@ Keys[$SegmentationLocations], ListQ[Last[#]] &];
	(*offsets are in mm, convert to slices*)
	offset = Round[$SegmentationLocations[#, "Offset"] / thick]&;

	(*classes actually found*)
	found = DeleteDuplicates[classF] /. locations;
	what = Select[(
		{lab, pos} = #;
		pos = pos /. locationsR;
		pos = Flatten[Position[classF /. Append[Thread[pos -> 1], _Integer -> 0], 1]];
		pos = If[pos =!= {} && MemberQ[found, lab], Clip[pos[[{1, -1}]] + offset[lab], {1, len}], {}];
		{lab, pos}
	) & /@ selection, #[[2]] =!= {} &];

	If[mon, MonitorFunction[Row[{found, Column@what}, " | "], "Found locations:"]];

	what
]


(* ::Subsection:: *)
(*Data Patching*)


(* ::Subsubsection::Closed:: *)
(*PatchesToData*)


SyntaxInformation[PatchesToData] = {"ArgumentsPattern" -> {_, _, _., _.}};

PatchesToData[patches_, location_] := PatchesToData[patches, location, Max /@ Transpose[location[[All, All, 2]]], {}]

PatchesToData[patches_, location_, dim : {_?IntegerQ, _?IntegerQ, _?IntegerQ}] := PatchesToData[patches, location, dim, {}]

PatchesToData[patches_, location_, dim : {_?IntegerQ, _?IntegerQ, _?IntegerQ}, labs_?ListQ] := Block[{
		zero, seg, lab, pos, si, pi
	},

	If[labs === {},
		(*no labs given, assuming normal data*)
		AveragePatches[patches, location, dim]
		,
		(*labs given, assuming segmentations*)
		{seg, lab} = Transpose[SplitSegmentations /@ patches];
		seg = Transpose /@ seg;
		zero = SparseArray[{}, dim];

		(*get the positions for each expected label*)
		pos = Position[lab, #]& /@ labs;

		(*make the segmentation for each expected label*)
		seg = Table[If[p === {}, zero,
			si = seg[[##]] & @@ # & /@ p;
			pi = location[[#]] & /@ p[[All, 1]];
			Unitize[PatchesToDataI[si, pi, dim]]
		], {p, pos}];

		(*only keep the largest connected segmentation*) 
		seg = Transpose[SmoothMask[#, MaskComponents -> 1, 
			MaskClosing -> False, SmoothIterations -> 0] &/@ seg];

		(*if needed remove the overlap and merge*)
		If[MinMax[seg] =!= {0, 0}, seg = RemoveMaskOverlaps@seg];
		MergeSegmentations[seg, labs]
	]
]


AveragePatches[data_, loc_, dim_] := Block[{sum, num, part, zRan, yRan, xRan},
	sum = num = ConstantArray[0., dim];
	Do[
		(*clip the patch to its range, it can be padded with 0s on the right side*)
		{zRan, yRan, xRan} = Span @@@ loc[[pat]];
		part = Take[ToPackedArray@N@Normal@data[[pat]], Sequence @@ (loc[[pat, All, 2]] - loc[[pat, All, 1]] + 1)];
		(*add the values and count the patches that have a value*)
		sum[[zRan, yRan, xRan]] += part;
		num[[zRan, yRan, xRan]] += Unitize[part];
	, {pat, Length[loc]}];
	sum / Clip[num, {1., N@Length[loc]}]
]


PatchesToDataI[data_, loc_?MatrixQ, dim_] := Block[{dat}, 
	dat = SparseArray[{}, dim];
	(*with patch creation data can be padded with 0s on right side therefore clip here to bounds*)
	dat[[loc[[1, 1]] ;; loc[[1, 2]], loc[[2, 1]] ;; loc[[2, 2]], loc[[3, 1]] ;; loc[[3, 2]]]] = 
		data[[
			1 ;; loc[[1, 2]] - loc[[1, 1]] + 1, 
			1 ;; loc[[2, 2]] - loc[[2, 1]] + 1, 
			1 ;; loc[[3, 2]] - loc[[3, 1]] + 1
		]]; 
	dat
]


PatchesToDataI[data_, loc_?ArrayQ, dim_] := Block[{dat, wt},
	If[Length@data === 1,
		PatchesToDataI[data[[1]], loc[[1]], dim],
		dat = MapThread[PatchesToDataI[#1, #2, dim] &, {data, loc}];
		wt = N@Total@Unitize@dat;
		dat = N@Total@dat;
		SparseArray[dat["ExplicitPositions"] -> dat["ExplicitValues"] / wt["ExplicitValues"], dim]
	]
]


(* ::Subsubsection::Closed:: *)
(*DataToPatches*)


Options[DataToPatches] = {
	PatchNumber -> 0, 
	PatchPadding -> 0
}


SyntaxInformation[DataToPatches] = {"ArgumentsPattern" -> {_, _, _., OptionsPattern[]}};

DataToPatches[dat_, patch:{_?IntegerQ, _?IntegerQ, _?IntegerQ}, opts:OptionsPattern[]] := DataToPatches[dat, patch, "All", opts] 

DataToPatches[dat_, patch:{_?IntegerQ, _?IntegerQ, _?IntegerQ}, pts:{{{_,_},{_,_},{_,_}}..}] := {GetPatch[dat, patch, pts], pts}

DataToPatches[dat_, pts:{{{_,_},{_,_},{_,_}}..}] := {GetPatch[dat, pts], pts}

DataToPatches[dat_, patch:{_?IntegerQ, _?IntegerQ, _?IntegerQ}, nPatch_, OptionsPattern[]] := Block[{
		patchOut, pts, nRan, pad
	},
	{nRan, pad} = OptionValue[{PatchNumber, PatchPadding}];
	If[Or @@ (#<=2 pad &/@ patch),
		$Failed,
		pts = GetPatchRanges[dat, patch, If[IntegerQ[nPatch], nPatch, "All"], {nRan, pad}];
		patchOut = GetPatch[dat, patch, pts];
		{patchOut, pts}
	]
] 


(* ::Subsubsection::Closed:: *)
(*GetPatch*)


GetPatch[dat_, pts:{{{_,_},{_,_},{_,_}}..}] := GetPatch[dat, #]&/@pts

GetPatch[dat_, {{i1_, i2_}, {j1_, j2_}, {k1_, k2_}}] := ToPackedArray@dat[[i1;;i2, j1;;j2, k1;;k2]]

GetPatch[dat_, patch:{_?IntegerQ, _?IntegerQ, _?IntegerQ}, pts:{{{_,_}, {_,_}, {_,_}}..}] := GetPatch[dat, patch, #]& /@ pts

GetPatch[dat_, patch:{_?IntegerQ, _?IntegerQ, _?IntegerQ}, {{i1_, i2_}, {j1_, j2_}, {k1_, k2_}}] := ToPackedArray[
	PadRight[dat[[i1;;i2, j1;;j2, k1;;k2]], patch, 0.]]


(* ::Subsubsection::Closed:: *)
(*GetPatchRanges*)


GetPatchRanges[dat_, patch_, nPatch_, {nRan_, pad_}] := Block[{pts},
	pts = GetPatchRangeI[Dimensions[dat], patch, {nRan, pad}];
	If[nPatch==="All", pts, RandomSample[pts, Min[{Length@pts, nPatch}]]]
]


GetPatchRangeI[datDim_?ListQ, patchDim_?ListQ, {nr_, pad_}] := Tuples@MapThread[GetPatchRangeI[#1,#2, {nr, pad}]&, {datDim, patchDim}]

GetPatchRangeI[dim_?IntegerQ, patch_?IntegerQ, {nr_, pad_}] := Block[{i,st},
	i = Ceiling[(dim - 2 pad)/(patch - 2 pad)] + nr;
	If[!(dim > patch && i > 1),
		{{1,dim}},
		st = Round[Range[0, 1, 1./(i - 1)](dim - patch)];
		Thread[{st + 1, st + patch}]
	]
]


(* ::Subsection:: *)
(*SegmentData*)


(* ::Subsubsection::Closed:: *)
(*SetMXenvironment*)


SetMXenvironment[what_]:=SetEnvironment[Switch[what,
	"StartSegment",
	{
		"MXNET_CUDNN_AUTOTUNE_DEFAULT" -> "0",
		"MXNET_GPU_MEM_POOL_TYPE" -> "Unpooled",
		"MXNET_CUDA_ALLOW_TENSOR_CORE" -> "1",
		"MXNET_CUDA_TENSOR_OP_MATH_ALLOW_CONVERSION" -> "0",
		"MXNET_CPU_WORKER_NTHREADS" -> ToString[Round[$ProcessorCount/4]],
		"OMP_NUM_THREADS" -> ToString[$ProcessorCount]
	},
	"StartTrain",
	{
		"MXNET_CUDNN_AUTOTUNE_DEFAULT" -> "1",
		"MXNET_GPU_MEM_POOL_TYPE" -> "Round",
		"MXNET_CUDA_ALLOW_TENSOR_CORE" -> "1",
		"MXNET_BACKWARD_DO_MIRROR" -> "0",
		"MXNET_CUDA_TENSOR_OP_MATH_ALLOW_CONVERSION" -> "1",
		"MXNET_CPU_WORKER_NTHREADS" -> ToString[$ProcessorCount],
		"OMP_NUM_THREADS" -> ToString[$ProcessorCount]
	},
	"Reset",
	{
		"MXNET_CUDNN_AUTOTUNE_DEFAULT" -> "1",
		"MXNET_GPU_MEM_POOL_TYPE" -> "Unpooled",
		"MXNET_CUDA_ALLOW_TENSOR_CORE" -> "1",
		"MXNET_CUDA_TENSOR_OP_MATH_ALLOW_CONVERSION" -> "0",
		"MXNET_CPU_WORKER_NTHREADS" -> "1",
		"OMP_NUM_THREADS" -> "1"
	}
]];


(* ::Subsubsection::Closed:: *)
(*SegmentData*)


Options[SegmentData] = {
	TargetDevice -> "CPU",
	MaxMemorySize->Automatic,
	SegmentationDimension -> "3D",
	NetworkOutput -> "Segmentation",
	MirrorInference -> False,
	Monitor->False
};

SyntaxInformation[SegmentData] = {"ArgumentsPattern" -> {_, _., OptionsPattern[]}};

SegmentData[datI_, opts:OptionsPattern[]] := SegmentData[{datI, {1, 1, 1}}, "Body", opts] 

SegmentData[datI_, what_?StringQ, opts:OptionsPattern[]] := SegmentData[{datI, {1, 1, 1}}, what, opts] 

SegmentData[datI_, vox_?VectorQ, opts:OptionsPattern[]] := SegmentData[{datI, vox}, "Body", opts]

SegmentData[{datI_, vox_?VectorQ}, opts:OptionsPattern[]] := SegmentData[{datI, vox}, "Body", opts]

SegmentData[datI_, vox_?VectorQ, what_?StringQ, opts:OptionsPattern[]] := SegmentData[{datI, vox}, what, opts]

SegmentData[{datI_, vox_?VectorQ}, what_?StringQ, OptionsPattern[]] := Block[{
		dev, max, mon, patch, pts, dim ,loc, net, seg, all, data, mask, conf, dimR, crop,
		time, timeAll, monO, sDim, dimI, rescale, labs, netOut, bothOut, mirror, GetNetwork
	},

	SetMXenvironment["StartSegment"];

	timeAll = First@AbsoluteTiming[
		{dev, max, mon, sDim, netOut, mirror} = OptionValue[{TargetDevice, MaxMemorySize, Monitor,
			SegmentationDimension, NetworkOutput, MirrorInference}];
		sDim = If[MemberQ[{"2D", "3D"}, sDim], sDim, "2D"];
		bothOut = netOut === "Both";
		netOut = If[bothOut, "Both", "Segmentation"];
		monO = mon;
		mon = If[mon, MonitorFunction, List];

		mon["--------------------"];
		mon[what, "Segmenting location:"];
		mon[Dimensions@datI, "Analyzing the data with dimensions:"];
		data = Switch[ArrayDepth[datI], 4, datI[[All,1]], _, datI];
		dimI = Dimensions@data;

		time = First@AbsoluteTiming[
			(*figure out if the data needs rescaling*)
			rescale = If[vox =!= {1, 1, 1}, N@{vox, 
				If[sDim === "2D", {vox[[1]], 1.5, 1.5}, {6., 1.5, 1.5}]
			}, Automatic];

			If[rescale =!= Automatic && rescale[[1]]=!=rescale[[2]],
				data = RescaleData[data, rescale, InterpolationOrder -> 1];
				mon[Dimensions@data, "Data is rescaled to:"]];
			dimR = Dimensions@data;

			(*mask and crop the data*)
			mask = Mask[NormalizeData[data], 10, MaskSmoothing -> True, MaskClosing -> 5];
			data = MaskData[data, mask];
			{data, crop} = AutoCropData[data];

			(*split the data in anatomical based patches for segmentation*)
			{{patch, pts, dim}, loc} = SplitDataForSegmentation[
				{data, If[rescale === Automatic, 
					$DefaultVoxelSize, 
					rescale[[2]]
				], ApplyCrop[mask, crop]}, what, Monitor -> monO, TargetDevice -> dev];

			(*check if the network is correct*)
			GetNetwork[loc_, sDim_] := Lookup[$SegmentationLocations[loc], "Net"<>sDim, $Failed];
			(*check if the networks of the found locations can be loaded*)
			net = Select[DeleteDuplicates[loc[[All, 1]]], 
				!MatchQ[GetNeuralNet[GetNetwork[#, sDim]], _NetGraph | _NetChain]&];
		];

		mon["--------------------"];
		mon[Round[time, .1], "Total time for preparation [s]: "];
		mon["--------------------"];
		mon[Column@Thread[{loc, Dimensions/@ patch}], 
			"Segmenting \""<>what<>"\" locations with dimensions:"];

		If[net =!= {},
			Message[SegmentData::net, StringRiffle[net, ", "], sDim];
			SetMXenvironment["Reset"];
			Return[$Failed, Block]
		];

		(*the confidence is also needed if parts can overlap*)
		If[Length[loc] > 1, netOut = "Both"];

		(*Perform the segmentation*)
		time = First@AbsoluteTiming[
			{seg, conf} = Transpose[MapThread[(
				net = GetNetwork[#2[[1]], sDim];
				mon["--------------------"];
				mon[{#2, net}, "Performing segmentation for: "];
				seg = ApplySegmentationNetwork[#1, net, TargetDevice -> dev,
					MaxMemorySize -> max, Monitor -> monO, NetworkOutput -> netOut,
					MirrorInference -> mirror];
				{seg, conf} = If[netOut === "Both", seg, {seg, 0 seg}];
				seg = ReplaceLabels[seg, #2, what];
				{seg, conf}
			) &, {patch, loc}]]];
		mon["--------------------"];
		mon[Round[time, .1], "Total time for segmentations [s]: "];
		mon["--------------------"];

		time = First@AbsoluteTiming[
			(*where parts overlap keep the most certain label*)
			If[Length[loc] > 1, {seg, conf} = KeepMostCertain[seg, conf, pts, dim]];

			(*Merge all segmentations for all expected labels*)
			labs = GetSegmentationLabels /@ seg;
			all = Select[Sort[DeleteDuplicates[Flatten[labs]]], IntegerQ];
			mon[Column[labs], "Putting together the segmentations with labels: "];

			(*after this only one cluster per label remains*)
			seg = ReverseCrop[PatchesToData[seg, pts, dim, all], dimR, crop];
			If[bothOut, conf = ReverseCrop[PatchesToData[conf, pts, dim], dimR, crop]];

			If[rescale =!= Automatic && rescale[[1]] =!= rescale[[2]],
				seg = RescaleSegmentation[seg, dimI];
				If[bothOut, conf = RescaleData[conf, dimI, InterpolationOrder -> 1]];
			];
		];

		mon[Round[time, .1], "Total time for final evaluation [s]: "];
		mon["--------------------"];
	];

	SetMXenvironment["Reset"];
	mon[Round[timeAll, .1], "Total evaluation time [s]: "];
	mon["--------------------"];

	If[bothOut, {seg, conf}, seg]
]


(* ::Subsubsection::Closed:: *)
(*KeepMostCertain*)


KeepMostCertain[seg_, conf_, pts_, dim_] := Block[{best, cer, rng},
	(*integer confidence of the labels only, background does not compete*)
	cer = MapThread[Round[1000 Normal[#1]] Unitize[Normal[#2]]&, {conf, seg}];
	rng = Apply[Span, pts, {2}];

	(*highest confidence of all parts per voxel*)
	best = ConstantArray[0, dim];
	Do[With[{r = Sequence @@ rng[[i]]},
		best[[r]] += Ramp[cer[[i]] - best[[r]]]
	], {i, Length[cer]}];

	(*remove labels that are less certain and their confidence, with equal confidence both are kept*)
	Transpose@MapThread[With[{keep = UnitStep[#3 - best[[Sequence @@ #4]]]}, 
		{#1 keep, #2 keep}]&, {seg, conf, cer, rng}]
]


(* ::Subsubsection::Closed:: *)
(*ReplaceLabels*)


ReplaceLabels[seg_, locI_, what_] := Block[{
		loc, side, labIn, fIn, fOut, labNam, labOut, labOutS
	},

	{loc, side} = locI;

	If[KeyExistsQ[$SegmentationLocations, loc] && Max[seg] > 1,

		(*which labels were used for training and output*)
		labIn = GetSegmentationLabels[seg];
		fIn = $SegmentationLocations[loc, "TrainLabels"];
		fOut = $SegmentationGroups[what, "OutputLabels"];

		(*some labels have side encoding some don't that is figured out here*)
		labNam = MuscleLabelToName[labIn, fIn];
		labOut = MuscleNameToLabel[labNam, fOut];
		labOutS = MuscleNameToLabel[(# <> "_" <> side & /@ labNam), fOut];
		labOut = Cases[Transpose[{labOut, labOutS}], _Integer, 2];

		(*Replace train labels with final labels*)
		ReplaceSegmentations[seg, labIn, labOut]
		,
		seg
	]
]


(* ::Subsubsection::Closed:: *)
(*SplitDataForSegmentation*)


Options[SplitDataForSegmentation] = {
	Monitor -> False,
	TargetDevice -> "CPU",
	SplitOverlap -> 0.05
};

SyntaxInformation[SplitDataForSegmentation] = {"ArgumentsPattern" -> {_, _., _., OptionsPattern[]}};

SplitDataForSegmentation[data_, seg_?ArrayQ, opt:OptionsPattern[]] := SplitDataForSegmentation[data, seg, "Legs", opt]

SplitDataForSegmentation[data_, seg_?ArrayQ, what_?StringQ, opt:OptionsPattern[]] := Block[{dat,pts,dim,loc, segPatch},
	{{dat, pts, dim}, loc} = SplitDataForSegmentation[data, what, opt];
	segPatch = GetPatch[seg, pts];
	{{dat, pts, dim}, {segPatch, pts, dim}, loc}
]

SplitDataForSegmentation[data_, opt:OptionsPattern[]] := SplitDataForSegmentation[data, "Legs", opt]

SplitDataForSegmentation[data_?ArrayQ, what_?StringQ, opt:OptionsPattern[]] := SplitDataForSegmentation[{data, $DefaultVoxelSize}, what, opt]

SplitDataForSegmentation[{data_?ArrayQ, vox_?VectorQ, mask___?ArrayQ}, what_?StringQ, opt:OptionsPattern[]] := Block[{
		dim, whatSide, side, whatPos, dat, right, left, cut, pts, loc,
		monO, mon, overP, dev, over, locs, class
	},
	dim = Dimensions[data];
	{monO, dev, overP} = OptionValue[{Monitor, TargetDevice, SplitOverlap}];
	mon = If[monO, MonitorFunction, List];

	(*Based on the body location tag decide what to do with the classification*)
	class = Switch[$SegmentationGroups[what, "Classify"],
		"Position", ClassifyData[{data, vox, mask}, "Body", TargetDevice -> "CPU", Monitor -> monO],
		"Side", {ClassifyData[{data, vox, mask}, "Side", TargetDevice -> "CPU", Monitor -> monO], 
			{#, {1, dim[[1]]}}& /@ $SegmentationGroups[what, "Locations"]},
		"None", {"Both", {#, {1, dim[[1]]}}& /@ $SegmentationGroups[what, "Locations"]},
		_, $Failed
	];
	If[class === $Failed, Return[$Failed]];
	{whatSide, whatPos} = class;
	mon[whatSide, "Data contains sides: "];

	(*based on side cut data or propagate*)
	dat = Switch[whatSide,
		(*both sides which need to be split*)
		"Both",
		{cut, over} = Switch[$SegmentationGroups[what, "Split"],
			"Find", {FindMiddle[data], Round[0.5 overP Last@dim]},
			"Auto", Round[{0.5, overP} Last@dim],
			_, {$Failed, $Failed}
		];
		(*cut the data*)
		{right, left, cut} = CutData[data, {cut, over}];
		{{right, {"Right", {1, cut + over}}}, {left, {"Left", {cut + 1 - over, dim[[3]]}}}},

		(*only one side, no split*)
		_, {{data, {whatSide, {1, dim[[3]]}}}}
	];

	(*Select only the locations in that region and the correct position to be segmented*)
	locs = $SegmentationGroups[what, "Locations"];
	whatPos = Select[whatPos, MemberQ[locs, #[[1]]]&& #[[2,1]]=!=#[[2,2]]&];
	mon[whatPos[[All, 1]], "Selected positions \""<>what<>"\": "];

	(*loop over the locations and select the correct data*)
	dat = Flatten[Transpose[(
		{dat, side} = #;
		{dat[[#[[2,1]];;#[[2,2]]]], #, side} & /@ whatPos
	) & /@ dat], 1];

	(*output the selected data with the correct label and coordinates*)
	{dat, pts, loc} = Transpose[CropPart /@ dat];
	{{dat, pts, dim}, loc}
]


(* ::Subsubsection::Closed:: *)
(*CropPart*)


CropPart[{dat_, {loc_, {locStart_, locEnd_}}, {side_, {sideStart_, sideEnd_}}}] := Block[{data, crp},
	{data, crp} = AutoCropData[dat, CropPadding->0];
	{data, Partition[crp, 2] + {locStart-1, 0, sideStart-1}, {loc, side}}
]


(* ::Subsubsection::Closed:: *)
(*ApplySegmentationNetwork*)


Options[ApplySegmentationNetwork] = {
	TargetDevice->"CPU",
	DataPadding->0,
	MaxMemorySize->Automatic,
	Monitor->False,
	NetworkOutput->"Segmentation",
	MirrorInference->False
}

SyntaxInformation[ApplySegmentationNetwork] = {"ArgumentsPattern" -> {_, _, _., OptionsPattern[]}};

(*Apply segmentation network on folder of datasets*)
ApplySegmentationNetwork[inp_?(!(TensorQ[#, NumericQ] || StringQ[#])&), rest___] := Block[{
		dat, datFol, outFol, inLab, outLab, i, rule, files, seg, vox, im, in
	},
	(*Figure out what the input is *)
	in = Which[
		Length[inp] == 2, Which[
			VectorQ[inp, StringQ], {inp, {"data", "label_NN"}, 1},
			VectorQ[First@inp, StringQ] && VectorQ[Last@inp, StringQ], Append[inp, 1],
			VectorQ[First@inp, StringQ] && IntegerQ[Last@inp], {First@inp, {"data", "label_NN"}, Last@inp},
			True, $Failed
		],
		Length[inp] === 3, inp,
		True, $Failed
	];
	If[in === $Failed, Return[$Failed]];
	{{datFol, outFol}, {inLab, outLab}, i} = in;

	(*get the files from the input folder and define rule for output folder*)
	rule = {"_" <> inLab -> "_" <> outLab, datFol -> outFol};
	files = FileNames["*" <> inLab <> ".nii.gz", datFol][[i ;;]];

	(*loop over actual apply segment function for all files*)
	Table[EchoTiming[
		{dat, vox} = ImportNii[f];
		seg = ApplySegmentationNetwork[dat, rest];
		ExportNii[seg, vox, StringReplace[f, rule]];
		im = ImageResize[MakeChannelClassGrid[{dat}, seg, 5], 1200];
		Export[StringReplace[f, Flatten@{rule, ".nii.gz" -> ".png"}], im, "ColorMapLength" -> 256];
	, f], {f, files}]
]


(*Apply segmentation network on single dataset*)
ApplySegmentationNetwork[dat_, netI_, opt:OptionsPattern[]] := ApplySegmentationNetwork[dat, netI, "", opt]

ApplySegmentationNetwork[dat_, netI_, node_, OptionsPattern[]] := Block[{
		dev, pad , lim, data, crp, net, dim, time, nodes, mem, dimO, size,
		patch, pts, seg, mon, nClass, precision, normF,
		is2D, netOut, segRaw, conf, merge, mirror, applyNet
	},

	{dev, pad, lim, mon, netOut, mirror} = OptionValue[{TargetDevice, DataPadding, MaxMemorySize, Monitor,
		NetworkOutput, MirrorInference}];
	If[lim === Automatic, lim = If[dev==="CPU", 32, 6]];(*memory limit in GB*)
	mon = If[mon, MonitorFunction, List];

	precision = If[(dev=!="CPU") && ($OperatingSystem === "Windows"), "Mixed", "Real32"];

	data = Which[
		StringQ[dat], First@ImportNii[dat], 
		TensorQ[{dat}, NumericQ], If[First@Dimensions@dat===1, First@dat, dat],
		True, Return[$Failed]
	];
	If[ArrayDepth[data] === 4, data = data[[All, 1]]];

	net = GetNeuralNet[netI];

	If[net===$Failed, $Failed,
		time = First@AbsoluteTiming[
			(*crop and pad the data*)
			dimO = Dimensions@data;
			{data, crp} = AutoCropData[data, CropPadding->0];
			data = N@ArrayPad[data, pad, 0.];
			dim = Dimensions[data];

			(*calculate the patch size for the data *)
			is2D = Length[Rest[NetDimensions[net, "Input"]]] === 2;
			{mem, size} = FindPatchDim[net, dim, lim, dev];
			mem = If[mem < 1, ToString[Round[1000 mem]] <> " MB", ToString[Round[mem, .1]] <> " GB"];

			(*create the network*)
			net = ChangeNetDimensions[net, "Dimensions" ->If[is2D, Rest@size, size]];
			nClass = NetDimensions[net,"Output"][[-1]];

			(*dataNormalization function*)
			normF = NormalizeData[#, NormalizeMethod -> "Uniform"]&;

			(*create the patches*)
			{patch, pts} = DataToPatches[data, size, PatchNumber -> 0, PatchPadding->pad];
			mon[{size, Length@patch}, "Patch size and created number of patches is:"];
			mon[mem, "Estimated memory need is:"];
			(*2D networks are trained on slices normalized one by one*)
			patch = If[is2D, (normF[{#}]& /@ #)& /@ patch, {normF[#]}&/@patch];
		];
		mon[Round[time, .1], "Time for network preparation [s]: "];

		(*perform the segmentation*)
		If[node==="",
			(*reverses all the padding and cropping and merges the patches, labs={} averages instead of merging labeled components*)
			merge[p_, labs_:{}] := ReverseCrop[ArrayPad[
				PatchesToData[ArrayPad[#, -pad] & /@ p, Map[# + {pad, -pad} &, pts, {2}], dim, labs], -pad
			], dimO, crp];

			applyNet[inp_] := net[inp, TargetDevice->dev, WorkingPrecision ->precision];

			time = First@AbsoluteTiming[
				(*actually perform the segmentation with the NN*)
				segRaw = If[mirror,
					(*average probabilities with those of the left-right mirrored data*)
					(Normal@applyNet[#] + Reverse[Normal@applyNet[Reverse[#, 4]], 3]) / 2.,
					applyNet[#]
				]& /@ patch;
				If[netOut === "Volume", seg = merge[segRaw]];
				If[MemberQ[{"Segmentation", "Both"}, netOut], seg = merge[ClassDecoder /@ segRaw, Range[nClass]]];
				If[MemberQ[{"Confidence", "Both"}, netOut], conf = merge[ClassConfidence /@ segRaw]];
			];
			If[MemberQ[{"Segmentation", "Both"}, netOut],
				mon[{Dimensions[seg], If[Max[seg]<1, {}, MinMax[GetSegmentationLabels[seg]]]}, 
					"Output segmentations dimensions and labels: "]];
			mon[Round[time, .1], "Time for segmentation [s]: "];

			,
			(*perform the segmentation on a specific node, check if node is part of the network*)
			nodes = DeleteDuplicates[Keys[Information[net, "Layers"]][[All, 1]]];
			If[!MemberQ[nodes, node],
				Message[ApplySegmentationNetwork::node, node];
				Return[$Failed]
				,
				seg = NetTake[net, node][{normF[First@patch]}, TargetDevice->dev, WorkingPrecision ->precision];
				If[Head[seg] === Association, seg = Last@seg];
				If[node == nodes[[-1]], seg = RotateDimensionsRight[seg]];
			];
		];

		(*give the output*)
		If[node==="", Switch[netOut, "Confidence", conf, "Both", {seg, conf}, _, seg], seg]
	]
]


(* ::Subsubsection::Closed:: *)
(*FindPatchDim*)


SyntaxInformation[FindPatchDim] = {"ArgumentsPattern" -> {_, _, _., _.}};

FindPatchDim[net_, dim_] := FindPatchDim[net, dim, 8]

FindPatchDim[net_, dim_, lim_] := FindPatchDim[net, dim, lim, "CPU"]

FindPatchDim[net_, dim_, lim_, dev_] := Block[{
		dz, dy, dx, inp, sz, sy, sx, base, out, rat, netMem, memFix, memScale, x, y, z,
		budget, zMin, zC, yMin, yC, xC, zMax, yMax, xMax
	},

	(*network memory and dimensions*)
	netMem = QuantityMagnitude[UnitConvert[Quantity[16. (
			Information[#, "ArraysTotalElementCount"] + 
			Total[Times @@@ Values[(Information[#, "OutputPorts"]["Output"]) & /@ Information[#, "Layers"]]]
		), "Bits"], "GB"]] &;
	inp = Rest[NetDimensions[net, "Input"]];

	If[Length[inp]===2,
		(*2D network*)
		inp = Rest[NetDimensions[net, "Input"]];
		{sy, sx} = inp / Rest[NetDimensions[net, "MinEncodingOut"]];

		(*make the images as big as possible*)
		out = {dim[[1]], Ceiling[dim[[2]], sy], Ceiling[dim[[3]], sx]};
		{Round[netMem[ChangeNetDimensions[net, "Dimensions" -> Rest@out]], .01], out}

		,
		(*3D network figure out net dimensions and allowed steps*)
		{dz, dy, dx} = inp;
		{sz, sy, sx} = inp / Rest[NetDimensions[net, "MinEncodingOut"]];
		out = {Ceiling[dim[[1]], sz], Ceiling[dim[[2]], sy], Ceiling[dim[[3]], sx]};
		rat = N[out[[2]] / out[[3]]];
		
		(*measured fixed memory in GB and scaling of the net memory*)
		{memFix, memScale} = If[dev === "CPU", {1., 1.15}, {1.1, 0.32}];

		(*figure out net memory and memory steps*)
		base = memScale netMem[net];
		budget = 0.9 lim - memFix;
		z = zMax = out[[1]];
		(*make sure largest of yx dims is used first*)
		{y, x} = {yMax, xMax} = If[rat > 1, out[[{2, 3}]], 
			{dy, dx} = {dx, dy}; {sy, sx} = {sx, sy}; out[[{3, 2}]]];

		(*first shrink z then y then x until fit in memory budget*)
		If[base (z y x) / (dz dy dx) > budget,
			(* stage 1: shrink z until it hits the thin limit *)
			zMin = Mean[{y, x}] / 4;
			zC = budget (dz dy dx) / (base y x);
			z = Clip[dz + sz Floor[(If[zC > zMin, Min[zC, zMax], zMin] - dz) / sz], {dz, zMax}];
			(* stage 2: if z was not enough shrink y until y / x hits 75% of initial ratio*)
			If[zC <= zMin,
				yMin = 0.75 x;
				yC = budget dz dy dx/(base z x);
				y = Clip[dy + sy Floor[(If[yC > yMin, Min[yC, yMax], yMin] - dy) / sy], {dy, yMax}];
				(* stage 3: shrink x as a last resort *)
				If[yC <= yMin,
					xC = budget dz dy dx/(base z y);
					x = Clip[dx + sx Floor[(xC - dx) / sx], {dx, xMax}];
				];
			];
		];

		out = If[rat > 1, {z, y, x}, {z, x, y}];
		{Round[memFix + base (z y x) / (dz dy dx), .1], out}
	]
]


(* ::Subsection:: *)
(*TrainSegmentationNetwork*)


(* ::Subsubsection::Closed:: *)
(*TrainSegmentationNetwork*)


Options[TrainSegmentationNetwork] = {
	LoadTrainingData -> True,
	TargetDevice -> "GPU",
	UseParallelKernels -> True,
	Monitor -> False,
	MonitorInterval -> 2,

	PatchSize -> {32, 96, 96},
	BatchSize -> 2,
	PatchesPerSet -> 1,
	MultiChannel -> False,
	AugmentData -> True,
	PadData-> False,
	MaskedPretraining -> False,
	
	RoundLength -> 256,
	MaxTrainingRounds -> 350,
	RestartLearningCycle -> False,

	BlockType -> "ResNet",
	NetworkArchitecture -> "UNet",
	ActivationType -> "GELU",
	NormalizationType -> "Instance",
	RescaleMethod -> "ConvS",
	CatenateMethod -> "Tot",

	NetworkDepth -> 5,
	DownsampleSchedule -> 2,
	SettingSchedule -> Automatic,
	FeatureSchedule -> 32,

	LossFunction -> All,
	DropoutRate -> 0.2,
	LearningRate -> 0.001,
	L2Regularization -> 0.0001,
	FreezeEncoderDepth -> None
}


SyntaxInformation[TrainSegmentationNetwork] = {"ArgumentsPattern" -> {{_, _}, _., OptionsPattern[]}};

TrainSegmentationNetwork[{inFol : (_?StringQ | {__?StringQ}), outFol_?StringQ}, opts : OptionsPattern[]] := TrainSegmentationNetwork[{inFol, outFol}, "Start", opts]

TrainSegmentationNetwork[{inFol : (_?StringQ | {__?StringQ}), outFol_?StringQ}, netCont_, opts : OptionsPattern[]] := Block[{
		netOpts, batch, roundLength, rounds, data, nChan, nClass, outName, ittString,
		patch, augment, netIn, ittTrain, testData, testVox, testSeg, im, patches, pLen, is2D,
		monitorFunction, netMon, netOut, trained, l2reg, pad, batchFunction, trainFunc, trainOpts, base,
		validation, files, file, loss, rep, learningRate, schedule, dims, tar, logFile, allOpts, parallel,
		nProducers, loadData, queueVars, produced, used, ready, activeProducers, trainingDone, index, 
		deadL, nullCount, nVal, makeVal, maxProducers, links, patchNClass, batchOptsSeq, producerStatus, 
		roundImage, freezeDepth, chanIn, lrMult, pretrain, testDataRaw, dispDat, testFile, 
		restartCycle, cycleRounds, cycleItt, valOut, makeTest, showRound
	},

	SetMXenvironment["StartTrain"];

	(*------------ Get all the configuration stuff -----------------*)

	(*getting all the options*)
	netOpts = Join[FilterRules[{opts}, Options@MakeUnet],
		FilterRules[Options@TrainSegmentationNetwork, Options@MakeUnet]];

	(*training settings*)
	{patch, patches, batch, roundLength, rounds, restartCycle} = OptionValue[
		{PatchSize, PatchesPerSet, BatchSize, RoundLength, MaxTrainingRounds, RestartLearningCycle}];
	freezeDepth = OptionValue[FreezeEncoderDepth];
	{loss, learningRate, l2reg} = OptionValue[{LossFunction, LearningRate, L2Regularization}];
	{rep, tar} = OptionValue[{MonitorInterval, TargetDevice}];
	{augment, pad, pretrain} = OptionValue[{AugmentData, PadData, MaskedPretraining}];

	(*False, True, "Parallel", or {True|"Parallel",n} to cap producer count*)
	parallel = OptionValue[UseParallelKernels];
	{parallel, maxProducers} = Which[
		parallel === True || parallel === "Parallel", {parallel, Automatic},
		MatchQ[parallel, {True | "Parallel", _Integer?Positive}], {First[parallel], Last[parallel]},
		True, {False, Automatic}
	];

	(*export the training settings*)
	allOpts = Options[TrainSegmentationNetwork][[All, 1]];
	allOpts = Association[Thread[allOpts->OptionValue[allOpts]]];
	Export[FileNameJoin[{outFol,FileBaseName[outFol]<>"_settings.txt"}], 
		KeyValueMap[ToString[#1] <> " -> " <> ToString[#2] &, allOpts], "List"];

	pLen = Length@patch;
	is2D = pLen===2;
	pad = If[NumberQ[pad] && !is2D, Round[pad], False];

	(*get the train data files*)
	files = Flatten[(
		file = FileNames["*.wxf", #];
		If[file === {}, Message[TrainSegmentationNetwork::empty, #]];
		file
	)& /@ Flatten[{inFol}]];
	If[files === {}, 
		Return[Message[TrainSegmentationNetwork::nofiles]; $Failed],
		MonitorFunction[Length@files, "Files for training: "];
	];

	(*------------ get the test data -----------------*)

	testDataRaw = Normal/@Import[First@files];
	outName = FileNameJoin[{outFol, Last[FileNameSplit[outFol]] <> "_" <> #}]&;
	testFile = outName["testSet.nii"];
	makeTest[] := (
		{testData, testVox} = MakeTestData[testDataRaw, 2, patch, pretrain];
		ExportNii[If[is2D, testData[[All, 1]], First@testData], testVox, testFile];
	);

	(*reuse the test set if present and matching, else make and export a new one*)
	If[FileExistsQ[testFile] || FileExistsQ[testFile <> ".gz"],
		{testData, testVox} = ImportNii[testFile, NiiMethod -> "dataTR"][[1 ;; 2]];
		testData = If[is2D, {#}& /@ testData, {testData}];
		If[(If[is2D, Dimensions[testData[[1, 1]]], Dimensions[testData[[1]]]]) =!= patch, makeTest[]],
		makeTest[]
	];

	(*------------ Define the network -----------------*)

	MonitorFunction[DateString[], "Preparing the network: "];

	(*network properties from test data, always single channel since 4D data trains on a random channel*)
	nChan = 1;
	(*background is 0 but for network its 1 so class +1, not self supervised pretraining*)
	nClass = If[pretrain, 1, Round[Max@testDataRaw[[2]] + 1]];

	(*netCont: a network, or a previous train folder*)
	{netIn, ittTrain} = Which[
		(*start with a clean network*)
		netCont === "Start",
		{MakeUnet[nChan, nClass, patch, Monitor->OptionValue[Monitor], Sequence@netOpts], 0},
		(*continue with given network*)
		Head@netCont === NetGraph,
		{netCont , 0},
		(*string can be different things*)
		StringQ[netCont],
		Which[
			(*is wlnet import and start*)
			FileExtension[netCont] === "wlnet",
			If[FileExistsQ[netCont], {Import[netCont], 0}, Return[$Failed]],
			(*is an output directory from previous training look for net*)
			DirectoryQ[netCont],
			netIn = FileNames["*_itt_*.wlnet", netCont];
			If[Length[netIn] > 0, 
				{Import@Last@netIn, ToExpression@Last@StringSplit[FileBaseName@Last@netIn, "_"]},
				Return[Message[TrainSegmentationNetwork::net];
					Message[TrainSegmentationNetwork::cont]; $Failed]
			],
			True, Return[Message[TrainSegmentationNetwork::net]; 
				Message[TrainSegmentationNetwork::inp]; $Failed]
		],
		True, Return[Message[TrainSegmentationNetwork::net]; $Failed]
	];

	(*quit if there are not enough rounds*)
	If[rounds - ittTrain < 5, Return[Message[TrainSegmentationNetwork::itt]; $Failed]];

	(*define and check the training loss function, self supervised pretraining only uses MSD and MAE*)
	loss = Which[
		pretrain, {"MSDM", "MAEM"},
		loss === All, {"Dice", "MSD", "Tversky" , "CE", "Jaccard", "Focal"},
		StringQ[loss], {loss},
		True, loss];
	If[!And @@ (MemberQ[{"Dice", "MSD", "MAE", "MSDM", "MAEM", "Tversky", "CE", "Jaccard", "Focal", "TopK"}, #] & /@ loss),
		Return[Message[TrainSegmentationNetwork::loss]; $Failed]];

	(*match dimensions, classes, and channels to the input*)
	chanIn = First@NetDimensions[netIn, "Input"];
	netIn = NetInitialize[ChangeNetDimensions[netIn,
		"Dimensions" -> patch, "Channels" -> nChan, "Classes" -> nClass],
		Method -> {"Kaiming", "Distribution" -> "Normal"}];

	(*freeze the pretrained encoder for transfer learning, only applies when continuing from an existing network*)
	lrMult = If[!(netCont =!= "Start" && freezeDepth =!= None), {},
		FreezeEncoderLayers[netIn, freezeDepth, chanIn === nChan]];
	MonitorFunction[NetSummary[netIn, "Mem"], "Network summary: "];

	(*define the network for training, only add the loss layers that are actually used*)
	netIn = AddLossLayer[netIn, loss];
	(*AddLossLayer nests the network under the "net" key, the frozen positions must follow*)
	lrMult = ({"net", #[[1]]} -> #[[2]]) & /@ lrMult;
	MonitorFunction[netIn, "Network is ready"];
	MonitorFunction["--------------------"];

	(*---------- Training functions ----------------*)

	(*Local functions*)
	ittString = "itt_" <> StringPadLeft[ToString[#], 4, "0"]&;
	roundImage[] := Column[{
		Style["Training Round: " <> ToString[ittTrain], Bold, Large],
		Image[im, ImageSize->{Automatic, 400}]
	}, Alignment -> Center];
	(*show the producer counts and the training figure*)
	showRound[] := (
		If[$Notebooks, SetOptions[$FrontEndSession, DynamicEvaluationTimeout -> 3600]];
		If[IntegerQ[activeProducers], PrintTemporary[Dynamic[producerStatus[False], UpdateInterval -> 1]]];
		PrintTemporary[Dynamic[roundImage[], TrackedSymbols :> {im}, UpdateInterval -> 30]];
	);

	(*Monitor function*)
	With[{mon = <|"outName" -> outName, "ittString" -> ittString, "testData" -> testData,
			"testVox" -> testVox, "nClass" -> nClass, "is2D" -> is2D, "pretrain" -> pretrain|>},
		monitorFunction = (
			ittTrain += rep;
			base = mon["outName"][mon["ittString"][#1]<>#2]&;
			netMon = NetExtract[#Net, "net"];
			(*net auto-batches the list of 2D slice examples*)
			testSeg = netMon[mon["testData"], TargetDevice -> "CPU"];
			If[!mon["pretrain"], testSeg = Ramp[ClassDecoder[testSeg]]];
			ExportNii[testSeg, mon["testVox"], base[ittTrain,".nii"]];
			(*transpose 2D to the {channel, slice, ...} shape the grid functions expect*)
			dispDat = If[mon["is2D"], Transpose@mon["testData"], mon["testData"]];
			(*pretraining shows corrupted vs reconstructed, otherwise the class overlay grid*)
			im = If[mon["pretrain"], ImageAssemble[{{MakeChannelGrid[dispDat, 3], MakeChannelGrid[{testSeg}, 3]}}],
				MakeChannelClassGrid[dispDat, {testSeg, {0, mon["nClass"]-1}}, 3]];
			Export[base[ittTrain,".png"], im, "ColorMapLength" -> 256];
			(*export network, delete the previous itt*)
			Export[base[ittTrain,".wlnet"], netMon];
			Quiet@DeleteFile[base[ittTrain-2 rep, ".wlnet"]];
		)&;
	];

	(*batch function*)
	patchNClass = {patch, nClass};
	batchOptsSeq = Sequence[PatchesPerSet -> patches, AugmentData -> augment, PadData -> pad, MaskedPretraining -> pretrain];
	With[{patch = patchNClass, batchOpts = batchOptsSeq},
		batchFunction[n_Integer] := batchFunction[<|"BatchSize" -> n|>];
		batchFunction[assoc_?AssociationQ] := GetTrainData[data, assoc["BatchSize"], patch, batchOpts];
	];

	(*RestartLearningCycle fits a fresh cycle to the remaining rounds instead of resuming mid-cycle*)
	{cycleRounds, cycleItt} = If[restartCycle, {rounds - ittTrain, 0}, {rounds, ittTrain}];
	schedule = OneCycleSchedule[roundLength / batch, cycleRounds, cycleItt];

	(*---------- Load the data ----------------*)

	MonitorFunction[DateString[], "Load the data and make validation: "];
	loadData = OptionValue[LoadTrainingData] === True;

	(*check if validation can be loaded if not do later*)
	nVal = Min[{50, Round[0.2 roundLength]}];
	makeVal = True;
	If[ittTrain > 0 && FileExistsQ[outName["validation.wxf"]],
		validation = Import[outName["validation.wxf"]];
		makeVal = Dimensions[validation[[1, 1, 1]]] =!= patch;
	];

	(*spin up producer kernels if needed*)
	If[parallel =!= False,
		{links, nProducers} = LaunchTrainingKernels[parallel, maxProducers];
		MonitorFunction[nProducers, "Producer kernels launched: "];
	];

	(*import all train data or train out of memory and create 20% of round as validation*)
	{data, valOut, dims} = LoadTrainData[parallel, files,
		{loadData, makeVal, nVal, batchFunction}, {links, nProducers, patchNClass, {batchOptsSeq}}];

	(*keep the disk-loaded validation set when a fresh one wasn't needed*)
	If[makeVal, validation = valOut; 
		Export[outName["validation.wxf"], validation]];

	(*data logging*)
	dims = If[loadData, MeanRange[#, 0] & /@ Transpose[dims], Missing["NotLoaded"]];
	MonitorFunction[Row[{Length@files, Length@validation, Column[dims]}, " / "], "Data / Validation / Dimensions: "];
	MonitorFunction["--------------------"];

	(*---------- Train the network ----------------*)

	MonitorFunction[DateString[], "Starting training: "];
	MonitorFunction[loss, "Using loss functions: "];

	(*make the train function*)
	logFile = File[outName[StringReplace[DateString["ISODateTime"], ":" | "-" -> ""] <> ".json"]];
	trainOpts = Sequence[
		ValidationSet -> validation, LossFunction -> loss,
		TargetDevice -> tar, WorkingPrecision -> "Mixed",
		MaxTrainingRounds -> rounds - ittTrain, BatchSize -> batch,
		LearningRateMultipliers -> lrMult,
		LearningRate -> learningRate, Method -> {"ADAM", "L2Regularization" -> l2reg,
			"LearningRateSchedule" -> schedule, "Beta1" -> 0.9, "Beta2" -> 0.998,
			"Epsilon" -> 10^-4, "GradientClipping" -> 1},
		TrainingProgressFunction -> {monitorFunction, "Interval" -> Quantity[rep, "Rounds"]},
		TrainingProgressReporting -> logFile];
	trainFunc = With[{netIn = netIn, roundLength = roundLength, trainOpts = trainOpts},
		NetTrain[netIn, {#, "RoundLength" -> roundLength}, All, trainOpts]&];

	(*export first itt*)
	ittTrain -= rep; monitorFunction[<|"Net"->netIn|>];

	(*shared producer/consumer status monitor - showReady hides the Ready row for the Link path, which has no ready array*)
	producerStatus[showReady_:True] := Grid[Join[{
			{Style["Active producers: " <> ToString[activeProducers], Bold], SpanFromLeft},
			Join[{Style["Produced:", Bold], Total[produced], " - "}, produced],
			Join[{Style["Used:", Bold], Total[used], " - "}, used]
		},
		If[showReady, {Join[{Style["Ready:", Bold], Count[ready, True], " - "}, Boole[ready]]}, {}]
	], Alignment -> Center];

	(*start training*)
	Switch[parallel,
		False,
			(*sequential monitor and train*)
			showRound[];
			trained = trainFunc[batchFunction];
		,
		True,
			activeProducers = nProducers;
			used = produced = nullCount = Table[0, nProducers];
			deadL = Table[False, nProducers];
			index = 0;

			(*activate every producer once - batchFunctionL already has patch/batchOpts baked in*)
			Table[With[{b = batch}, LinkWrite[links[[i]], Unevaluated[batchFunctionL[b]]]];
				produced[[i]]++; Pause[.1]; , {i, nProducers}];

			(*Monitor training and producing*)
			Pause[5]; (*give everything time to settle*)
			showRound[];

			(*train using the links as the batch source, always close the links after - trained or aborted*)
			CheckAbort[
				trained = trainFunc[GetFromBatchQueueL[links, nProducers, batch]&],
				LinkClose /@ links; Abort[]
			];

			(*Final producer feedback*)
			MonitorFunction[producerStatus[False]];
			LinkClose /@ links;
		,
		"Parallel",
			(*branch with parallel evaluation, first set all shared variables*)
			queueVars = Table["queue" <> ToString[i], {i, nProducers}];
			Clear /@ queueVars;
			Table[ToExpression[queueVars[[i]] <> " = {}"], {i, nProducers}];
			produced = used = Table[0, nProducers];
			ready = Table[False, nProducers];
			activeProducers = nProducers;
			trainingDone = False;
			index = 0;

			ToExpression["SetSharedVariable[" <> StringRiffle[queueVars, ","] <> "]"];
			SetSharedVariable[produced, used, ready, activeProducers,
				trainingDone, index, ittTrain, im];

			(*Monitor training and producing*)
			showRound[];

			(*launch and activate the producer and trainer*)
			trained = Last[WaitAll[GetKernels[nProducers, batch, batchFunction, trainFunc], 
				ProgressReporting -> False]];

			(*Final producer feedback*)
			MonitorFunction[producerStatus[]];
	];

	(*Finalize monitoring and training*)
	MonitorFunction[roundImage[]];
	MonitorFunction[DateString[], "Done training: "];
	SetMXenvironment["Reset"];

	(*---------- Export the network ----------------*)

	netOut = NetExtract[trained["TrainedNet"], "net"];
	Export[outName["trained.wxf"], trained];
	Export[outName["final.wlnet"], netOut];
	Export[outName["final.onnx"], netOut];
]


(* ::Subsubsection::Closed:: *)
(*MakeTestData*)


MakeTestData[data_, n_, patch_] := MakeTestData[data, n, patch, False]

MakeTestData[data_, n_, patch_, corrupt_?BooleanQ] := Block[{testData, len, sel, is2D, mask},
	testData = data[[1]];
	is2D = Length@patch===2;
	(*figure out how to treat multi channel data - for now just take the first volume*)
	If[ArrayDepth@testData === 4, testData = testData[[All, 1]]];

	(*crop the test data*)
	len = Length@testData;
	If[is2D,
		sel = If[len < 9, Range[len], Round[Range[1, len, len / 11]][[2 ;; -2]]];
		testData = First@AutoCropData[testData[[sel]]]
		,
		If[len > First@patch && Length@patch===3,
			sel = Range @@ Clip[Round[(Clip[Round[len/3 - (0.5 n) First@patch],
				{0, Infinity}] + {1, n First@patch})], {1, len}, {1, len}];
			testData = First@AutoCropData[testData[[sel]]]
		]
	];

	(*pad and normalize same as batch selection*)
	testData = If[is2D,
		{NormalizeData[PadToDimensions[#, patch], NormalizeMethod -> "Uniform"]}& /@ testData,
		{NormalizeData[PadToDimensions[testData, patch], NormalizeMethod -> "Uniform"]}
	];

	(*corrupt test data with a noise block for self-supervised pretraining monitoring*)
	If[corrupt,
		testData = If[is2D, testData[[All, 1]], First[testData]];
		mask = First@MakeBlockMask[Join[{Length[testData]}, patch[[-2 ;;]]], 1];
		testData = (1 - mask) testData + mask RandomReal[{0, 1}, Dimensions[testData]];
		testData = If[is2D, {#}& /@ testData, {testData}]
	];

	{testData, data[[3]]}
];


(* ::Subsubsection::Closed:: *)
(*FreezeEncoderLayers*)


SyntaxInformation[FreezeEncoderLayers] = {"ArgumentsPattern" -> {_, _., _.}};

FreezeEncoderLayers[net_] := FreezeEncoderLayers[net, 3]

FreezeEncoderLayers[net_, n_Integer] := FreezeEncoderLayers[net, n, True]

FreezeEncoderLayers[net_, n_Integer, includeStart_?BooleanQ] := Block[{nodes},
	nodes = Select[Keys[net[[All, 1]]], StringMatchQ[#, "enc_" ~~ DigitCharacter ..] &];
	(*keep only the first n encoder blocks*)
	nodes = Select[nodes, ToExpression[StringDelete[#, "enc_"]] <= n &];
	If[includeStart, nodes = Prepend[nodes, "start"]];
	Thread[nodes -> 0]
]


(* ::Subsubsection::Closed:: *)
(*OneCycleSchedule*)


OneCycleSchedule[br_, rounds_, ittTrain_] := With[{
		n = {0.15, 0.30, 0.95} rounds br,
		it = ittTrain br
	},
	OneCycleValue[#1 + it, n]&
]


(*warmup, plateau, then cosine decay*)
OneCycleValue[ti_, n_] := Which[
	ti < n[[1]], Rescale[Cos[Pi ti / n[[1]]], {1, -1}, {1./5, 1.}],
	ti < n[[2]], 1.,
	ti < n[[3]], Rescale[Cos[Pi (ti - n[[2]]) / (n[[3]] - n[[2]])], {1, -1}, {1., 1./10}],
	True, 1./10
]


(* ::Subsubsection::Closed:: *)
(*LaunchTrainingKernels*)


LaunchTrainingKernels[parallel_, maxProducers_:Automatic] := Switch[parallel,
	True,
	Block[{load, mx, context, nProducers, links, status, failed, dead},
		(*start the links*)
		nProducers = If[maxProducers === Automatic, $ProcessorCount, maxProducers];
		links = Table[LinkLaunch[First[$CommandLine] <> " -wstp"], nProducers];

		(*load the package/bootstrap per link, then drain that response before sending anything else*)
		load = QMRITools`GeneralTools`Private`PackageLoadContext[];
		mx = QMRITools`SegmentationTools`Private`SetMXenvironment;
		MonitorFunction[nProducers, "Starting link kernels: "];
		With[{l = load, m = mx}, LinkWrite[#, Unevaluated[
			Get[l];
			m["StartTrain"];
			SetSystemOptions["ParallelOptions" -> {"MKLThreadNumber" -> 4, "ParallelThreadNumber" -> 1}]
		]]& /@ links];
		ReadLinkL[#, 120]& /@ links;

		(*confirm QMRITools is actually available*)
		context = "QMRITools`SegmentationTools`";
		LinkWrite[#, Unevaluated[Context[GetTrainData]]]& /@ links;
		status = AssociationThread[links -> (ReadLinkL[#] === context & /@ links)];

		(*retry by waiting longer, not asking again - the original request may still be in flight*)
		failed = Keys[Select[status, ! # &]];
		If[failed =!= {},
			AssociateTo[status, Thread[failed -> (ReadLinkL[#, 120] === context & /@ failed)]];
			dead = Keys[Select[status, ! # &]];
			LinkClose /@ dead;
			status = KeyDrop[status, dead];
		];

		MonitorFunction[{Length@status, Values[status]}, "QMRITools context per link kernel: "];
		{Keys[status], Length[status]}
	],
	"Parallel",
	With[{
		setMX = SetMXenvironment,
			load = QMRITools`GeneralTools`Private`PackageLoadContext[]
		}, Block[{nKernels},
			(*restart the kernel pool clean, then load the package on every kernel*)
			CloseKernels[];
			nKernels = Length[If[maxProducers === Automatic,
				LaunchKernels[], LaunchKernels[maxProducers + 1]]];
			MonitorFunction[nKernels, "Starting parallel kernels: "];
			Quiet@ParallelEvaluate[
				Get[load]; setMX["StartTrain"];
				Quiet@System`SetSystemOptions["ParallelOptions" -> {"MKLThreadNumber" -> 4, "ParallelThreadNumber" -> 1}]
			, ProgressReporting -> False];
			{{}, nKernels - 1}
		]
	]
]


(* ::Subsubsection::Closed:: *)
(*ReadLinkL*)


ReadLinkL[link_, timeout_:60] := Block[{pkt, t0, $IterationLimit},
	$IterationLimit = Infinity; (*prevent recusrsion limit abort*)
	t0 = AbsoluteTime[];
	(*reads the next ReturnPacket from a link, discarding other packets in between*)
	While[True,
		If[AbsoluteTime[] - t0 > timeout, Return[$Failed]];
		If[LinkReadyQ[link],
			pkt = Check[LinkRead[link], $Failed];
			Switch[pkt,
				$Failed, Return[$Failed],
				_ReturnPacket, Return[First[pkt]],
				_, Null
			],
			Pause[0.02]
		]
	]
]


(* ::Subsubsection::Closed:: *)
(*LoadTrainData*)


LoadTrainData[parallel_, files_, {loadData_, makeVal_, nVal_, batchFunction_}, {links_, nProducers_, patchNClass_, batchOptsSeq_}] := Switch[parallel,
	(*normal sequential training*)
	False, Block[{data, dims},
		data = If[loadData, Import /@ files, files];
		dims = If[loadData, If[ArrayDepth[#] === 3,
			Dimensions[Transpose[{#}]], Dimensions[#]]& /@ data[[All, 1]], {}];
		{data, If[makeVal, batchFunction[nVal], {}], dims}
	],

	(*parallel training with link*)
	True, Block[{pFiles, dims, validation},
		pFiles = PartitionProducerFiles[files, nProducers];
		(*each link imports its own file share*)
		With[{ld = loadData}, MapThread[LinkWrite[#1, Unevaluated[
			data = If[ld, Import /@ #2, #2];
		]]&, {links, pFiles}]];
		ReadLinkL[#, 120]& /@ links;
		(*define the reusable batchFunctionL[n] per link, patch/batchOpts baked in once*)
		With[{p = patchNClass, bo = batchOptsSeq}, LinkWrite[#, Unevaluated[
			batchFunctionL[n_] := GetTrainData[data, n, p, Sequence @@ bo]
		]]& /@ links];
		ReadLinkL /@ links;

		(*dims step*)
		With[{ld = loadData}, LinkWrite[#, Unevaluated[
			If[ld, If[ArrayDepth[#] === 3, Dimensions[Transpose[{#}]], Dimensions[#]] & /@ data[[All, 1]], {}]
		]]& /@ links];
		dims = ReadLinkL /@ links;

		(*validation step - reuses batchFunctionL*)
		With[{mv = makeVal, nv = Round[nVal / nProducers]}, LinkWrite[#, Unevaluated[
			If[mv, batchFunctionL[nv], {}]
		]]& /@ links];
		validation = ReadLinkL /@ links;

		(*data stays on the links - only dims/validation come back*)
		{{}, Join @@ validation, Join @@ dims}
	],

	(*parallel training with parallel kernels*)
	"Parallel", Block[{pFiles, jobs, dims, validation},
		pFiles = PartitionProducerFiles[files, nProducers];
		DistributeDefinitions[pFiles, nProducers, nVal, batchFunction];
		(*one submit per worker that loads its own file share, plus one empty submit for the fitter kernel*)
		jobs = ParallelSubmit[
			data = If[loadData, Import /@ #, #];
			dims = If[loadData, If[ArrayDepth[#] === 3,
				Dimensions[Transpose[{#}]], Dimensions[#]] & /@ data[[All, 1]], {}];
			validation = If[makeVal, batchFunction[Round[nVal / nProducers]], {}];
			{dims, validation}
		]& /@ pFiles;
		(*wait for all workers, drop the empty fitter-kernel result*)
		{dims, validation} = Transpose[Most[WaitAll[Append[jobs, ParallelSubmit[{}]], ProgressReporting -> False]]];
		(*data stays on the workers - only dims/validation come back*)
		{{}, Join @@ validation, Join @@ dims}
	]
]


(* ::Subsubsection::Closed:: *)
(*PartitionProducerFiles*)


PartitionProducerFiles[files_, nP_] := Block[{pFiles},
	(*repeats the files so every worker gets at least 3, partitions, and logs the split*)
	pFiles = RandomSample[Flatten@Table[files, Ceiling[3 nP / Length[files]]]];
	pFiles = Table[pFiles[[i ;; ;; nP]], {i, nP}];
	MonitorFunction[Length /@ pFiles, "Files per kernel: "];
	pFiles
]


(* ::Subsubsection::Closed:: *)
(*GetFromBatchQueueL*)


GetFromBatchQueueL[links_, nP_, batch_] := Block[{startTime, link, result, reactivate},
	(*requests the next batch from the link just read*)
	reactivate[] := With[{b = batch}, LinkWrite[link, Unevaluated[batchFunctionL[b]]]];
	startTime = AbsoluteTime[];
	(*round-robin poll the links until one throws a result*)
	Catch[While[True, Do[
		index = Mod[index, nP] + 1;
		If[deadL[[index]], Continue[]];
		link = links[[index]];
		If[LinkReadyQ[link],
			result = ReadLinkL[link];
			Which[
				(*Null means GetTrainData failed - close after repeated failures*)
				result === Null,
					nullCount[[index]]++;
					If[nullCount[[index]] >= 10,
						Message[TrainSegmentationNetwork::nullbatch];
						LinkClose[link]; deadL[[index]] = True; activeProducers--,
						reactivate[]
					],
				result === $Failed,
					deadL[[index]] = True; activeProducers--,
				True,
					used[[index]]++;
					reactivate[];
					produced[[index]]++;
					Throw[result]
			]
		], {nP}];
		(*no producers left, or none delivered in time, give up*)
		If[activeProducers <= 0 || AbsoluteTime[] - startTime > 20, Abort[]];
		Pause[0.05]
	]]
]


(* ::Subsubsection::Closed:: *)
(*GetKernels*)


GetKernels[nProducers_, batch_, batchFunction_, trainFunc_] := Append[
	(*qi is spliced via With, not Block, since the remote kernel doesn't share master's dynamic scope*)
	With[{qi = #}, Block[{chunk}, ParallelSubmit[
		While[!trainingDone, If[ready[[qi]], Pause[0.1],
			chunk = batchFunction[batch];
			ToExpression["queue" <> ToString[qi] <> " = QMRITools`SegmentationTools`Private`chunk"];
			produced[[qi]]++;
			(*If[produced[[qi]]===1, Print["run: ",Dimensions/@ #& /@ ToExpression["queue" <> ToString[qi]]]];*)
			ready[[qi]] = True
		]];
		activeProducers--;
	]]]& /@ Range[nProducers]
	,
	(*the trainer kernel, sourcing batches by round-robin polling the queue slots*)
	ParallelSubmit[CheckAbort[First@{trainFunc[
		(*the batch function*)
		Block[{startTime},
			startTime = AbsoluteTime[];
			Catch[While[True, Do[
				index = Mod[index, nProducers] + 1;
				If[ready[[index]],
						used[[index]]++;
						(*If[used[[index]]===1, Print["Get: ",index," ",Dimensions/@ #& /@ ToExpression["queue" <> ToString[index]]]];*)
						ready[[index]] = False;
						Throw[ToExpression["queue" <> ToString[index]]]
				], {nProducers}];
				(*no producers left, or none delivered enough new data in time, give up*)
				If[activeProducers <= 0 || AbsoluteTime[] - startTime > 20, Abort[]];
				Pause[0.1]
			]]
		]&], trainingDone = True},
		trainingDone = True; $Aborted
	]]
]


(* ::Subsection:: *)
(*AugmentTrainingData*)


(* ::Subsubsection::Closed:: *)
(*AugmentTrainingData*)


(*named augmentation switches, in arbitrary order, default is all True*)
AugmentationDefaults = <|"Flip" -> True, "Rotate" -> True, "Scale" -> True, "Noise" -> True, "Blur" -> True, "Bias" -> True|>;


Options[AugmentTrainingData] = Options[AugmentTrainingDataI] ={
	"Augment2D" -> False,
	"MaskedPretraining" ->False
}

SyntaxInformation[AugmentTrainingData] = {"ArgumentsPattern" -> {_, _, _., OptionsPattern[]}};

AugmentTrainingData[{dat_?ArrayQ, seg_?ArrayQ}, vox_, opts:OptionsPattern[]] :=
	AugmentTrainingDataI[{dat, seg}, vox, AugmentationDefaults, opts]

AugmentTrainingData[{dat_?ArrayQ, seg_?ArrayQ}, vox_, aug_?BooleanQ, opts:OptionsPattern[]] :=
	AugmentTrainingDataI[{dat, seg}, vox, AssociationMap[aug&, Keys@AugmentationDefaults], opts]

AugmentTrainingData[{dat_?ArrayQ, seg_?ArrayQ}, vox_, aug_?AssociationQ, opts:OptionsPattern[]] :=
	AugmentTrainingDataI[{dat, seg}, vox, Join[AugmentationDefaults, aug], opts]

AugmentTrainingData[dat_?ArrayQ, vox_, opts:OptionsPattern[]] :=
	AugmentTrainingDataI[{dat, 1}, vox, AugmentationDefaults, opts]

AugmentTrainingData[dat_?ArrayQ, vox_, aug_?BooleanQ, opts:OptionsPattern[]] :=
	AugmentTrainingDataI[{dat, 1}, vox, AssociationMap[aug&, Keys@AugmentationDefaults], opts]

AugmentTrainingData[dat_?ArrayQ, vox_, aug_?AssociationQ, opts:OptionsPattern[]] :=
	AugmentTrainingDataI[{dat, 1}, vox, Join[AugmentationDefaults, aug], opts]


AugmentTrainingDataI[{dat_?ArrayQ, seg_}, vox_, aug_?AssociationQ, OptionsPattern[]] := Block[{
		datT, segT, cr, w, s, flip, rot, scale, noise, blur, bias, isNot2D, datOnly, datC
	},

	(*prep data*)
	{flip, rot, scale, noise, blur, bias} = Lookup[aug, {"Flip", "Rotate", "Scale", "Noise", "Blur", "Bias"}];
	isNot2D = !OptionValue["Augment2D"];
	datOnly = OptionValue["MaskedPretraining"] || seg === 1;

	datT = ToPackedArray[N[dat]];
	If[!datOnly, segT = ToPackedArray[N[seg]]];

	(*Augmentation of mirroring*)
	If[flip && Coin[], If[datOnly, 
		datT = ReverseC[datT],
		{datT, segT} = ReverseC[{datT, segT}]
	]];
	(*Augmentation of orientation and scale*)
	If[rot || scale,
		w = {
			(*rotation around z, y and x axis, z is in-plane for axial*)	
			If[rot && Coin[], RandomReal[{-30, 30}], 0.],
			If[rot && Coin[] && isNot2D, RandomReal[{-15, 15}], 0.], 
			If[rot && Coin[] && isNot2D, RandomReal[{-15, 15}], 0.],
			(*no Translation, never needed since how data is padded and cropped its always centered*)
			0., 0., 0.,
			(*Scaling*)
			If[scale && Coin[] && isNot2D, RandomReal[{0.6, 1.6}], 1.],
			If[scale && Coin[], RandomReal[{0.6, 1.6}], 1.],
			If[scale && Coin[], RandomReal[{0.6, 1.6}], 1.],
			(*no skewing*)
			0., 0., 0.
		};
		(*actual transform the data*)
		datT = DataTransformation[datT, vox, w, InterpolationOrder -> 1, PadOutputDimensions -> True];
		cr = FindCrop[datT, CropPadding -> 0];
		datT = ApplyCrop[datT, cr];
		
		If[!datOnly,
			segT = DataTransformation[segT, vox, w, InterpolationOrder -> 0, PadOutputDimensions -> True];
			segT = ApplyCrop[segT, cr]
		];
	];

	If[datOnly, datC = datT];
	(*Augmentations sharpness, either blur or unsharp mask sharpen, only sharpening real signal not background noise*)
	If[blur && Coin[],
		s = GaussianFilter[datT, RandomReal[{0.5, 2}]];
		datT = If[Coin[], s, datT + Unitize[datT] RandomReal[{0.5, 1.5}] Ramp[(datT - s)]]
	];
	(*Augmentation of bias field, a smooth multiplicative field mimicking coil sensitivity variation, only on foreground*)
	If[bias && Coin[], 
		datT = datT BiasField[Dimensions@datT, RandomReal[{0.2, 0.6}]]
	];
	(*Augmentation of noise*)
	If[noise && Coin[], datT = AddSaltAndRice[datT, RandomReal[{5, 50}], CoinN[] RandomReal[{0.001, 0.01}]]];

	(*output augmented data*)
	If[OptionValue["MaskedPretraining"],
		{ToPackedArray[N[datT]], ToPackedArray[N[datC]]},
		If[seg===1,
			ToPackedArray[N[datT]],
			{ToPackedArray[N[datT]], ToPackedArray[Round[segT]]}
		]
	]
]


(* ::Subsubsection::Closed:: *)
(*BiasField*)


(*smooth field from a few random points, weighted per direction so it never exceeds 1 +/- amp*)
BiasField[dim_, amp_] := Block[{n, weights},
	n = RandomInteger[{3, 6}, 3];
	weights = MapThread[
		#/Total[#]& /@ Exp[-2. Outer[Subtract, Subdivide[1., #2, Max[#1 - 1, 1]][[;; #1]], Range[#2]]^2]&, 
		{dim, n}];
	(*apply the weights along each direction, the transpose cycles the dimensions*)
	Fold[Transpose[#2 . #1, {3, 1, 2}]&, RandomReal[{1 - amp, 1 + amp}, n], weights]
]


(* ::Subsubsection::Closed:: *)
(*Coin*)


Coin[] := Coin[0.5];
Coin[t_] := RandomChoice[{t, 1 - t} -> {True, False}]


CoinN[] := CoinN[0.5];
CoinN[t_] := RandomChoice[{t, 1 - t} -> {1, 0}]


(* ::Subsubsection::Closed:: *)
(*ReverseC*)


ReverseC = Compile[{{dat, _Real, 1}}, 
	Reverse[dat]
, RuntimeAttributes -> {Listable}, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*AddSaltAndRice*)


AddSaltAndRice[data_, snr_, p_] := Block[{dims, sp, sigma, noise, coors},
	dims = Dimensions[data];
	sp = SparseArray[N@data];
	(*random noise for rice distribution*)
	sigma = Mean[sp["ExplicitValues"]] / (snr + 1);
	noise = RandomReal[NormalDistribution[0., sigma], dims];
	(*salt and pepper noise locations*)
	coors = sp["ExplicitPositions"];
	coors = RandomSample[coors, 2 Max[{1, Round[0.5 p Length[coors]]}]];
	(*add noise*)
	SaltAndRiceC[data, noise, coors]
];


SaltAndRiceC = Compile[{{data, _Real, 3}, {noise, _Real, 3}, {coors, _Integer, 2}}, Block[{newData, num},
	newData = Unitize[data] Sqrt[(data + noise)^2. + RandomSample[noise]^2.];
	num = Round[Length[coors] / 2];
	Do[
		newData[[coors[[i, 1]], coors[[i, 2]], coors[[i, 3]]]] = 1.;
		newData[[coors[[i + num, 1]], coors[[i + num, 2]], coors[[i + num, 3]]]] = 0.;
	, {i, 1, num}];
	newData
], RuntimeAttributes -> {Listable}, Parallelization -> True];


(* ::Subsubsection::Closed:: *)
(*MakeBlockMask*)


MakeBlockMask[dim_, n_:1] := Table[SparseArray[DeleteDuplicates[makeBoxC[dim]] -> 1, dim],{i,n}];

makeBoxC = Compile[{{dim, _Integer, 1}}, Block[{
		out, len, rand, size, mc, center, raw, coor, ax, ay, az, theta, 
		mat, rot, box, noise, noiseN
	},
	
	len = Times @@ dim;
	rand = 2 RandomReal[{0.1, .5}] len;
	noiseN = Round[RandomReal[{0, 0.005}] len];
	out = Transpose[Ceiling[dim RandomReal[{0, 1}, {3, noiseN}]]];
	
	While[Length[out] < rand,
		noise = Transpose[Ceiling[dim RandomReal[{0, 1}, {3, noiseN}]]];
		
		raw = RandomReal[{-1, 1}, 3];
		{ax, ay, az} = raw/Sqrt[raw . raw];
		theta = RandomReal[{0, 2 Pi}];
		mat = {{0, -az, ay}, {az, 0, -ax}, {-ay, ax, 0}};
		rot = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}} + Sin[theta] mat + (1 - Cos[theta]) mat . mat;
		
		size = Round[1.25 RandomReal[#] & /@ Transpose[{dim/8, dim/2}]];
		coor = Transpose[Flatten[Array[{##} &, {size[[1]], size[[2]], size[[3]]}], 2]] / 1.25;
		
		mc = 0.2 Max[coor];
		center = RandomReal[{-mc, # + mc}]& /@ dim;
		box = Join[{{1, 1, 1}}, Transpose@Round[center + rot . coor]];
		box = Select[box, ((1 <= #[[1]] <= dim[[1]]) && (1 <= #[[2]] <= dim[[2]]) && (1 <= #[[3]] <= dim[[3]]))&];
		
		out = Join[box, out, noise];
	];
	out
], RuntimeOptions -> "Speed", RuntimeAttributes -> {Listable}];


(* ::Subsubsection::Closed:: *)
(*AugmentImageData*)


AugmentImageData[im_?ListQ, {rot_, flip_}] := AugmentImageData[#, {rot, flip}]&/@im

AugmentImageData[im_, {rotI_, flip_}] := Block[{rot, ang, rt, fl, tr},
	{rot, ang} = If[NumberQ[rotI], {True, rotI}, {rotI, 90}];
	rt = If[rot, RotationTransform[RandomReal[{-ang, ang}] Degree], TranslationTransform[{0, 0}]];
	fl = If[flip && RandomChoice[{True, False}], ReflectionTransform[{1, 0}], TranslationTransform[{0, 0}]];
	tr = rt . fl;
	If[Head[im]===Rule,
		ImageTransformation[im[[1]], tr, DataRange->{{-.5, .5}, {-.5, .5}}]->im[[2]],
		ImageTransformation[im, tr, DataRange->{{-.5, .5}, {-.5, .5}}]
	]]


(* ::Subsection:: *)
(*Get Train Data*)


(* ::Subsubsection::Closed:: *)
(*GetTrainData*)


Options[GetTrainData] = {
	PatchesPerSet -> 1,
	AugmentData -> True,
	PadData -> False,
	MaskedPretraining -> False
};

SyntaxInformation[GetTrainData] = {"ArgumentsPattern" -> {_, _, _, _., OptionsPattern[]}};


GetTrainData[dataSets_, nBatch_, patch_, opts:OptionsPattern[]] := GetTrainData[dataSets, nBatch, patch, False, opts]

GetTrainData[dataSets_, nBatch_, patch_, nClass_, opts:OptionsPattern[]]:= GetTrainData[dataSets, nBatch, {patch, nClass}, opts]

GetTrainData[dataSets_, nBatch_, {patch:{__Integer}, nClass_}, OptionsPattern[]] := Block[{
		itt, datO, segO, dat, seg, vox, augI, aug, nSet, pad, sel, is2D, pretrain, nP, mask
	},

	itt = 0;
	datO = segO = {};

	(*figure out how to augment the data*)
	is2D = Length[patch] === 2;
	{augI, nSet, pad, pretrain} = OptionValue[{AugmentData, PatchesPerSet, PadData, MaskedPretraining}];
	{aug, is2D} = Which[
		BooleanQ[augI], {augI, is2D},
		augI==="2D", {True, True},
		augI==="3D", {True, False},
		True, {True, is2D}
	];

	(*generate sets until batch size is reached*)
	While[Length@datO < nBatch,
		(*get random dataset*)
		dat = RandomChoice[dataSets];
		{dat, seg, vox} = Which[
			(*data is wxf file format*)
			StringQ[dat], Import[dat],
			(*dataSets is list of nii files {dat.nii, seg.nii}*)
			Length[dat]===2, Join[ImportNii[dat[[1]]][[{1}]], ImportNii[dat[[2]]]],
			(*data is in memory*)
			True, dat
		];

		(*figure out how to treat multichannel - for now take a random volume*)
		dat = If[ArrayDepth[dat] === 4, RandomChoice@Normal@Transpose@dat, Normal@dat];

		(*perform augmentation on full data and get the defined number of patches*)
		(*for self supervised pretraining the segmentation is not needed, the clean data is used as target*)
		{dat, seg} = If[pretrain,
			AugmentTrainingData[dat, vox, aug, "Augment2D" -> is2D, "MaskedPretraining" -> True],
			AugmentTrainingData[{dat, Normal@seg}, vox, aug, "Augment2D" -> is2D]
		];
		{dat, seg} = PatchTrainingData[{dat, seg}, patch, nSet, !pretrain];

		datO = Join[datO, dat];
		segO = Join[segO, seg];
	];

	(*randomly sample the batch to correct length*)
	sel = RandomSample[Range[Length@datO]][[;; nBatch]];
	datO = datO[[sel]];
	segO = segO[[sel]];

	(*pad the data with extra background if needed*)
	If[IntegerQ[pad], {datO, segO} = AddPadding[datO, segO, pad]];
	datO = NormalizeData[#, NormalizeMethod -> "Uniform"]& /@ datO;

	If[pretrain,
		segO = NormalizeData[#, NormalizeMethod -> "Uniform"]& /@ segO;
		datO = ToPackedArray[N[datO]];
		nP = Length[datO];
		(*2D patches: treat the batch as one pseudo 3D stack to reuse the 3D mask*)
		mask = If[Length[patch] === 2, First@MakeBlockMask[Join[{nP}, patch], 1], MakeBlockMask[patch, nP]];
		(*noise fill the mask, zeros half the time*)
		datO = (1 - mask) datO + mask If[Coin[], RandomReal[{0, 1}, Join[{nP}, patch]], 0] ;
		(*target is the clean data restricted to the mask*)
		segO = mask segO;

		Thread[(NumericArray[{#}, "Real32"] & /@ N[datO]) ->
			(NumericArray[#, "Real32"] & /@ N[segO])]
		,

		segO = If[IntegerQ[nClass], ClassEncoder[segO, nClass], segO + 1];
		Thread[(NumericArray[{#}, "Real32"] & /@ N[datO]) ->
			(NumericArray[#, "Byte"] & /@ Round[segO])]
	]
];


AddPadding[dat_, seg_, p_] := Block[{datPatch, segPatch, pad},
	Transpose@MapThread[(
		datPatch = #1;
		segPatch = #2;
		If[RandomChoice[{0.3, 0.7} -> {True, False}], 
			pad = RandomInteger[{-p, p}];
			Which[
				pad < 0, datPatch[[pad ;;, All, All]] = segPatch[[pad ;;, All, All]] = 0.,
				pad > 0, datPatch[[;; pad, All, All]] = segPatch[[;; pad, All, All]] = 0.
			]
		];
		{datPatch, segPatch}
	)& ,{dat, seg}]
]


(* ::Subsubsection::Closed:: *)
(*PatchTrainingData*)


PatchTrainingData[{dat_, seg_}, patch_, n_, labelPatch_:True] := Block[{
		pLen, dLen, patchI, nI, pts, datP, segP, slice, sel
	},
	pLen = Length@patch;
	dLen = Length@dat;
	{patchI, nI} = If[pLen === 2, {Prepend[patch, dLen], 1}, {patch, n}];

	(*by overlapping patches with PatchNumber more random patches per data are created*)
	pts = If[labelPatch,
		(*patches that contain a random label, each label has the same chance*)
		GetLabelPatchRanges[GetPatchRanges[dat, patchI, "All", {2, 0}], seg, nI],
		GetPatchRanges[dat, patchI, nI, {2, 0}]
	];
	datP = GetPatch[dat, patchI, pts];
	segP = GetPatch[seg, patchI, pts];

	(*for 2D patches randomly select slices from single patch*)
	{datP, segP} = Switch[pLen,
		2,
		slice = RandomSample[Range[1, dLen], Min[{n, dLen}]];
		{ToPackedArray[N[datP[[1, slice]]]] , ToPackedArray@segP[[1, slice]]},
		3,
		{ToPackedArray[N[datP]], ToPackedArray@segP}
	];

	(*only select patches where the data is not 0.*)
	sel = Unitize[Mean[Flatten[#]]& /@ datP];
	{Pick[datP, sel, 1], Pick[segP, sel, 1]}
]


(* ::Subsubsection::Closed:: *)
(*GetLabelPatchRanges*)


GetLabelPatchRanges[pts_, seg_, n_] := Block[{vec, labs, lab, vox},
	vec = Round@Flatten[seg];
	labs = DeleteCases[DeleteDuplicates[vec], 0];
	If[labs === {}, Return[RandomSample[pts, Min[{n, Length@pts}]], Block]];

	DeleteDuplicates@Table[
		(*random voxel of a random label*)
		lab = RandomChoice[labs];
		vox = RandomChoice@Pick[Range@Length@vec, vec, lab];
		vox = 1 + IntegerDigits[vox - 1, MixedRadix[Dimensions@seg], 3];
		(*random patch containing that voxel*)
		RandomChoice@Select[pts, And @@ MapThread[#1[[1]] <= #2 <= #1[[2]]&, {#, vox}]&]
	, {n}]
]


(* ::Subsection:: *)
(*PrepareTrainingData*)


(* ::Subsubsection::Closed:: *)
(*PrepareTrainingData*)


Options[PrepareTrainingData] = {
	LabelTag -> "label",
	DataTag -> "data",
	OutputTag -> "",
	InputLabels -> Automatic,
	OutputLabels -> Automatic,
	TrainVoxelSize -> Automatic,
	CleanUpSegmentations -> True,
	TestRun -> False,
	SegmentationsPerSlice -> All
}

SyntaxInformation[PrepareTrainingData] = {"ArgumentsPattern" -> {_, _,OptionsPattern[]}};


PrepareTrainingData[labFol_?StringQ, outFol_?StringQ, opt:OptionsPattern[]] := PrepareTrainingData[{labFol, labFol}, outFol, opt]

PrepareTrainingData[{labFol_?StringQ, datFol_?StringQ}, outFol_?StringQ, OptionsPattern[]] := Block[{
		labT, datT, inLab, outLab, test, segFiles, datFiles, name, i, df, voxOut, dimSeg, dimDat,
		seg, err, vox, voxD, dat, im, outFile, clean, legend, head, out, segSl, outT
	},

	{labT, datT, outT, inLab, outLab, test, clean, voxOut, segSl} = OptionValue[{LabelTag, DataTag, OutputTag, 
		InputLabels, OutputLabels, TestRun, CleanUpSegmentations, TrainVoxelSize, SegmentationsPerSlice}];
	{inLab, outLab} = {inLab, outLab} /. Automatic -> {0};
	segSl = segSl /. All -> 0;

	(*look for the files in the given folder*)
	segFiles = FileNames["*" <> labT <> ".nii.gz", labFol];
	datFiles = FileNames["*" <> datT <> ".nii.gz", datFol];

	(*prepare stuff for monitoring*)
	i = 1; 
	out = {i, "", ""};
	im = Image[{{0}}];
	
	PrintTemporary["Number of segmentation files: ", Length@segFiles];
	PrintTemporary[Dynamic[out]];
	If[!test, PrintTemporary[Dynamic[Show[im, ImageSize -> 300]]]];

	(*loop over segmentation files check for data and validate*)
	out = Table[
		name = StringTrim[StringReplace[FileBaseName@FileBaseName[sf], {labT -> ""}], "_" ...];
		df = Select[datFiles, StringContainsQ[#, StringReplace[Last@FileNameSplit[sf], labT -> datT]] &];

		(*check if data file exist*)
		If[df === {},
			out = {i++, name, "Data file does not exist"},

			(*import data and label*)
			{seg, vox} = ImportNii@sf;
			{dat, voxD} = ImportNii@First@df;
			If[voxOut === Automatic, voxOut = vox];
			(*Print[{vox, voxD, voxOut}];*)

			dimSeg = Dimensions[seg]; 
			dimDat = If[ArrayDepth[dat] === 4, Dimensions[dat[[All,1]]], Dimensions[dat]];

			(*check dimensions and voxel size*)
			If[vox =!= voxD,
				out = {i++, name, "Data and segmentation have different voxel size."},
				If[dimSeg =!= dimDat,
					out = {i++, name, "Data and segmentation have different dimensions size."},

					(*Prepare and analyze the training data and segmentation*)
					{dat, seg} = PrepTrainData[{dat, seg}, {inLab, outLab}, {vox, voxOut}];

					(*Select slice range*)
					{dat, seg} = SelectTrainData[{dat, seg}, segSl];

					(*output label check*)
					err = CheckSegmentation[seg];
					out = {i++, name, err};

					(*Cleanup if needed*)
					If[clean && (!test), 
						seg = SmoothSegmentation[seg, MaskComponents -> 1, MaskClosing -> True, SmoothIterations -> 1]
					];

					(*export*)
					If[!test,
						im = MakeChannelClassGrid[{dat}, seg, 5];
						outFile = FileNameJoin[{outFol, name<>If[outT === "", "", "_"<>outT]}];
						ExportNii[dat, voxOut, outFile <> "_data.nii"];
						ExportNii[seg, voxOut, outFile <> "_label.nii"];
						Export[outFile <> ".png", im, "ColorMapLength" -> 256];
						Export[outFile <> ".wxf", {NumericArray[dat,"Real32"], NumericArray[seg,"Integer16"], voxOut}, 
							PerformanceGoal -> "Size"(*, Method -> {"PackedArrayRealType" -> "Real32"}*)];
					];

					out
				]
			]
		]
	, {sf, segFiles}];

	(*export the overview of what has happened*)
	legend = Grid[{{}, Join[{""}, Item[Style[#[[1]], White, Bold], 
			Background -> #[[2]]] & /@ {{"hole & n > 1", Red}, {"n > 1", Purple}, {"hole", Blue}}, {""}], {}
		}, Spacings -> {1, 0.5}];
	head = Style[#, Bold] & /@ {" # ", "Name", "Labels"};

	out = Grid[{{Grid[Append[Prepend[out, head], {"", legend, SpanFromLeft}], 
			Spacings -> {2, 1}, Background -> {None, {{None, LightDarkV[Lighter@LightGray, Darker@Gray]}}
		}, Alignment -> Center]}}, Spacings -> {2, 2}, Background-> LightDarkV[White,GrayLevel[0.1]]];
	Export[FileNameJoin[{outFol, "summary.png"}], ImagePad[Rasterize[out], 6, White]];

	out
]


SelectTrainData[{dat_, seg_}, n_] := Block[{segPerSlice, min ,max},
	segPerSlice = Total[Max[#] & /@ #]& /@ First[SplitSegmentations[seg]];
	{min, max} = MinMax[Position[UnitStep[segPerSlice - n], 1]];
	{min, max} = Clip[{min - 8, max + 8}, {1, Length[dat]}];
	{dat[[min;;max]], seg[[min;;max]]}
]


(* ::Subsubsection::Closed:: *)
(*PrepTrainData*)


SyntaxInformation[PrepTrainData] = {"ArgumentsPattern" -> {_, _., _.}};

PrepTrainData[{dat_?ArrayQ, seg_?ArrayQ}] := PrepTrainData[{dat, seg}, {{0}, {0}}, {{1, 1, 1}, {1, 1, 1}}]

PrepTrainData[{dat_?ArrayQ, seg_?ArrayQ}, {labI_?VectorQ, labO_?VectorQ}] := PrepTrainData[{dat, seg}, {labI, labO}, {{1, 1, 1}, {1, 1, 1}}]

PrepTrainData[{daI_?ArrayQ, segI_?ArrayQ}, {labI_?VectorQ, labO_?VectorQ}, {voxI_?VectorQ, voxO_?VectorQ}] := Block[{
		cr, dat, seg
	},
	(*rescale if needed*)
	{dat, seg} = If[voxI === voxO, {daI, segI}, 
		{RescaleData[daI, {voxI, voxO}], RescaleSegmentation[segI, {voxI, voxO}]}];

	(*remove background and normalize data and figure out what to do with multi channel data*)
	cr = FindCrop[Mask[If[ArrayDepth[dat] === 3, NormalizeData, NormalizeMeanData][dat], 5, MaskDilation -> 1]];
	{
		ApplyCrop[dat, cr],
		If[labI === {0},
			ApplyCrop[seg, cr],
			ReplaceSegmentations[ApplyCrop[seg, cr], labI, labO]
		]
	}
]


(* ::Subsubsection::Closed:: *)
(*CheckSegmentation*)


SyntaxInformation[CheckSegmentation] = {"ArgumentsPattern" -> {_, _.}};

CheckSegmentation[seg_] := CheckSegmentation[seg, "label"]

CheckSegmentation[seg_, out_?StringQ] := Block[{arrDep, segs, lab, err},
	arrDep = ArrayDepth[seg];
	If[arrDep === 3, {segs, lab} = SplitSegmentations[seg], lab = Range@Length@First@seg; segs = seg];
	segs = Transpose[segs];
	err = Thread[{CheckSegmentation[segs, 0], CheckSegmentation[segs, 1]}];
	lab = Grid[{Switch[#[[2]],
			{0, 0}, Style[#[[1]], LightDarkV[Black,White], Bold],
			{1, 1}, Item[Style[#[[1]], White, Bold], Background -> Red],
			{0, 1}, Item[Style[#[[1]], White, Bold], Background -> Blue],
			{1, 0}, Item[Style[#[[1]], White, Bold], Background -> Purple]
		] & /@ Thread[{lab, err}]
	}];

	If[out==="label", lab, err]
]

CheckSegmentation[seg_, i_?IntegerQ] := Unitize[Max[MorphologicalComponents[Image3D[NumericArray[Abs[i - First@AutoCropData@#], "Integer8"]], CornerNeighbors -> False]] - 1 & /@ seg]


(* ::Subsection:: *)
(*Make evaluation images*)


(* ::Subsubsection::Closed:: *)
(*MakeChannelClassGrid*)


SyntaxInformation[MakeChannelClassGrid] = {"ArgumentsPattern"->{_, _, _.}};

(*shared by MakeChannelClassGrid and MakeChannelGrid, picks an n1 x n2 grid and the len indices to fill it*)
GridLayout[len_, ni_] := Block[{n1, n2},
	If[IntegerQ[ni],
		n1 = n2 = Min[{Floor[Sqrt[len]], ni}],
		{n1, n2} = ni;
		While[n1 n2 > len, n1--; n2--;]
	];
	(*n1 n2==1 makes the step (len-1)/(n1 n2-1) divide by zero, just take the first index*)
	{n1, n2, If[n1 n2===1, {1}, Round[Range[1., len, (len - 1) / (n1 n2 - 1)]]]}
]

MakeChannelClassGrid[dat_, lab_] := MakeChannelClassGrid[dat, lab, 3]

MakeChannelClassGrid[dat_, lab_, ni_] := Block[{datN, len, n1, n2, ind, labP, ran},
	datN = Normal@dat;
	len = Length@First@Normal[datN];
	{n1, n2, ind} = GridLayout[len, ni];

	labP = Normal@lab;
	{labP, ran} = If[TensorQ[labP], {labP, MinMax@labP}, labP];
	If[IntegerQ[Round[ran]], ran = {0, ran}];

	RemoveAlphaChannel@ImageAssemble@Partition[
		ImagePad[MakeChannelClassImage[datN[[{1}, #]], labP[[#]], ran], 4, Black
	] & /@ ind, n1]
]


(* ::Subsubsection::Closed:: *)
(*MakeChannelGrid*)


SyntaxInformation[MakeChannelGrid] = {"ArgumentsPattern"->{_, _.}};

MakeChannelGrid[dat_] := MakeChannelGrid[dat, 3]

MakeChannelGrid[dat_, ni_] := Block[{datN, len, n1, n2, ind},
	datN = Normal@dat;
	len = Length@First@Normal[datN];
	{n1, n2, ind} = GridLayout[len, ni];

	RemoveAlphaChannel@ImageAssemble@Partition[
		ImagePad[ImageCollage@MakeChannelImage[datN[[{1}, #]]], 4, Black
	] & /@ ind, n1]
]


(* ::Subsubsection::Closed:: *)
(*MakeChannelClassImage*)


SyntaxInformation[MakeChannelClassImage]={"ArgumentsPattern"->{_, _, _., _.}};

MakeChannelClassImage[data_, label_] := MakeChannelClassImage[data, label, MinMax[label], {1,1,1}]

MakeChannelClassImage[data_, label_, {off_, max_}] := MakeChannelClassImage[data, label, {off,max}, {1,1,1}]

MakeChannelClassImage[data_, label_, vox_] := MakeChannelClassImage[data, label, MinMax[label], vox]

MakeChannelClassImage[data_, label_, {off_, max_}, vox_] := Block[{i1, i2},
	i1 = MakeClassImage[label, {off, max}, vox];
	i2 = MakeChannelImage[data, vox];
	ImageCollage[ImageCompose[#, SetAlphaChannel[i1, 0.4 AlphaChannel[i1]]]& /@ i2]
]


(* ::Subsubsection::Closed:: *)
(*MakeClassImage*)


SyntaxInformation[MakeClassImage]={"ArgumentsPattern"->{_, _., _.}};

MakeClassImage[label_] := MakeClassImage[label, Round@MinMax[label], {1, 1, 1}]

MakeClassImage[label_, {off_?NumberQ, max_?NumberQ}] := MakeClassImage[label, {off, max}, {1, 1, 1}]

MakeClassImage[label_, vox_?VectorQ] := MakeClassImage[label, Round@MinMax[label], vox]

MakeClassImage[labelI_, {offI_?NumberQ, maxI_?NumberQ}, vox_?VectorQ] := Block[{max, cols, imLab, rat, label, off},
	(*SeedRandom[1345];
		cols = Prepend[ColorData["DarkRainbow"][#]&/@RandomSample[Rescale[Range[off+1, max]]],Transparent];
		cols = Prepend[ColorData["RomaO"][#]&/@Rescale[Range[off+1, max]],Transparent];
	*)
	{label, off, max} = Round[{Normal@labelI, offI, maxI}];
	max = Max[{Max[label], max}];
	(*explicit {off,max} range, not the list's own min/max, so a single foreground class doesn't divide by zero*)
	cols = Prepend[ColorData["RomaO"][#]&/@Rescale[
			Join[Select[Range[off + 1, max], EvenQ], Select[Range[off + 1, max], OddQ]], {off, max}
		],Transparent];
	imLab = Round@Clip[If[ArrayDepth[label] === 3, label[[Round[Length@label/2]]], label] - off + 1, {1, max + 1}, {1, 1}];
	rat = vox[[{2,3}]]/Min[vox[[{2,3}]]];
	ImageResize[Image[cols[[#]]&/@imLab], Round@Reverse[rat Dimensions[imLab]], Resampling->"Nearest"]
]


(* ::Subsubsection::Closed:: *)
(*MakeChannelImage*)


SyntaxInformation[MakeChannelImage]={"ArgumentsPattern"->{_, _.}};

MakeChannelImage[data_] := MakeChannelImage[data, {1, 1, 1}]

MakeChannelImage[data_, vox_] := Block[{dat, imDat, rat, ran},
	dat = Normal@data;
	ran = Quantile[Flatten[dat], {0.01, 0.99}];
	(*flat/background patches give an equal-quantile range, Rescale would divide by zero*)
	dat = Clip[If[ran[[1]]===ran[[2]], 0 dat, Rescale[dat, ran]], {0., 1.}];
	rat = vox[[{2, 3}]] / Min[vox[[{2, 3}]]];
	(
		imDat = #;
		imDat = If[ArrayDepth[#]===3, imDat[[Round[Length[imDat] / 2]]], imDat];
		ImageResize[Image[imDat], Round@Reverse[rat Dimensions[imDat]], Resampling->"Nearest"]
	) &/@ dat
]



(* ::Subsection:: *)
(*Train data preparation*)


(* ::Subsubsection::Closed:: *)
(*MakeTrainData*)


NormDat[dat_] := Block[{q, m},
	q = Quantile[Flatten[dat], 0.9];
	m = Max[dat];
	If[q <= 0.5 m, If[m === 0., dat, dat/m], If[q === 0., dat, 0.75 dat/q]]
];

SyntaxInformation[MakeTrainData] = {"ArgumentsPattern" -> {_}};

MakeTrainData[{dat1_?ArrayQ, dat2_?ArrayQ, i_?IntegerQ}] := MakeTrainData[{{dat1, dat2, i}}]

MakeTrainData[datI : {{_?ArrayQ, _?ArrayQ, _?IntegerQ} ..}] := Block[{d1, d2, i, dat, mask},
	dat =  Join @@ (({d1, d2, i} = #;	NormDat[(1 - #) d1 + # d2] & /@ Range[0, 1, 1/(i - 1)]) & /@ datI);
	mask = Mask[NormalizeData[Total@dat], 10, MaskSmoothing -> True, 
		MaskComponents -> 1, MaskClosing -> 50, MaskDilation -> 3];
	MaskData[Transpose@dat, mask]
]


(* ::Subsection:: *)
(*Distance measures*)


(* ::Subsubsection::Closed:: *)
(*DiceSimilarity*)


SyntaxInformation[DiceSimilarity] = {"ArgumentsPattern" -> {_, _, _.}};

DiceSimilarity[ref_, pred_, nClasses_?ListQ] := Block[{inter, nRef, nPred},
	{inter, nRef, nPred} = ClassOverlap[ref, pred, nClasses];
	(2 inter + 1.) / (nRef + nPred + 1)
]

DiceSimilarity[ref_, pred_] := DiceSimilarityC[flatRound@ref, flatRound@pred, 1]

DiceSimilarity[ref_, pred_, class_?IntegerQ] := DiceSimilarityC[flatRound@ref, flatRound@pred, class]


DiceSimilarityC = Compile[{{ref, _Integer, 1}, {pred, _Integer, 1}, {class, _Integer, 0}}, Block[{referenceVector, predictionVector, inter},
	referenceVector = 1 - Unitize[ref - class];
	predictionVector = 1 - Unitize[pred - class];
	inter = Total[referenceVector predictionVector];
	N[(2 inter + 1) / (Total[referenceVector] + Total[predictionVector] + 1)]]
, RuntimeOptions -> {"Speed", "WarningMessages" -> False}, Parallelization -> True];


flatRound = Flatten@Round@ToPackedArray@# &


ClassOverlap[ref_, pred_, classes_] := Block[{rf, pf, off, k, cr, rc, pc},
	rf = flatRound@ref;
	pf = flatRound@pred;
	
	(*shift labels to be non-negative and encode each voxel pair as one integer*)
	off = Min[rf, pf, 0];
	k = Max[rf, pf, classes] - off + 1;
	rf = rf - off;
	pf = pf - off;
	{cr, rc, pc} = Counts /@ {rf k + pf, rf, pf};
	{
		Lookup[cr, (classes - off) (k + 1), 0], 
		Lookup[rc, classes - off, 0], 
		Lookup[pc, classes - off, 0]
	}
]


(* ::Subsubsection::Closed:: *)
(*JaccardSimilarity*)


SyntaxInformation[JaccardSimilarity] = {"ArgumentsPattern" -> {_, _, _.}};

JaccardSimilarity[ref_, pred_, nClasses_?ListQ] := Block[{inter, nRef, nPred},
	{inter, nRef, nPred} = ClassOverlap[ref, pred, nClasses];
	(inter + 1.) / (nRef + nPred - inter + 1)
]

JaccardSimilarity[ref_, pred_] := JaccardSimilarityC[flatRound@ref, flatRound@pred, 1]

JaccardSimilarity[ref_, pred_, class_?IntegerQ] := JaccardSimilarityC[flatRound@ref, flatRound@pred, class]


JaccardSimilarityC = Compile[{{ref, _Integer, 1}, {pred, _Integer, 1}, {class, _Integer, 0}}, Block[{referenceVector, predictionVector, inter},
	referenceVector = 1 - Unitize[ref - class];
	predictionVector = 1 - Unitize[pred - class];
	inter = Total[referenceVector predictionVector];
	N[(inter + 1) / (Total[referenceVector] + Total[predictionVector] - inter + 1)]]
, RuntimeOptions -> {"Speed", "WarningMessages" -> False}];


(* ::Subsubsection::Closed:: *)
(*SurfaceDistance*)


Options[SurfaceDistance] = {
	Method->"HD95"
};

SyntaxInformation[SurfaceDistance] = {"ArgumentsPattern" -> {_, _, _., _., OptionsPattern[]}};


SurfaceDistance[ref_, pred_, opts : OptionsPattern[]] := SurfaceDistance[Round@ToPackedArray@ref, Round@ToPackedArray@pred, 1, {1, 1, 1}, opts]

SurfaceDistance[ref_, pred_, class_?IntegerQ, opts : OptionsPattern[]] := SurfaceDistance[Round@ToPackedArray@ref, Round@ToPackedArray@pred, class, {1, 1, 1}, opts]

SurfaceDistance[ref_, pred_, nClasses_?ListQ, opts : OptionsPattern[]] := SurfaceDistance[ref, pred, nClasses, {1, 1, 1}, opts]

SurfaceDistance[ref_, pred_, nClasses_?ListQ, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, opts : OptionsPattern[]] := Block[{
		refF, predF, dim, boxRef, boxPred, met, box, sl
	},
	refF = Round@ToPackedArray@ref;
	predF = Round@ToPackedArray@pred;
	dim = Dimensions[refF];
	met = OptionValue[Method];

	(*gets the bounding box for each label*)
	{boxRef, boxPred} = LabelBoxes /@ {refF, predF};

	Table[If[! KeyExistsQ[boxRef, class] || ! KeyExistsQ[boxPred, class], "noSeg",
		(*union of the label boxes with one voxel padding*)
		box = MapThread[Clip[{Min[#1], Max[#2]} + {-1, 1}, {1, #3}] &, {
			Transpose[{boxRef[class][[All, 1]], boxPred[class][[All, 1]]}],
			Transpose[{boxRef[class][[All, 2]], boxPred[class][[All, 2]]}], 
			dim
		}];
		
		(*define the range {x;;x, y;;y, z;;z}*)
		sl = Apply[Span, box, {1}];
		(*perform the evaluation only on the cropped part*)
		SurfaceDistanceI[
			1 - Unitize[refF[[Sequence @@ sl]] - class],
			1 - Unitize[predF[[Sequence @@ sl]] - class], vox, met]
	], {class, nClasses}]
]

SurfaceDistance[ref_, pred_, class_?IntegerQ, vox : {_?NumberQ, _?NumberQ, _?NumberQ}, opts :OptionsPattern[]] := Block[{refI, predI, crp},
	refI = 1 - Unitize[ref - class];
	predI = 1 - Unitize[pred - class];
	If[Max[refI] == 0 || Max[predI] == 0, Return["noSeg", Block]];
	crp = FindCrop[Unitize[refI + predI]];

	SurfaceDistanceI[ApplyCrop[refI, crp], ApplyCrop[predI, crp], vox, OptionValue[Method]]
]


(* ::Subsubsection::Closed:: *)
(*SurfaceDistanceI*)


SurfaceDistanceI[maskRef_, maskPred_, vox_, met_] := Block[{coorRef, coorPred, funRef, funPred, dist},
	coorRef = GetEdge[maskRef, vox];
	coorPred = GetEdge[maskPred, vox];

	If[coorRef === {} || coorPred === {},
		"noSeg",
		funRef = Nearest[coorRef, DistanceFunction -> EuclideanDistance];
		funPred = Nearest[coorPred, DistanceFunction -> EuclideanDistance];
		dist = Sqrt@Total[Join[
			funRef[coorPred, 1][[All, 1]] - coorPred,
			funPred[coorRef, 1][[All, 1]] - coorRef
		]^2, {2}];

		If[ListQ[met],
			SufDistFunc[dist, #] & /@ met,
			SufDistFunc[dist, met]
		]
	]
]


(* ::Subsubsection::Closed:: *)
(*LabelBoxes*)


LabelBoxes[seg_] := Block[{sparse, vals, pos, cnt, chunks},
	sparse = SparseArray[seg];
	vals = sparse["ExplicitValues"];
	pos = sparse["ExplicitPositions"];
	cnt = KeySort@Counts[vals];
	(*positions sorted by label and cut in one chunk per label*)
	chunks = TakeList[pos[[Ordering[vals]]], Values[cnt]];
	(*find the minmax x,y,z for each chunk which is the bounding box*)
	AssociationThread[Keys[cnt], MinMax /@ Transpose[#] & /@ chunks]
]


(* ::Subsubsection::Closed:: *)
(*SufDistFunc*)


SufDistFunc[dist_, met_] := Switch[met,
	"Mean", Mean@dist,
	"Median", Median@dist,
	"RootMeanSquare" | "RMS", Sqrt[Mean[dist^2]],
	"Max" | "Hausdorff" | "HD", Max@dist,
	"Hausdorff95" | "HD95", Quantile[dist,.95],
	"Std" | "StandardDeviation", StandardDeviation@dist,
	_ , Message[SurfaceDistance::met, met]; $Failed
]


(* ::Subsubsection::Closed:: *)
(*GetEdge*)


GetEdge[lab_] := GetEdge[lab, -1, {1, 1, 1}]

GetEdge[lab_, vox_?VectorQ] := GetEdge[lab, -1, vox]

GetEdge[lab_, class_?IntegerQ] := GetEdge[lab, class, {1, 1, 1}]

GetEdge[lab_, class_?IntegerQ, vox_?VectorQ] := Block[{edge, im},
	im = Image3D[If[class === -1, lab, 1 - Unitize[lab - class]], "Bit"];
	im = MorphologicalPerimeter[im, CornerNeighbors -> False, Padding -> 0];
	im = SparseArray[ImageData[im, "Bit"]];
	edge = im["ExplicitPositions"];
	If[edge =!= {}, Transpose[vox Transpose[edge]], edge]
]


(* ::Subsubsection::Closed:: *)
(*CompareSegmentations*)


Options[CompareSegmentations] = {
	Method -> {"Dice", "HD95"}
};

SyntaxInformation[CompareSegmentations] = {"ArgumentsPattern" -> {_, _, _., _., OptionsPattern[]}};

CompareSegmentations[ref_?ArrayQ, pred_?ArrayQ, vox_?VectorQ, opts : OptionsPattern[]] := Block[{labs},
	(*all labels present in both segmentations*)
	labs = CommonLabels[{ref, pred}];
	CompareSegmentations[ref, pred, labs, vox, opts]
]

CompareSegmentations[segs_?AssociationQ, vox_?VectorQ, opts : OptionsPattern[]] := Block[{names, labs, pairs},
	names = Keys[segs];

	(*all labels present in all segmentations*)
	labs = CommonLabels[Values[segs]];

	(*every combination of two segmentations*)
	pairs = Subsets[names, {2}];

	Association[
		(ToString[First[#]] <> " vs " <> ToString[Last[#]]) ->
			CompareSegmentations[segs[First[#]], segs[Last[#]], labs, vox, opts] & /@ pairs
	]
]

CompareSegmentations[ref_?ArrayQ, pred_?ArrayQ, labs_?VectorQ, vox_?VectorQ, OptionsPattern[]] := Block[{
		met, metSurf, overlap, surf, cols
	},

	met = OptionValue[Method];
	If[! ListQ[met], met = {met}];

	(*check that all methods are known*)
	If[! SubsetQ[$CompareMethods, met],
		Message[CompareSegmentations::met, Complement[met, $CompareMethods], $CompareMethods];
		Return[$Failed]
	];

	(*methods that are not overlap measures are surface distance measures*)
	metSurf = Complement[met, {"Dice", "Jaccard"}];

	(*one list of values, a value for each label, per measure*)
	cols = <||>;

	If[MemberQ[met, "Dice"],
		cols["Dice"] = N[DiceSimilarity[ref, pred, labs]]
	];

	If[MemberQ[met, "Jaccard"],
		cols["Jaccard"] = N[JaccardSimilarity[ref, pred, labs]]
	];

	If[metSurf =!= {},
		surf = SurfaceDistance[ref, pred, labs, vox, Method -> metSurf];
		(*a label that is missing in one of the segmentations gives noSeg for all methods*)
		surf = If[ListQ[#], #, ConstantArray[#, Length[metSurf]]] & /@ surf;
		(*the values per method, a value for each label*)
		surf = N[Transpose[surf]];
		cols = Join[cols, AssociationThread[metSurf, surf]]
	];

	(*rows are labels and columns are the measures in the order of the Method option*)
	overlap = Transpose[Lookup[cols, met]];
	Dataset[AssociationThread[labs, AssociationThread[met, #] & /@ overlap]]
]


$CompareMethods = {"Dice", "Jaccard", "Mean", "Median", "RMS", "RootMeanSquare", "HD", "Max", "Hausdorff", "HD95", "Hausdorff95", "Std", "StandardDeviation"};


(* ::Subsubsection::Closed:: *)
(*CommonLabels*)


SyntaxInformation[CommonLabels] = {"ArgumentsPattern" -> {_}};

CommonLabels[segs_List] := Block[{labs},
	(*labels of each segmentation*)
	labs = GetSegmentationLabels /@ segs;

	(*only labels in all segmentations and without background*)
	DeleteCases[Intersection @@ labs, 0]
]


(* ::Subsection::Closed:: *)
(*MakeDistanceMap*)


Options[MakeDistanceMap] = {
	DistanceRange -> Automatic
};

SyntaxInformation[MakeDistanceMap] = {"ArgumentsPattern" -> {_, _., OptionsPattern[]}};


MakeDistanceMap[data_, opt:OptionsPattern[]] := MakeDistanceMap[data, {1., 1., 1.}, opt]

MakeDistanceMap[data_, vox_, OptionsPattern[]] := Block[{
		dat, dim, datDil, dataCrop, dimC, edge, inner, outer, nearFun, din, dOut, cr, outRange
	},
	outRange = OptionValue[DistanceRange];

	dat = Unitize@Round@Normal@data;
	dim = Dimensions[dat];
	If[outRange === Automatic, 
		outRange = Round[Max[1 /. DeleteCases[ComponentMeasurements[#, "Length"] & /@ dat, {}]]/3]
	];

	datDil = Switch[outRange,
		0, SparseArray@dat,
		All, SparseArray[1 - dat],
		_, SparseArray@Dilation[dat, outRange]
	];
	{datDil, cr} = AutoCropData[datDil, CropPadding -> 0];

	dataCrop = ApplyCrop[SparseArray@dat, cr];
	dimC = Dimensions[dataCrop];

	edge = GetEdge[dataCrop, vox];
	inner = dataCrop["ExplicitPositions"];
	outer = (datDil - dataCrop)["ExplicitPositions"];

	nearFun = Nearest[edge];
	din = DistFun[nearFun, vox # & /@ inner];
	dOut = If[outer === {}, {}, -DistFun[nearFun, vox # & /@ outer]];

	ReverseCrop[SparseArray[Join[Thread[inner -> din], Thread[outer -> dOut]], dimC, 0.], dim, cr]
]


DistFun[fun_, pts_] := Sqrt[Total[(Flatten[fun[#, 1] & /@ pts, 1] - pts)^2, {2}]];


(* ::Subsection:: *)
(*ShowTrainLog*)


(* ::Subsubsection::Closed:: *)
(*ShowTrainLog*)


trainLogCache = <||>;

SyntaxInformation[ShowTrainLog] = {"ArgumentsPattern" -> {_, _.}};

ShowTrainLog[fol_] := ShowTrainLog[fol, 5]

ShowTrainLog[fol_, max_] := With[{
		(*dev or release paclet, for the load button of a saved notebook opened on a fresh kernel*)
		load = QMRITools`GeneralTools`Private`PackageLoadContext[]
	},
	DynamicModule[{
		root, runs, opened, run, keyList, len, nRows, key, xmin, xmax, ymin, ymax, yData, yTop,
		filt, filtSize, grid, logFunc, temp, setRoot, pick, unload, setKey, values, graph, bar, controls, loaded
	},

	(*the selected metrics of the loaded run, one list per metric*)
	values = If[key === {}, {}, Transpose[Lookup[Lookup[trainLogCache, run, {{}, {}, {}}][[2]], key]]]&;

	(*select metrics, the top of their data and the y slider bound that holds the kept y max*)
	setKey = Block[{numbers},
		key = #;
		numbers = Select[Flatten[values[]], NumberQ];
		yData = If[numbers === {}, 5.5, Max[1.1, 1.1 Max[numbers]]];
		yTop = Max[yData, ymax];
	]&;

	(*show a training run from the kernel cache, read its log when asked or not cached, empty when it has none*)
	pick = Block[{log},
		run = #1;
		If[#2 || !KeyExistsQ[trainLogCache, run],
			log = LoadLog[run, max];
			trainLogCache[run] = If[log === $Failed, {{}, {}, {}}, log]
		];
		{keyList, log, len} = trainLogCache[run];
		nRows = Length[log];
		(*keep the selection order so each metric keeps its colour*)
		setKey[Select[key, MemberQ[keyList, #]&]];
		(*the first run with a log gets its full range, later runs keep the range*)
		If[nRows > 0 && opened === {}, {xmin, xmax, ymax, yTop} = {1, nRows, yData, yData}];
		(*a run with a log gets a tab*)
		If[nRows > 0 && !MemberQ[opened, run], AppendTo[opened, run]];
	]&;

	(*remove the shown run from the tabs and the cache, show the last tab that is left*)
	unload = (
		opened = DeleteCases[opened, run];
		KeyDropFrom[trainLogCache, run];
		If[opened === {},
			{run, keyList, len, nRows} = {"", {}, {}, 0},
			pick[Last[opened], False]
		]
	)&;

	(*list the folder and its subfolders that hold logs, show the folder only when it holds a log itself*)
	setRoot = (
		root = #;
		runs = Select[Prepend[Select[FileNames[All, root], DirectoryQ], root], FileNames["*.json", #] =!= {}&];
		If[MemberQ[runs, root],
			pick[root, True],
			{run, keyList, len, nRows} = {"", {}, {}, 0}
		]
	)&;

	(*plot the selected metrics*)
	graph = Block[{plot},
		plot = values[];
		If[filt, plot = GaussianFilter[#, filtSize]& /@ plot];
		If[logFunc, ListLogPlot, ListLinePlot][plot,
			Joined -> True,
			PlotLegends -> Placed[key, Right],
			ImageSize -> 600,
			PlotRange -> {{xmin, Max[xmax, xmin + 1]}, {ymin, Max[ymax, ymin + 0.01]}},
			GridLines -> {len, If[grid, Automatic, None]},
			PlotHighlighting -> None
		]
	]&;

	(*toggles for a group of metrics, none for an empty group*)
	bar = If[#1 === {}, Nothing, TogglerBar[Dynamic[key, setKey], #1, Appearance -> "Vertical" -> #2, BaseStyle -> Medium]]&;

	(*the plot controls for the metrics of the loaded run*)
	controls = Block[{key0, key1, key2},
		(*the round and validation loss, the named losses and the other metrics*)
		key0 = {"RoundLoss", "ValidationLoss"};
		key1 = Complement[Select[keyList, !StringContainsQ[#, "Current"]&], key0];
		key2 = Select[key1, StringContainsQ[#, "Loss"]&];
		key1 = Complement[key1, key2];
		Column[{
			Row[{
				"Filter ", Checkbox[Dynamic[filt]], "   Filter size ", Manipulator[Dynamic[filtSize], {1, 10, 1}, Appearance -> "Labeled"],
				"   Grid ", Checkbox[Dynamic[grid]], "   Log ", Checkbox[Dynamic[logFunc]]
			}],
			bar[key0, {Automatic, 4}],
			bar[key2, {Automatic, 4}],
			bar[key1, {2, Automatic}],
			Row[{
				"X min ", Manipulator[Dynamic[xmin], {1, Max[nRows, xmax], 1}, Appearance -> "Labeled"],
				"   X max ", Manipulator[Dynamic[xmax], {1, Max[nRows, xmax], 1}, Appearance -> "Labeled"]
			}],
			Row[{
				"Y min ", Manipulator[Dynamic[ymin], {0, Dynamic[yTop]}, Appearance -> "Labeled"],
				"   Y max ", Manipulator[Dynamic[ymax], {0.01, Dynamic[yTop]}, Appearance -> "Labeled"]
			}],
			Row[{
				Button["Autoscale X", {xmin, xmax} = {1, nRows}],
				Button["Autoscale Y", {ymin, ymax, yTop} = {0, yData, yData}]
			}, "  "],
			Dynamic[graph[]]
		}, Spacings -> 1]
	]&;

	(*plot settings and the runs of the folder*)
	{opened, key, filt, filtSize, grid, logFunc} = {{}, {}, False, 5, True, True};
	{xmin, xmax, ymin, ymax, yData, yTop} = {1, 2, 0.01, 5.5, 5.5, 5.5};
	setRoot[fol];
	loaded = True;

	(*a notebook reopened on a fresh kernel shows only the load button until the log is loaded*)
	Dynamic[If[!loaded,
		Column[{
			Style["The training log is not loaded", Bold],
			Button["Load training log"<>If[load === "QMRIToolsDev`", " (development version)", ""],
				If[!MemberQ[$Packages, "QMRITools`"], Get[load]];
				If[run =!= "", pick[run, True]];
				loaded = True,
				ImageSize -> 300, Method -> "Queued"]
		}, Spacings -> 1],
		Column[{
			Row[{
				InputField[Dynamic[root, setRoot], String, FieldSize -> 50],
				Button["Browse",
					temp = SystemDialogInput["Directory", root];
					If[StringQ[temp], setRoot[temp]],
					ImageSize -> {60, Automatic}, Method -> "Queued"]
			}, "  "],
			Row[{
				Dynamic[PopupMenu[Dynamic[run, pick[#, False]&], (# -> FileNameTake[#])& /@ runs, ImageSize -> 300], TrackedSymbols :> {runs}],
				Button["Reload", If[run =!= "", pick[run, True]], ImageSize -> {60, Automatic}, Method -> "Queued"],
				Button["Unload", If[MemberQ[opened, run], unload[]], ImageSize -> {60, Automatic}, Method -> "Queued"],
				Button["Export", If[nRows > 0, Export[FileNameJoin[{run, "TrainLogPlot.png"}], graph[]]], ImageSize -> {60, Automatic}, Method -> "Queued"]
			}, "  "],
			(*a tab per loaded run*)
			Dynamic[If[opened === {},
				"",
				SetterBar[Dynamic[run, pick[#, False]&], (# -> FileNameTake[#])& /@ opened]
			], TrackedSymbols :> {opened}],
			Dynamic[Which[
				nRows > 0, controls[],
				run =!= "", Style["No training log with at least "<>ToString[max]<>" progress entries in "<>run, Bold],
				runs === {}, Style["No training logs in "<>root, Bold],
				True, Style["Select a training run in the menu", Bold]
			], TrackedSymbols :> {run, runs, nRows, keyList}]
		}, Spacings -> 1]
	], TrackedSymbols :> {loaded}],

	(*a reopened notebook shows the plot only when the package and the log of the run are in the kernel*)
	Initialization :> (loaded = MemberQ[$Packages, "QMRITools`"] && (run === "" || KeyExistsQ[trainLogCache, run]))
]]


(* ::Subsubsection::Closed:: *)
(*LoadLog*)


LoadLog[fol_, max_] := Block[{files, keys, log, length},
	(* Get a list of log files in the specified folder *)
	files = Sort[FileNames["*.json", fol]];

	(* Read the log files and extract the relevant information *)
	log = Select[(Select[Import[#, "Lines"], StringContainsQ[#, "ProgressFraction"] &] & /@ files), Length[#] > max &];
	If[log === {}, Return[$Failed, Block]];

	length = Accumulate[Length /@ log];

	(* Convert the log data into a list of associations with the learning rate times 1000 *)
	log = "[\n" <> StringDrop[StringRiffle[If[StringTake[#, -1] === "}", # <> ",", #] & /@ Flatten[log, 1], "\n"], -1] <> "\n]";
	log = Association /@ Import[Export[FileNameJoin[{$TemporaryDirectory, "log.json"}], log, "text"]];
	log = <|#, "LearningRate" -> 1000 #["LearningRate"]|>& /@ log;

	(* Get the unique keys (metrics) in the log data *)
	keys = Sort@DeleteDuplicates[Flatten[Keys /@ log]];

	{keys, log, length}
]


(* ::Subsection::Closed:: *)
(*SegmentDataGUI*)


SegmentDataGUI[] := DynamicModule[{inputFile, outputFile}, Block[{dat, vox, seg, status, diag, what},
	NotebookClose[segmentWindow];

	what = "Legs";

	diag = DialogNotebook[
		status = TextCell@"";
		{
			TextCell["Please enter the paths for the input and output files:"],

			Grid[{{
				TextCell["Status: "], Dynamic[status]
			}, {
				TextCell["Input File: "],
				InputField[Dynamic[inputFile], String, 
				FieldHint -> "Enter input file path", FieldSize -> {25, 1}],
				Button["Browse", inputFile = SystemDialogInput["FileOpen"], 
					Method -> "Queued"]
			}, {
				TextCell["Output File: "], 
				InputField[Dynamic[outputFile], String, 
				FieldHint -> "Enter output file path", 
				FieldSize -> {25, 1}],
				Button["Browse", outputFile = SystemDialogInput["FileSave"], 
					Method -> "Queued"]
			}, {
				TextCell["Segmentation type"], 
				PopupMenu[Dynamic[what], {"Legs", "UpperLegs", "LowerLegs", "Shoulder"}]
			},{
				Button["Start Segmentation, please be patient", 
					If[! NiiFileExistQ[inputFile], 
						MessageDialog["Input file could not be found."]
						,
						status = TextCell@"Importing";
						{dat, vox} = ImportNii[inputFile];
						status = TextCell@"Segmenting Data";
						seg = SegmentData[dat, what, TargetDevice -> "CPU"];
						status = TextCell@"Exporting";

						CopyFile[GetAssetLocation[$SegmentationGroups[what, "OutputLabels"]],
						ConvertExtension[outputFile, ".txt"], 
						OverwriteTarget -> True];
						ExportNii[seg, vox, outputFile];
						status = Button["Go to " <> FileBaseName@outputFile, 
							SystemOpen[DirectoryName@outputFile]];
					],
				Method -> "Queued"]
			}}, Alignment -> Left],
			Row[{
				DefaultButton[],
				CancelButton[]
			}]
		}
	];

	segmentWindow = CreateWindow[diag, WindowTitle -> "Muscle segmentation", WindowSize -> All];
];];


(* ::Subsection::Closed:: *)
(*RunMuscleMap*)


Options[RunMuscleMap] = {
	MuscleMapPythonEnvironment -> Automatic,
	MuscleMapPath -> Automatic,
	MuscleMapLabels -> False,
	TargetDevice -> "GPU",
	Monitor -> False
};

SyntaxInformation[RunMuscleMap] = {"ArgumentsPattern" -> {_, OptionsPattern[]}};


RunMuscleMap[input_, OptionsPattern[]] := Block[{
		pyEnvironment, scriptMuscleMap, inFile, outFolder, logFile,
		args, result, out, outMM, suffix, version, gpu, json,
		namMM, numMM, nam, num, lab, mon
	},

	mon = If[OptionValue[Monitor], MonitorFunction, List];

	(*resolve python environment*)
	pyEnvironment = OptionValue[MuscleMapPythonEnvironment];
	If[pyEnvironment === Automatic, pyEnvironment = FindMuscleMapEnv[]];
	If[pyEnvironment === $Failed, Message[RunMuscleMap::noEnv];
	Return[$Failed]];
	If[! FileExistsQ[pyEnvironment], 
	Message[RunMuscleMap::badEnv, pyEnvironment];
	Return[$Failed]];

	(*resolve mm_segment.py script location*)
	scriptMuscleMap = OptionValue[MuscleMapPath];
	If[scriptMuscleMap === Automatic, 
	scriptMuscleMap = FindMuscleMap[pyEnvironment]];
	If[scriptMuscleMap === $Failed, Message[RunMuscleMap::noScript];
	Return[$Failed]];
	If[! FileExistsQ[scriptMuscleMap], 
	Message[RunMuscleMap::badScript, scriptMuscleMap];
	Return[$Failed]];

	(*fixed settings for this first version*)
	suffix = "MMap";
	version = "1.4";
	gpu = If[OptionValue[TargetDevice] === "CPU", "N", "Y"];

	(*output folder+log file setup*)
	outFolder = FileNameJoin[{$TemporaryDirectory, "QMRIToolsMM"}];
	If[! DirectoryQ[outFolder], CreateDirectory[outFolder]];
	If[! DirectoryQ[outFolder], Message[RunMuscleMap::noOutFol, outFolder]; 
	Return[$Failed]];
	logFile = FileNameJoin[{outFolder, "MuscleMap.log"}];
	mon[outFolder, "MuscleMap output folder:"];

	(*prepare input file:
	either use path directly or export from Mathematica data*)
	If[StringQ[input],
		inFile = input,
		inFile = FileNameJoin[{outFolder, "MuscleMap.nii.gz"}];
		ExportNii[input[[1]], input[[2]], inFile];
	];

	(*expected output paths based on MuscleMap's naming convention*)
	outMM = FileNameJoin[{outFolder, StringReplace[FileNameTake[inFile], ".nii.gz" -> "_" <> suffix <> ".nii.gz"]}];
	(*build and run the command*)
	args = {pyEnvironment, scriptMuscleMap, "-i", inFile, "-o", outFolder, 
		"-g", gpu, "-v", version, "-x", suffix};
	mon["Running MuscleMap python script"];
	result = RunProcess[args, All];
	mon[result["ExitCode"], "MuscleMap finished, exit code:"];

	(*always write the log,regardless of success/failure*)
	Export[logFile,
	StringJoin["=== ", DateString[], " ===\n",
		"Command: ", StringRiffle[args, " "], "\n\n",
		"--- STDOUT ---\n", result["StandardOutput"], "\n\n",
		"--- STDERR ---\n", result["StandardError"], "\n"],
		"Text", "OverwriteTarget" -> True];

	(*check exit code before trusting any output files exist*)
	If[result["ExitCode"] != 0, 
	Message[RunMuscleMap::runFail, result["ExitCode"], logFile]; 
	Return[$Failed]];

	(*sanity check the expected output actually exists before importing*)
	If[! FileExistsQ[outMM], Message[RunMuscleMap::noOutput, outMM]; 
	Return[$Failed]];

	(*import the nii and json give the output*)
	mon[outMM, "Importing segmentation:"];
	out = First@ImportNii[outMM];
	mon[Dimensions[out], "Segmentation imported with dimensions:"];

	If[!OptionValue[MuscleMapLabels],
		mon["Importing MuscleMap labels"];
		{namMM, numMM} = ImportMMLabels[ Last@FileNames["*contrast_agnostic_wholebody_model.json", DirectoryName[scriptMuscleMap], Infinity]];
		mon["Importing QMRITools labels"];
		{nam, num} = ImportITKLabels["MuscleLabels"];
		mon["Getting segmentation labels"];
		lab = GetSegmentationLabels[out];
		mon["Replacing segmentation labels"];
		out = ReplaceSegmentations[out, lab, (lab /. Thread[numMM -> namMM]) /. Thread[nam -> num]];
	];
	mon["Importing json"];
	json = Import[StringReplace[outMM, ".nii.gz" -> ".json"], "RawJSON"];
	mon["MuscleMap done"];
	{out, json}
]


(*locate mm_segment.py via pip's editable-install metadata*)
FindMuscleMap[pyEnvironment_] := Block[{pipShow, editableLine, repoRoot},
	pipShow = RunProcess[{pyEnvironment, "-m", "pip", "show", "scripts"}, "StandardOutput"];
	editableLine = SelectFirst[StringSplit[pipShow, "\n"], StringStartsQ[#, "Editable project location:"] &];

	If[MissingQ[editableLine] || editableLine === Missing["NotFound"], Return[$Failed]];

	repoRoot = StringTrim[StringDrop[editableLine, StringLength["Editable project location:"]]];
	FileNameJoin[{repoRoot, "scripts", "mm_segment.py"}]
]


(*locate the MuscleMap conda environment in common install locations*)
FindMuscleMapEnv[] := Block[{possibleCondaRoots, envDir},
	possibleCondaRoots = {
		FileNameJoin[{$HomeDirectory, ".conda", "envs"}],
		FileNameJoin[{$HomeDirectory, "miniconda3", "envs"}],
		FileNameJoin[{$HomeDirectory, "anaconda3", "envs"}]
	};
	envDir = SelectFirst[FileNameJoin[{#, "MuscleMap"}] & /@ possibleCondaRoots, DirectoryQ];

	If[MissingQ[envDir], Return[$Failed]];
	FileNameJoin[{envDir, "python.exe"}]
]


ImportMMLabels[file_] := Block[{alt, labMM, anatMM, sideMM, numMM, nameMM},
	alt = {
		"gemelli and quadratus femoris" -> "quadratus femoris",
		"biceps femoris long head" -> "biceps femoris long",
		"biceps femoris short head" -> "biceps femoris short",
		"thoracolumbar multifidus" -> "transversospinalis",
		"extensor digitorum / hallucis longus" -> 
		"extensor digitorum longus",
		"peroneus longus" -> "fibularis longus",
		"semispinalis cervicis and multifidus" -> "semispinalis cervicis"
		};

	labMM = Import[file, "RawJSON"]["labels"];
	anatMM = labMM[[All, "anatomy"]] /. alt;
	sideMM = labMM[[All, "side"]];
	numMM = labMM[[All, "value"]];
	nameMM = (StringReplace[
		StringReplace[StringRiffle[#, " "], " " -> "_"], 
		"_No_side" -> ""] & /@ 
		Transpose[{Capitalize[anatMM, "AllWords"], Capitalize[sideMM]}]);

	{nameMM, numMM}
]


(* ::Section:: *)
(*End Package*)


End[]

EndPackage[]
