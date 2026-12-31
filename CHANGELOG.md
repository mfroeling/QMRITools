# QMRITools major versions

This page summarises what each major version of QMRITools brought, with a short entry for each minor release since
5.0. The full release notes and the paclet files are on the
[releases page](https://github.com/mfroeling/QMRITools/releases).

| Version | Released | Requires | Public functions and options |
| --- | --- | --- | --- |
| 5.0 | September 2026 | Wolfram Language 15.0+ | ~1000 |
| 4.0 | August 2024 | Wolfram Language 14.0+ | ~875 |
| 3.0 | December 2022 | Wolfram Language 13.0+ | ~750 |
| 2.0 | January 2019 | Mathematica 11.0+ | ~480 |
| 1.x | 2016–2018 (as DTITools) | Mathematica 11.3 | ~440 |

------------------------------------------------------------------------

## QMRITools 5.x updates

- **5.8.5** (December 2026): a new fit for `HarmonicDenoiseTensor`, which denoises the fibre directions of a muscle before
  the tractography. It takes the real voxel size into account, chooses its own step size and does a fixed number of steps. A
  complete leg scan with 76 muscles takes 2.6 times less time and about 8 times less memory per kernel. MD and FA do not
  change, but the denoised directions do, and with them the length, angle and density of the tracts. Use one version for a whole
  study. `MaxIterations` is now a list of two numbers, for the harmonic field and for the sources and sinks, by default
  `{10, 30}`. The options `GradientStepSize` and `Tolerance` of this function are gone.
  `MuscleBidsTractography` with `HarmonicDenoise` makes only the denoised tracts (`_trk_har.trk`), no longer also the tracts of
  the measured tensor (`_trk.trk`). Without the segmentation file it makes no tracts and says so in the log.
- **5.8.4** (December 2026): a more complete and much faster EPG T2 fit. `EPGExchange` adds the exchange of muscle water with
  the protons of proteins (magnetization transfer), with published values for muscle. `EPGPulseRelaxation` adds the
  relaxation during the pulses. The fit then follows the measured echoes better, and in the first tests on the thigh the
  water T2 differs less between left and right. Both are options of `EPGT2Fit` and keys of the Muscle-BIDS `Process` block, off by default.
  The dictionary search now also finds values between the T2 and B1 steps and is about 6 times faster, so a T2 step of
  0.5 ms is enough in Muscle-BIDS. `EPGSmoothB1 -> True` now uses 3 x 3 x 3 voxels, before it was 5 x 5 x 5, which made the
  T2 too long in small areas with a low B1. The fat calibration uses B1 from 0.3, before from 0.5, and follows the B1
  range of the fit. The new Muscle-BIDS key `EPGB1Range` sets this range, for protocols with a B1 above 1. These changes also apply with both new options off, so water T2 and
  B1 can differ from 5.8.3. Use one version and the same options for a whole study.
  `MuscleBidsMerge` is more than twice as fast with the same results: the stacks are registered in parallel, and so are left and
  right when the target stacks are joined. All steps of the pipeline that write several maps export them in parallel. The
  registration functions no longer compress their temporary files and only make the deformation field when it is imported.
  `MuscleBidsAnalysis` reads the maps and makes the images of the maps in parallel, which is about 1.5 times faster.
  `MakeSliceImages` no longer resets the random numbers of the kernel. After it the import of a nii.gz file could fail, which
  could stop the images of the analysis. `ImportNii` now also tries again when unpacking fails and gives a message when a file
  has no data. A merge without valid data is logged and gets an `error` check instead of `done`.
  `SegmentTracts` is about 4 times faster with the same result.
- **5.8.3** (December 2026): `DixonReconstruct` with both `DixonFatShift` and `DixonPhaseCorrection` now estimates the echo
  phase and the fat frequency shift in turns, three times. Before, each was estimated once and took up part of the other,
  which gave an error in the fat fraction and the water signal. Results with both options on differ from 5.8.2 and the
  fit takes longer. The shift is smoothed with a weighted fit per slice in place of a fixed kernel, which gives a cleaner `fatsh` map.
  `DixonFilterOutput` is now off by default: in simulations the median filter on the field maps made the fat fraction
  worse in voxels with 10% fat or more. R2 is still always limited to 1-200 1/s. This changes the fat fraction and the field maps of every
  Dixon reconstruction, so use one version for a whole study. `DixonFilterOutput -> True` gives the results of before.
  `MuscleBidsGUI` opens in its own window and kernel and has a button to browse to the study folder, `MuscleBidsGUI[]` opens
  it without a study. `BidsNewWindow -> False` shows it in the notebook as before. On Windows the steps now run
  in an independent process: they continue when the window is closed or crashes, and the window shows the run again when the
  study is opened. Two runs with different subjects can be active at the same time. The subject list of `SelectSubjects` is also fast for many subjects, shift click selects a range. Java now gets 1 GB of memory, which is needed to export large xls files.
  The script `MuscleBids.wls` has the new flags `--list`, `--dryrun` and `--nodatecheck`, shows each subject when it starts,
  and tells when nothing was found or when the result could not be checked. The Muscle-BIDS manual has a chapter about it.
- **5.8.2** (December 2026): `SegmentData` is faster and splits the data in fewer patches on the GPU. The memory estimate of the 3D
  networks is now based on measurements for the CPU and the GPU, and the automatic `MaxMemorySize` for the GPU is 6 GB, before
  it was 8 GB. An existing `MaxMemorySize` setting can give other patch sizes. `Monitor` also shows the time for the network
  preparation. `ClassifyData` and `SplitDataForSegmentation` accept `{data, vox, mask}` to use an existing mask, and
  `FindPatchDim` has the target device as optional fourth argument. The confidence of `SegmentData` and
  `ApplySegmentationNetwork`, and `PatchesToData` without labels, now give a normal array, before it was a `SparseArray`.
- **5.8.1** (December 2026): all 2D and 3D muscle segmentation networks of the shoulder, hip, upper leg and lower leg are
  newly trained. The 3D networks and the 2D hip network were already in 5.8, the other 2D networks are new. New
  segmentations can differ from those made with 5.6 or earlier. Muscle-BIDS Merge keeps the fasciculation map `fasc` 0 or
  1 and does not blend it where stacks overlap. Before, it was interpolated, which changed the number of events.
  Muscle-BIDS Analysis leaves the cell empty (`Missing[]` in the `.wxf`) when a muscle could not be measured, before it
  gave 0. Existing tables keep their zeros until Analysis is run again. Fixed: Dixon echoes with a 180 degree phase flip
  in only one leg are now detected and corrected.
- **5.8** (December 2026): includes the changes of 5.7 below. Muscle-BIDS keeps the T2 map that some Philips scanners store with the T2 echoes, as `t2scan`
  in ms next to the fit. Merge leaves out the maps in `Merging.Process` that do not exist, logs them and merges the
  rest, before it skipped the whole dataset. `Dixon-A` handles scans that store the same echo time for all echoes after
  the first, with the echo spacing from `EchoTime`. Merged scanner Dixon images (`watscan`, `fatscan`, `inphscan`,
  `outphscan`) are normalised between stacks. `DixonBipolar` set to false fits Dixon data without alternating readout
  direction, which prevents water-fat swaps in multi-acquisition scans. Muscle-BIDS segmentation uses
  `MirrorInference` by default, which can be switched off in the `Segment` block. Fixed: T2 data with a scanner T2 map in the same series was converted
  wrongly; a segmentation target that starts with a dataset key with an underscore gave a file name that tractography
  and analysis did not find; `DixonFatShift` caused water-fat swaps in nearly pure fat.
- **5.7** (not released, part of 5.8): a better EPG T2 fit and an optional fat frequency shift in the Dixon fit. The EPG fit
  simulates the slice profiles of the pulses for each B1. The fat signal is one peak with 15% water, or with the new
  `EPGFatModel` option `"Jcoupling"` a J-coupled fat spectrum with 10% water, which gives a better water T2 in muscle
  with much fat. Muscle-BIDS and the defaults of `EPGT2Fit` and `CreateT2Dictionary` use B1 from 0.3 to 1.0, because a B1
  above 1 gives nearly the same signal as one below 1.
  For `Dixon-A` with at least 6 echoes, `DixonFatShift` (off by default) fits the fat frequency shift relative to water
  and gives it as a map. `DixonPhaseCorrection` takes the order of the phase field, uses only lean muscle that fits the
  model, and is skipped when there is too little of it. Segmentation keeps the most certain label where parts overlap,
  and `MirrorInference` averages with the left-right mirrored data. `ReconstructCSIdata` reconstructs CSI list/data
  files, and `DenoiseCSIdata` takes 2D data. NIfTI compression is faster (`$NiiGzip`), and tracts are read and written
  in world coordinates, also for TrackVis (`ExportTrackVis`, `ImportTrackVis`). In Muscle-BIDS the analysis is faster,
  can use a second segmentation or Dixon dataset in its own block, and can be changed per subject; `MuscleBidsGUI` has
  a Subjects tab. `ShowTrainLog` switches between training runs. `Icefire` and `Berlin` colors are new. Fixed: Dixon
  echoes with a 180 degree phase flip are detected and corrected; a Dixon water-fat swap of one leg when the B0 echoes
  are three steps apart; the B1 model, regularization and initial values of the AMARES fit; the coil combination of CSI data; sign and voxel order of
  `DataToVector` for sparse data; the sign convention and spoiling of the J-coupling simulation; the analysis no longer
  uses the data of the previous file when an import fails; Convert skips diffusion data without bval or bvec and keeps
  the raw files. The versions 5.6.1-5.6.5 were not released.
  **EPG water T2, fat fraction and B1 change on a rerun, most in fatty muscle, so do not mix them with earlier results.
  Processed data is not redone by itself after changing `EPGFatModel`. Dixon fat fractions with phase correction,
  AMARES fits with B1, CSI reconstructions and new segmentations can also change.**
- **5.6** (December 2026): Muscle-BIDS keeps the scanner geometry from conversion to merge. NIfTI files carry the
  scanner position (`NiiFileGeometry`, `GeometryInfo`, `GeometryRescale`), and Merge orders, overlaps and cuts the
  stacks by that position. Stacks with another slice thickness are rescaled to that of most stacks, and a skipped merge
  writes an error check file. `SplitRegistration` gives the number of top stacks kept whole. Segmentation can run
  several methods side by side, including the new `"MuscleMap"` method, and the `"Registration"` method registers the
  whole target. `Dixon-A` also reads Siemens data and is the advised Dixon method. The Dixon echo phase correction is
  one quadratic field inside the IDEAL fit, and Dixon skips what it cannot do (empty masks, fewer than 3 echoes,
  unequal echo spacing) with a message instead of hanging. Convert skips combined magnitude-phase files (`_phMag`).
  `PCADeNoise` runs in parallel per slab or per random batch and uses less memory, the gradient GUI has up to 8 shells
  and a faster full-sphere flip, and `MuscleBidsGUI` selects a subject range and can run several steps in one go. Muscle
  BIDS manual version 2.3. Fixed: the DTI fit could write one stack's pre-processed data over the files of the next
  stack; dcm2niix is started from its own folder also when Windows blocks the current folder; the conversion log
  reports a failure when no nii files are made. There is no 5.5 release.
  **Dixon fat fractions with phase correction and Dixon-A data with repeated scans change on a rerun, and
  Registration segmentations are redone once. Merged data changes when the stacks have a scanner position. Data
  converted before 5.6 has none and is merged in config order, as before.**
- **5.4** (November 2026): the published fasciculation detection is back, with `ListActivations` and
  `RemoveActivations` to check and remove events. Muscle-BIDS steps check that their inputs are up to date. Dixon
  phase is set per leg, which fixes the remaining calf water-fat swaps and a left-right fat fraction bias.
  **Fasciculation counts from 4.5.3-5.3.0 and Dixon fat fractions from 5.3.0 change on a rerun.**
- **5.3** (November 2026): Dixon water-fat swap fixes, EPG T2 with a 90% lipid fat model, Muscle-BIDS output jsons
  that record their settings, and more config keys. **The EPG fat fraction is about 10% lower than before, and
  configs for older leg models need `Tractography.BoneLabel` set to `"Legs"`.**
- **5.2** (November 2026): one debug switch for all toolboxes (`$Debug`, `DebugPrint`), messages instead of prints,
  safer conversion of multi-echo spin echo DICOM in Muscle-BIDS, and a faster config and check GUI.
- **5.1** (October–November 2026): `MuscleBidsGUI` and check tools that follow the config file, Rician bias
  correction for denoising and DTI, decompression of compressed DICOM, and segmentation comparison tools.

------------------------------------------------------------------------

## QMRITools 5.0

About two years of development since 4.0. It adds three new toolboxes, makes deep learning segmentation a complete
train-and-deploy workflow, and turns Muscle-BIDS into an end-to-end pipeline from DICOM to per-muscle results.

### New toolboxes

- **NeuralNetworkTools**: general building blocks for neural networks, split out of SegmentationTools. It includes
  loss layers (cross-entropy, top-K, overlap losses), configurable activation layers, freezing encoder layers for
  transfer learning, copying trained weights between networks, and inspecting network nodes and features.
- **ShapeTools**: statistical shape models and meshes of segmented structures. You can build a shape model
  (`MakeShapeModel`), fit it to new data (`FitShapeModel`, `ApplyShapeModel`), and evaluate and plot it
  (`EvaluateModel`, `PlotShapeVariation`). It also builds and splits region meshes (`MakeRegionMesh`, `SplitRegionMesh`), makes muscle
  templates (`MakeMuscleTemplate`, `TemplateToVolume`), and plots meshes (`PlotMesh`, `MeshGridPlot`).
- **AmaresTools**: AMARES spectral fitting for MR spectroscopy, with basis construction, starting values, analytic
  Jacobians, and a parameter matrix you can edit to constrain the fit.

### Muscle segmentation

- New network architectures: UNET++ and strided-convolution downscaling.
- Training on several contrasts at once, and a better data preparation step (`MakeTrainData`).
- Masked pretraining (`MaskedPretraining`) with encoder freezing (`FreezeEncoderLayers`, `FreezeEncoderDepth`), for
  transfer learning to new contrasts or anatomies with little labelled data.
- Faster training: data loading and augmentation run in parallel background kernels (`UseParallelKernels`), and
  learning-rate restart cycles are supported (`RestartLearningCycle`).
- More anatomy, including shoulder segmentation. Anatomy groups and label handling were reworked, with configurable
  output labels, label checks (`CheckConfigLabels`), and merging of several segmentations (`JoinSegmentations`).
- Per-class confidence maps (`ClassConfidence`) and segmentation QC plots
  (`SegmentationCrossSection`, `SegmentationsPerSlice`).
- Distance-map-based mask tools (`MaskToDistanceMap`, `MaskFromDistanceMap`), `MaskVolume`, and more robust masking
  of data with very bright pixels.

### Muscle-BIDS

- `MuscleBidsAnalysis`: per-muscle extraction of quantitative values from processed data and segmentations.
- Tractography inside the BIDS pipeline (`BidsTractographyMethod`).
- T2 mapping in `MuscleBidsProcess`, plus better handling of multi-stack Dixon and DTI.
- Much better DICOM → BIDS conversion, including multiple sessions, repeated scans and protocol naming
  (`GetProtocolNames`, `ViewProtocolNames`).
- Configs can be split over several files and combined (`MergeConfig`).
- Command-line and batch use (`ParseCommandLine`, `ProcessSubjects`).
- Integration with MuscleMap (`RunMuscleMap`).

### Diffusion, IVIM and gradients

- Random permeable barrier model (RPBM) fitting with a dictionary approach (`CreateRPBMDictionary`,
  `FitRPBMDictionary`, `GetRPBMValues`).
- Correction for gradient non-linearity (`GradientCoilTensor`, `MakeGradientMaps`, `MakeGradientDerivatives`).
- Export of b-values and b-vectors (`ExportBvalvec`).

### Tractography

- Import and export of MRtrix `.tck` tract files (`ImportTCK`, `ExportTCK`).
- Tract measures: length, curvature and curvature maps (`TractLength`, `TractCurvature`, `TractCurvatureMap`).
- Endpoint density maps, filtering tracts by length, and fitting tract segments.
- Choice of integration method for each tract step (`TractMethod`).

### Fasciculation analysis

- Activation size can be set in voxels or as an area in mm² (`SizeMethod`), and with a voxel size the analysis also
  reports ROI volume, chance per dm³ and activation areas.

### Denoising and reconstruction

- `P2SDenoise` (self-supervised neural network denoising, formerly `NNDeNoise`), harmonic denoising of tensor data (`HarmonicDenoiseTensor`), and
  denoising of spectroscopic imaging data (`DenoiseCSI`).
- Noise prewhitening, SENSE smoothing and weighting, k-space averaging and zero-padding options in reconstruction.

### Spectroscopy and simulation

- `SpectraSimulator`, phase shifting of FIDs (`PhaseShiftFid`), and sinc profile plots.
- Extended phase graph (EPG) simulation now accounts for refocusing pulse phase (`EPGRefocussingPhase`).

### Plotting and general

- `LoessPlot` for smoothed trend plots with prediction intervals, `MeanStdRange`, `MinMaxRange`, and legend images.
- Proper support for the notebook dark mode.
- Log-file handling (`SetLogFile`, `SaveLogFile`), demo notebook helpers (`OpenDemonstrationNotebook`,
  `SetDemoDirectory`), and temporary file management (`ClearQMRIToolsTemp`).
- Performance updates.

### Breaking changes

- **Requires Wolfram Language 15.0 or newer.**
- **Renamed and removed functions.** Several function and option names were corrected to consistent spelling and a few functions were replaced. Code that uses the old names must be updated.
- **Muscle-BIDS config files.** Segmentation label handling and config merging changed. Check existing study configs
  against the examples in `QMRITools/BIDS Example/`.

------------------------------------------------------------------------

## QMRITools 4.0

This version introduced deep learning muscle segmentation.

- **SegmentationTools** (new): a CNN segmentation framework built on UNET-style networks, with
  `TrainSegmentationNetwork`, patch-based training and inference, data augmentation, `SegmentData` for automatic
  muscle segmentation, and scripts for running segmentation in batch.
- **ScientificColorData** (new): perceptually uniform scientific colour maps (Crameri) for all plotting functions.
- **Legacy** (new): old and rarely used functions moved here to keep the main toolboxes lean.
- Dixon reconstruction was rewritten to be more flexible: three-point phase correction, DCT phase unwrapping, a more
  stable bipolar reconstruction, and multi-stack Dixon.
- T2 mapping added to Muscle-BIDS processing, and scripts for multi-stack Dixon and DTI.
- Faster tractography and new tractography features.
- An interactive gradient design tool that runs in the free Wolfram Player.
- Requires Wolfram Language 14.0 or newer.

------------------------------------------------------------------------

## QMRITools 3.0

This version moved the toolbox to the modern paclet structure and introduced Muscle-BIDS.

- **MuscleBidsTools** (new): the Muscle-BIDS data structure and pipeline to convert, process and merge muscle MRI
  data from DICOM to analysis-ready data.
- **LoggingTools** (new): logging of processing steps for reproducible batch pipelines.
- **FasciculationTools** (new): detection and analysis of muscle fasciculations.
- **TractographyTools** (added in 2.x): fibre tractography directly in the Wolfram Language.
- **SpectroTools** and **ReconstructionTools** (added in 2.x): MR spectroscopy fitting and plotting, basis spectra,
  CSI tools, Hankel SVD, and reconstruction of raw list data with coil combination and SNR maps.
- **TaggingTools** (added in 2.x): analysis of tagged MRI.
- Neural-network-based denoising, multi-contrast registration with Elastix, and better Dixon handling of bipolar
  acquisitions.
- Refactored to the new paclet layout (`Kernel/*.wl`) with rebuilt documentation and guide pages.
- Requires Wolfram Language 13.0 or newer.

------------------------------------------------------------------------

## QMRITools 2.0

With this version DTITools was renamed to **QMRITools**, to reflect a scope wider than diffusion.

- Renamed from DTITools to QMRITools, with complete documentation and a full documentation rebuild.
- **TensorTools**, **JcouplingTools** and **CoilTools** added.
- Demonstration notebook and example data.
- Slice visualisation tools, rescaling of segmentations, and a complex EPG signal model that accounts for off-resonance.
- Published in the Journal of Open Source Software
  ([Froeling, JOSS 2019](https://joss.theoj.org/papers/ef8bfb6c31499845d353b6a5af0d6300)).

------------------------------------------------------------------------

## DTITools 1.x

The original toolbox, focused on diffusion tensor imaging of muscle, with toolboxes for cardiac, denoising, Dixon,
Elastix registration, gradients, IVIM, masking, NIfTI, plotting, processing, relaxometry and simulation.
