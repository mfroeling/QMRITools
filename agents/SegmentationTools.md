# SegmentationTools: agent guide

This is a map of [QMRITools/Kernel/SegmentationTools.wl](../QMRITools/Kernel/SegmentationTools.wl). The
file holds CNN muscle segmentation: inference, the training pipeline (including parallel batch producers and masked
self-supervised pretraining), training-data preparation, augmentation, evaluation metrics and visualisation. Read this
before changing that file.

- Find functions with a grep for `^Name\[`.
- Index of all agent docs: [AGENTS.md](../AGENTS.md). House style: [CodeStyle.md](CodeStyle.md). The main consumer of `SegmentData` is the BIDS pipeline:
  [MuscleBidsTools.md](MuscleBidsTools.md) §7.5.
- Network *construction* (`MakeUnet`, `AddLossLayer`, `ChangeNetDimensions`, `NetDimensions`, `ClassEncoder`/`ClassDecoder`/
  `ClassConfidence`, `MakeClassifyImage`, loss layers) lives in **NeuralNetworkTools.wl**. Segmentation label helpers
  (`SplitSegmentations`, `MergeSegmentations`, `ReplaceSegmentations`, `RemoveMaskOverlaps`, `RescaleSegmentation`,
  `GetSegmentationLabels`, `SmoothSegmentation`) live in **MaskingTools.wl**. Cropping and side splitting
  (`AutoCropData`, `ReverseCrop`, `FindCrop`, `ApplyCrop`, `CutData`, `FindMiddle`, `MonitorFunction`) live in
  **GeneralTools.wl**.

---

## 1. Rules

- Add or change anatomy in the tables (§3), not in code branches. Train and output label files must use the same names (§10).
- Pass `{data, vox}`: without `vox` nothing is rescaled (§4).
- All network inputs are normalised with `"Uniform"`, in training and inference (§4.2, §7).
- The training counters and monitor state are `Block` locals shared through dynamic scoping. Do not convert them to
  `Module` or move the helpers out of the call chain (§6.2).
- Never push the training display to the front end: a stalled notebook halts the training (§6.1).
- `nClass` and the test set come from the first training file on purpose (Q5). Dead producers are not relaunched (§6.2).
- The augmentation and masking choices are intentional (§8, CodeStyle.md §11).
- Splice master values with `With` in every `LinkWrite` (CodeStyle.md §5).

## 2. The five subsystems

| # | Subsystem | Entry points | Section |
| --- | --- | --- | --- |
| A | **Inference**: anatomy-aware whole-body segmentation | `SegmentData`, `SplitDataForSegmentation`, `ApplySegmentationNetwork`, `ClassifyData` | §4 |
| B | **Patching**: data ↔ patches, merging | `DataToPatches`, `PatchesToData`, `FindPatchDim` | §5 |
| C | **Training**: network training loop and batch producers | `TrainSegmentationNetwork`, `GetTrainData`, `AugmentTrainingData`, `FreezeEncoderLayers` | §6–§8 |
| D | **Data prep and QC**: nii pairs → `.wxf` training sets | `PrepareTrainingData`, `CheckSegmentation`, `Make*Image/Grid`, `ShowTrainLog` | §9 |
| E | **Metrics, labels and external tools** | `DiceSimilarity`, `JaccardSimilarity`, `SurfaceDistance`, `MakeDistanceMap`, `ImportITKLabels`, `MuscleLabelToName`, `RunMuscleMap`, `SegmentDataGUI` | §10 |

Typical user flows:

```wolfram
(* inference *)
seg = SegmentData[{data, vox}, "LegsHip", TargetDevice -> "GPU", SegmentationDimension -> "3D", Monitor -> True];

(* training *)
PrepareTrainingData[{labFol, datFol}, trainFol, InputLabels -> ..., OutputLabels -> ..., TrainVoxelSize -> {6, 1.5, 1.5}];
TrainSegmentationNetwork[{trainFol, outFol}, "Start", PatchSize -> {32, 96, 96}, BatchSize -> 2, RoundLength -> 256];
TrainSegmentationNetwork[{trainFol, outFol}, outFol];                    (* continue from the last saved _itt_ net *)
ShowTrainLog[outFol]
CopyTrainedNetwork[outFol, "UpperLeg", "3D"]                               (* install as a paclet asset *)

(* masked self-supervised pretraining, then transfer learning *)
TrainSegmentationNetwork[{trainFol, preFol}, "Start", MaskedPretraining -> True];
TrainSegmentationNetwork[{trainFol, outFol}, preFol <> "/..._final.wlnet", FreezeEncoderDepth -> 3];
```

## 3. Central tables: locations, groups, networks, labels

Everything anatomy-related is driven by three private tables. **Add or change anatomy here, not in code branches.**

```wolfram
$BodyPositionClasses = {"LowerLegs","Knee","UpperLegs","Hip","Torso","Shoulder","HeadNeck"};  (* classifier output order = index *)

$SegmentationLocations = <| loc -> <|"Net2D"->asset, "Net3D"->asset, "TrainLabels"->asset,
                                    "PositionClasses"->{classes that count as this loc}, "Offset"->{startShift, endShift} in mm|> |>
$SegmentationGroups    = <| what -> <|"Locations"->{loc..}, "Split"->"Find"|"Auto",
                                     "Classify"->"Position"|"Side"|"None", "OutputLabels"->asset|> |>
```

| Location | Net2D / Net3D asset (file) | TrainLabels asset | PositionClasses | Offset |
| --- | --- | --- | --- | --- |
| LowerLegs | `SegLegMuscle2D/3D` (N6_LowerLeg_*) | `LegLowerTrainLabels` | LowerLegs, Knee | {0,30} |
| UpperLegs | `SegThighMuscle2D/3D` (N5_UpperLeg_*) | `LegUpperTrainLabels` | Knee, UpperLegs | {-30,210} |
| Hip | `SegHipMuscle2D/3D` (N4_Hip_*) | `HipTrainLabels` | Hip, Torso | {-150,30} |
| Torso | *NotImplemented* | `TorsoTrainLabels` | Hip, Torso, Shoulder | {-30,0} |
| Shoulder | `SegShoulderMuscle2D/3D` (N2_Shoulder_*) | `ShoulderTrainLabels` | Torso, Shoulder, HeadNeck | {-30,0} |
| HeadNeck | *NotImplemented* | `HeadNeckTrainLabels` | Shoulder, HeadNeck | {-30,0} |
| Arm | 3D only `SegArmMuscle3D` (N7_Arm_3D) | `ArmTrainLabels` | – (no position classifier) | – |

`what` groups (the second argument of `SegmentData`, and the `Segment.Location` value in BIDS configs):

| Output label set | Groups (Locations / Split / Classify) |
| --- | --- |
| `MuscleLabels` (full body, S1) | `Body` (LowerLegs, UpperLegs, Hip, Shoulder / Auto / Position), `LegsBody`, `LegsHipBody`, `HipBody`, `UpperLegsBody`, `LowerLegsBody`, `ShoulderBody` |
| `MuscleLegLabels` (legacy legs, S2) | `Legs`, `LegsHip` (Find / Position), `UpperLegs`, `LowerLegs` (Find / Side), `Hip` (Auto / Side) |
| `MuscleShoulderLabels` (S3) | `Shoulder` (Auto / Side) |
| `MuscleArmLabels` (S4) | `Arm` (Auto / None) |

Assets are declared in [PacletInfo.wl](../QMRITools/PacletInfo.wl) (`"Body"` = `Body_Pos_Side.wlnet`, the
position/side classifier). They are resolved by `GetAssetLocation`. The label files are ITK-SNAP label text files.

`SegmentationInfo[what, dim]` (private, right after the tables) reports what `SegmentData` uses for a group: locations,
split, classify, the classifier and per location the network asset with its file name. `MuscleBidsSegmentI` writes it
into the segmentation json (MuscleBidsTools.md §7). Keep it in sync when the tables change shape.

`GetNeuralNet[name]` loads a net from a file path or an asset name and **caches it per session** through the
memoised helper `GetNeuralNetI`. `GetNeuralNet["Clear"]` resets the cache. NetGraph and NetChain inputs pass through
unchanged. Only a loaded net is cached, so a fixed asset is found again without a restart. `SegmentData` loads the
nets of the found locations before segmenting and returns `$Failed` with `SegmentData::net` when one does not load.

## 4. Inference pipeline (`SegmentData`)

```text
SegmentData[{data, vox}, what, opts]            overloads: data | {data,vox} | data,vox ; what default "Body"
  SetMXenvironment["StartSegment"]               MXNet env vars (Reset at the end)
  4D -> data[[All,1]]
  rescale vox -> {6,1.5,1.5} (3D) or {vox1,1.5,1.5} (2D)   ONLY if vox =!= {1,1,1}
  Mask[..,10] -> MaskData -> AutoCropData
  SplitDataForSegmentation[{data, vox, mask}, what]  -> {{patches, pts, dim}, loc}   (§4.1), mask is reused by ClassifyData
  check Net2D/Net3D exists for every loc, else Return[$Failed]
  per part: ApplySegmentationNetwork[part, netAsset, NetworkOutput->...]      (§4.2)
            ReplaceLabels[seg, {loc, side}, what]                             train labels -> output labels
  KeepMostCertain[seg, conf, pts, dim]          only with > 1 part: in overlaps the label with the highest ClassConfidence
                                                wins, background does not compete, ties go to the largest label (§5);
                                                the confidence of the removed labels is removed too, so "Both" gives that of the kept label
  PatchesToData[segs, pts, dim, allLabels]      per-label largest component, overlaps resolved (§5)
  ReverseCrop -> RescaleSegmentation back to original dims
  NetworkOutput -> "Both" returns {seg, conf}; anything else returns seg only
```

Key facts:

- **Without `vox` no rescaling happens.** `SegmentData[data]` assumes `data` is already at network resolution. The
  BIDS pipeline always passes `{data, vox}`.
- An invalid `SegmentationDimension` silently falls back to `"2D"`.
- A group containing a location without a net for the chosen dimension (`Torso`, `HeadNeck`, or `Arm` in 2D) returns
  `$Failed`.

### 4.1 `SplitDataForSegmentation`

1. The group's `Classify` setting decides how the body is classified:
   - `"Position"` → `ClassifyData[data,"Body"]` → `{side, {{loc, {startSlice, endSlice}}..}}`
   - `"Side"` → side only, and every location covers all slices
   - `"None"` → `"Both"`, all slices
2. If the side is `"Both"`, the data is cut into right/left with `CutData`. `Split "Find"` uses `FindMiddle` (legs).
   `"Auto"` cuts in the middle of the image. The overlap is `SplitOverlap` (0.05) × width.
3. For each side × location, the slices are selected and then `CropPart` autocrops the part. `pts` holds the part's
   ranges in full-volume coordinates.
4. Output: `{{parts, pts, dim}, {{loc, side}..}}`. The `data, seg` overloads split a segmentation identically, for
   making training data.

`ClassifyData` runs the `"Body"` classifier on 2D slice images (`MakeClassifyImage`). It returns per-slice
`"Side"` and `"Position"` values. With `{data, vox, mask}` it uses that mask, otherwise it makes one. The side is the most frequent value. **The classifier always runs on CPU.**
`SplitDataForSegmentation` hard-codes `TargetDevice->"CPU"` for it.

`FindBodyPos` fits a monotone integer staircase to the noisy per-slice position labels with
`LinearOptimization` (an fit with jumps of 0 or 1, at most one jump per 4 consecutive slices, restricted to the
largest gap-free run of observed labels). Each location's slice range is the union of its `PositionClasses`, shifted
by `Offset` (mm, converted with the slice thickness; `$DefaultVoxelSize` = {5, 1, 1} when no vox is given, rather too
small than too big so nothing is cut). UpperLegs does not use the Hip class: its end is 210 mm past the UpperLegs class,
so the thigh net does not run over the whole pelvis, where it was never trained. Legacy class names `"Lower"`/`"Upper"` are mapped to `LowerLegs`/`UpperLegs`.

### 4.2 `ApplySegmentationNetwork`

- Single dataset: accepts an array, a nii path, or a 4D array (takes `[[All,1]]`). It autocrops, pads by
  `DataPadding`, then calls `FindPatchDim` to pick the **largest patch that fits `MaxMemorySize`** (default 32 GB on
  CPU, 6 GB on GPU). `ChangeNetDimensions` resizes the net, `DataToPatches` cuts the data, each patch is normalised
  (`NormalizeData[.., "Uniform"]`; for a 2D net each slice on its own, as in training), and the patches go through the net (`WorkingPrecision` is `"Mixed"` on a Windows
  GPU, otherwise `"Real32"`).
- `NetworkOutput`:
  - `"Segmentation"` → `ClassDecoder`, merged per label
  - `"Confidence"` → `ClassConfidence`, averaged
  - `"Both"`
  - `"Volume"` → a raw averaged volume (for pretrained reconstruction nets)
- `MirrorInference -> True` (default `False`, also on `SegmentData`; on by default in Muscle-BIDS) runs each patch a second time left-right mirrored and
  averages the class probabilities before `ClassDecoder`/`ClassConfidence`. Doubles the network time. Last axis only, the
  only flip used in training (§8): level 4 of the net input (`{1,z,y,x}`, 2D `{z,1,y,x}`) and level 3 of its output
  (`{z,y,x,class}`); a net trained with `"Flip" -> False` should not use it.
- The third argument `node` returns the activation of a named layer for the **first patch only** (for debugging and
  feature inspection).
- Folder mode `ApplySegmentationNetwork[{datFol,outFol} | {{datFol,outFol},{inTag,outTag}} | {{..},startIndex}, net]`
  processes `*<inTag>.nii.gz` (default tags `data` → `label_NN`) and also writes a `.png` grid per file.

`FindPatchDim`: patch sizes are multiples of the net's downsampling factor
(`Input / MinEncodingOut`). A 2D net uses the full slice. For a 3D net, when over budget, it shrinks z first (down to
about ¼ of the in-plane size), then the larger in-plane dimension (down to 75 % of the ratio), then the other. The
memory of a 3D net is `fixed + scale * netMem`, with `netMem` all layer outputs and weights in 16 bit, scaled from the
stored patch size to the new one, so the net is not built for it. The same value is
used for the budget (90% of the limit) and the report. `{fixed, scale}` is measured per device (argument `dev`):
`{1.1, 0.32}` on the GPU, first call, and `{1., 1.15}` on the CPU. On the GPU `"Mixed"` uses the same memory as
`"Real32"`. Measure again when the net architecture or the Mathematica version changes: peak `nvidia-smi` memory minus
idle, in a fresh kernel with `SetMXenvironment["StartSegment"]`. The 2D estimate is not calibrated.

## 5. Patching

- `GetPatchRangeI`: the number of patches per dimension is `Ceiling[(dim-2pad)/(patch-2pad)] + PatchNumber`, spread
  evenly. If `dim <= patch`, there is one range `{1,dim}` and the patch is **zero-padded on the right** by `GetPatch`.
- `DataToPatches[dat, patch, nPatch|"All", PatchNumber->, PatchPadding->]` returns `{patches, ranges}`. Passing
  `ranges` instead extracts at known positions. That is how the segmentation is cut identically to the data.
- `PatchesToData[patches, ranges, dim]` **averages** overlaps (`AveragePatches`, zeros do not count) and clips
  the right-side padding. It returns a packed array: the confidence has a value in every voxel, sparse is slower and larger.
  Binary label masks stay sparse (`PatchesToDataI`), a normal array per label would fill the memory.
- `PatchesToData[patches, ranges, dim, labels]` works **per label**: it merges each label's binary masks, keeps only
  the largest connected component (`SmoothMask[MaskComponents->1]`), resolves overlaps (`RemoveMaskOverlaps`), and
  calls `MergeSegmentations`. **This is where "one cluster per muscle" is enforced.**

## 6. Training: `TrainSegmentationNetwork`

### 6.1 Sequence

1. `SetMXenvironment["StartTrain"]`. Options are split into `MakeUnet` options (`netOpts`, via `FilterRules`) and
   training options. All option values are written to `<name>_settings.txt`.
2. Training files: `*.wxf` in `inFol` (a string or a list of folders). A missing or empty folder gives `::empty` and is
   skipped. Each file is `{data, seg, vox}` as written by
   `PrepareTrainingData`.
3. **Test set**: made by `MakeTestData` from the **first file** (2D: about 9 slices; 3D: a slab of 2×patch depth) and
   saved as `<name>_testSet.nii`. It is reused if its dimensions match the patch.
4. **Network properties from the first file** (intentional: all training files must hold every label, as guaranteed by
   `PrepareTrainingData`): `nClass = Max[label]+1` (or 1 when pretraining).
   `nChan = 1` always. `MultiChannel` has no effect yet; 4D data trains on a random channel per sample (Q3).
5. `netCont` can be:
   - `"Start"` → `MakeUnet[nChan, nClass, patch, netOpts]`
   - a `NetGraph`
   - a `.wlnet` file
   - a previous output folder: the last `*_itt_NNNN.wlnet` is loaded and `ittTrain` is parsed from its name
   Fewer than 5 remaining rounds → `::itt`. `MaxTrainingRounds` is an **absolute** round count.
6. Loss list:
   - `All` = `{Dice, MSD, Tversky, CE, Jaccard, Focal}`
   - pretraining = `{MSDM, MAEM}` (masked losses)
   - otherwise validated against `{Dice, MSD, MAE, MSDM, MAEM, Tversky, CE, Jaccard, Focal, TopK}`
7. `ChangeNetDimensions` (patch, channels, classes), then `NetInitialize[Kaiming]`. Only *uninitialised* arrays are
   initialised, so continued weights are kept.
8. `FreezeEncoderDepth` (only when `netCont =!= "Start"`) → `FreezeEncoderLayers[net, n, chanIn === nChan]` → the
   `"start"` + `enc_1..enc_n` learning-rate multipliers are set to 0. The `"start"` layer is left trainable if the
   channel count changed. `AddLossLayer` nests the net under `"net"`, so the multiplier keys are prefixed with
   `{"net", …}`.
9. `monitorFunction` runs every `MonitorInterval` rounds. It increments `ittTrain`, runs the test set on CPU, exports
   `_itt_NNNN.nii/.png/.wlnet`, and deletes the `.wlnet` from 2 intervals earlier. `showRound` shows
   the producer counts and the figure as two `Dynamic` cells and sets a long `DynamicEvaluationTimeout` for the front end
   session: `NetTrain` blocks the kernel longer than the default timeout, which gives the "Abort Dynamic Evaluation"
   popup for any `Dynamic` on screen. The figure is only sent when `im` changes, since a notebook that stalls while
   receiving it blocks the training. Don't push the display from the training (`NotebookWrite`, `Cells`,
   `PrintTemporary` per update): those calls wait for the front end, `TimeConstrained` does not stop them, and an
   unresponsive notebook then halts the training.
10. `batchFunction[n]` = `GetTrainData[data, n, {patch, nClass}, PatchesPerSet, AugmentData, PadData, MaskedPretraining]`.
11. `OneCycleSchedule[roundLength/batch, rounds, ittTrain]` gives a learning-rate multiplier: a cosine warm-up from
    0.2→1 over 15 %, a plateau to 30 %, a cosine decay to 0.1 at 95 %, then 0.1. By default a continued run resumes
    mid-cycle. `RestartLearningCycle->True` fits a new cycle to the remaining rounds.
12. Validation set: `Min[50, 0.2 RoundLength]` samples, saved as `<name>_validation.wxf`. It is reused only when
    continuing (`ittTrain>0`) and the dimensions match.
13. `NetTrain[net, {batchSource, "RoundLength"->…}, All, ADAM(L2, schedule, β 0.9/0.998, ε 1e-4, clip 1),
    WorkingPrecision "Mixed", TrainingProgressReporting -> <ISO-date>.json]`.
14. Export `<name>_trained.wxf` (the full NetTrain result), `_final.wlnet`, and `_final.onnx`.

Output folder content (`<name>` = the output folder's base name): `<name>_settings.txt`, `_testSet.nii`,
`_validation.wxf`, `_itt_NNNN.{nii,png,wlnet}` (only the last 2 wlnets are kept), `<yyyymmddThhmmss>.json` logs (read
by `ShowTrainLog`), `_trained.wxf`, `_final.wlnet`, `_final.onnx`.

### 6.2 Batch sources: `UseParallelKernels`

| Value | Path | How batches reach NetTrain |
| --- | --- | --- |
| `False` | in-process | NetTrain calls `batchFunction` directly (serial augmentation) |
| `True` (**default**) or `{True, n}` | **raw WSTP links** (`LinkLaunch`) | `LaunchTrainingKernels` starts `$ProcessorCount` (or n) kernels, each loads `QMRIToolsDev``/`QMRITools`` + `SetMXenvironment`. `LoadTrainData` sends each link its file share (`PartitionProducerFiles`: files repeated so each link gets ≥ 3, randomly partitioned) and defines `batchFunctionL[n]` remotely with patch/opts spliced in through `With`. NetTrain's source is `GetFromBatchQueueL`: round-robin `LinkReadyQ` polling that re-requests a batch right after reading one |
| `"Parallel"` or `{"Parallel", n}` | legacy Parallel framework | `CloseKernels[]`, `LaunchKernels[n+1]`, `SetSharedVariable` queues `queue1..n` plus `produced/used/ready/…`. `GetKernels` submits n producer loops and 1 trainer kernel that runs `trainFunc` and polls `ready[[i]]` |

Robustness rules shared by both parallel paths:

- A producer returning `Null` 10 times closes that link (`::nullbatch`). `$Failed` marks it dead immediately.
- 20 s without any batch → `Abort[]`.
- The link path wraps training in `CheckAbort` and always `LinkClose`s.
- There is no relauncher for dead producers (a deliberate decision).
- **The `index`, `deadL`, `nullCount`, `used`, `produced`, `activeProducers` counters are `TrainSegmentationNetwork`
  `Block` locals** that `GetFromBatchQueueL` (and the `producerStatus` display) read and mutate through **dynamic
  scoping**. The same holds for `monitorFunction`, which mutates `ittTrain`, `im`, `testSeg` and others. This works
  *because* the code uses `Block`. Do not convert these to `Module` or move the helpers out of the call chain without
  passing the state explicitly.
- Anything sent with `LinkWrite[link, Unevaluated[...]]` must have its master values spliced with `With` (CodeStyle.md
  §5). On the remote kernel, `data` and `batchFunctionL` are intentionally global.
- Machine gotcha: set the front-end option "Launch parallel kernels" to *not* "At startup". Otherwise every linked
  kernel spawns its own pool.

## 7. `GetTrainData` and patch sampling

```text
GetTrainData[dataSets, nBatch, {patch, nClass}, PatchesPerSet, AugmentData, PadData, MaskedPretraining]
  repeat until nBatch samples:
    pick a random dataset: a .wxf path (Import) | {dat.nii, seg.nii} | in-memory {dat, seg, vox}
    4D data -> ONE random channel (multichannel is not really supported, see Q3)
    AugmentTrainingData (on the whole volume)
    PatchTrainingData -> PatchesPerSet patches from the overlap grid (PatchNumber->2), each chosen to contain a random
      voxel of a random label (GetLabelPatchRanges), so small muscles count as much as large ones; pretraining or no
      labels: random grid patches; 2D: full-slice patch, random slices on purpose, picking slices by label would
      mean the net never sees a slice without muscle
    drop all-zero patches
  random subsample to nBatch; optional AddPadding (PadData: zero a random 0..p top/bottom slab in 30% of samples)
  NormalizeData "Uniform" per sample
  segmentation mode: target = ClassEncoder[seg, nClass] (or seg+1 if nClass False), Byte NumericArray
  pretraining mode:  mask = MakeBlockMask; input = data(1-mask) + mask*(noise or 0, 50/50); target = clean*mask
  returns {NumericArray[{input}] -> NumericArray[target] ..}   (input gets a leading channel axis of 1)
```

`AugmentData`: `True`/`False`, `"2D"` (in-plane only: no out-of-plane rotation and no z-scaling), or `"3D"`.

## 8. Augmentation (`AugmentTrainingData`)

The switches are `AugmentationDefaults` = `Flip, Rotate, Scale, Noise, Blur, Bias` (all True). Pass `True`/`False`
or a partial association. Each step fires with probability 0.5 (`Coin[]`):

| Step | What it does |
| --- | --- |
| Flip | `ReverseC`: reverses the **last axis only** (left-right) |
| Rotate | z ±30°. y/x ±15° (not in 2D mode) |
| Scale | per axis 0.6–1.6 (z not in 2D mode). Transforms use `DataTransformation` (data: order 1, seg: order 0) followed by a crop |
| Blur | Gaussian blur σ 0.5–2, or an unsharp-mask sharpen of the foreground (50/50) |
| Bias | `BiasField[dim, amp]`: smooth multiplicative field from 3–6 random points per direction, amplitude 0.2–0.6; never exceeds 1 ± amp. Don't make it by smoothing per-voxel noise, that averages to about 1 % |
| Noise | `AddSaltAndRice`: Rician noise at SNR 5–50, plus salt/pepper in 50 % of cases (`SaltAndRiceC` writes 1./0.) |

- In `"MaskedPretraining"` mode it returns `{corrupted, clean}`, where *clean* is the data **after the geometric steps
  but before blur/bias/noise**.
- Data-only calls (`seg === 1`) return only the data.
- `MakeBlockMask[dim, n]` / `makeBoxC`: randomly rotated boxes plus scattered noise points until the target count
  (`2·RandomReal[{.1,.5}]·voxels`, before deduplication) is reached.

**Intentional designs (do not "fix")**: salt/pepper at 1./0. (data is pre-scaled so Q99 = 1); last-axis-only flip; wide 0.6–1.6 scale range; the `2x` factor
in `MakeBlockMask`; target = `clean·mask` without dilation (dilation was tried and reverted); mask fill applied to the
background too. Details are in CodeStyle.md §11.

## 9. Training data preparation and QC

Optional first step, `MakeTrainData[{{d1, d2, n}..}]` (WIP): builds 4D contrast-blended data (for example Dixon
outph→inph and wat→fat blends as channels). This is the intended input for the random-channel training (§7).

`PrepareTrainingData[{labFol, datFol}, outFol]`:

1. Finds `*<LabelTag>.nii.gz` files and matches each to a `*<DataTag>.nii.gz` file by replacing the tag in the name.
2. Checks that voxel sizes and dimensions agree.
3. `PrepTrainData`: rescales to `TrainVoxelSize`, crops to the dilated body mask, and remaps labels
   `InputLabels → OutputLabels` (Automatic = keep).
4. `SelectTrainData`: keeps the slice range where ≥ `SegmentationsPerSlice` labels are present, ±8 slices.
5. `CheckSegmentation` flags labels with more than one component or with holes. The colour legend is red = both,
   purple = n>1, blue = hole.
6. Optional `SmoothSegmentation` cleanup (`CleanUpSegmentations`).
7. Writes `name[_OutputTag]_data.nii`, `_label.nii`, `.png`, and `.wxf` (`{Real32 data, Integer16 seg, vox}`), plus
   `summary.png`. `TestRun->True` only analyses.

Visualisation: `MakeChannelImage` (middle slice, 1–99 % window), `MakeClassImage` (RomaO colours with
even/odd interleaving, middle slice), `MakeChannelClassImage` (40 % overlay), and `MakeChannelClassGrid` /
`MakeChannelGrid` (an n×n or {n,m} grid of slices through the shared `GridLayout`). These grids produce the training
monitor PNGs and the BIDS `_grid` images.

`ShowTrainLog[folder, minEntries]`: a `DynamicModule` viewer of the `*.json` NetTrain logs of training runs, with
`LoadLog` stitching the logs of one run together. A menu lists the folder and its subfolders that hold logs; nothing
is loaded until one is picked, unless the folder holds a log itself. Picking a run loads it and adds a tab for it. The
tabs switch between loaded runs from the kernel cache; Reload reads the shown run again, Unload removes its tab and its
cached log. The first loaded run gets its full range. Gridlines mark log boundaries. It offers loss/metric toggles, log scale, Gaussian smoothing, browse and export
to `TrainLogPlot.png`. A run without a log of at least `minEntries` entries shows a line, not a message, and gets no tab.

- Switching runs keeps all settings, the X and Y ranges too, so runs compare on the same axes. The selected metrics keep
  their order, so each keeps its colour; a metric the run lacks is dropped. Slider bounds grow to hold a kept range,
  and the autoscale buttons fit the range to the shown run.
- `PlotHighlighting -> None` on purpose: with hover highlighting the front end crashed (`abort` in `WolframNB`) on
  switching to a run whose curves did not fit the kept plot range. The default `Automatic` also highlights.
- The logs stay in the kernel (`trainLogCache`, by folder: keys, log, boundaries); the notebook saves only folders and
  settings. No assignments inside a `Dynamic`, and no slider bound depends on its own slider's value.
- Reopened, it shows a **Load training log** button until the package and the log are in the kernel, like
  `MuscleBidsGUI` (MuscleBidsTools.md §9). Other tabs read their log on the first click.

## 10. Metrics, labels, external tools

- `DiceSimilarity` / `JaccardSimilarity`: per class, with **+1 smoothing** in numerator and denominator, so two empty
  segmentations score 1. A single class uses a compiled function. A list of classes uses `ClassOverlap`, which gets the
  intersections and sizes of all classes from three `Counts` calls (each voxel pair encoded as one integer), about
  100x faster than a pass per class.
- `SurfaceDistance` gives symmetric surface distances between `GetEdge` perimeters (scaled by vox). `Method` is
  `Mean | Median | RMS | HD | HD95` (default) `| Std`, or a list of them. It returns `"noSeg"` if either
  segmentation is empty. The list-of-classes form gets every label's bounding box once with `LabelBoxes` (positions
  sorted by label), crops both volumes to the union box per class and calls `SurfaceDistanceI` (edges, `Nearest`,
  distances). The single-class form crops with `FindCrop` and calls the same `SurfaceDistanceI`.
- `CompareSegmentations[ref, pred, (labs,) vox]` gives a Dataset (row per label, column per measure). The `Method` option
  takes `"Dice"`, `"Jaccard"` or any `SurfaceDistance` method, or a list (default `{"Dice", "HD95"}`). With an
  association of named segmentations, `CompareSegmentations[segs, vox]` compares every pair on the labels common to all
  (`CommonLabels`) and returns `"a vs b" -> Dataset`. A label missing in one segmentation gives `"noSeg"` for the
  surface measures.
- `ReplaceSegmentations` / `SelectSegmentations` (MaskingTools) relabel a dense label volume with a lookup table and
  only split into masks when `join` is False. Split `{masks, labels}` input still takes the select-and-rename path.
  Labels must be non-negative integers for the lookup.
- `MakeDistanceMap[mask, vox, DistanceRange->Automatic|All|0|n]` returns a signed distance to the mask edge:
  positive inside the mask, negative outside.
- `ImportITKLabels[file|asset, "Labels"|"Names"|"List"]` parses ITK-SNAP label files. Names become
  `Capitalized_Words_Side`. `MuscleLabelToName` and `MuscleNameToLabel` build on it (default asset `MuscleLegLabels`).
- `ReplaceLabels` maps network labels to output labels **by name**: train label → name via the location's
  `TrainLabels` → the number of `name` or `name_<side>` in the group's `OutputLabels`. **Label names in the train and
  output label files must correspond.**
- `CopyTrainedNetwork[fileOrFolder, loc, dim]` copies the newest `.wlnet` into
  `QMRITools/NeuralNetworks/N#_<loc>_<dim>.wlnet`. `loc` uses the file-name vocabulary (`UpperLeg`, `LowerLeg`,
  `Arm`, `PosSide`, …), which is **not** the same as the `$SegmentationLocations` keys. The `dim` argument is required
  for segmentation nets.
- `RunMuscleMap[file | {data, vox}]` shells out to an external MuscleMap conda environment (auto-detected in
  `~/.conda|miniconda3|anaconda3/envs/MuscleMap`; the script is found through `pip show scripts`). It works in
  `$TemporaryDirectory/QMRIToolsMM` and writes a log. Labels are converted to the QMRITools `MuscleLabels` through
  name matching (`ImportMMLabels` alias table) unless `MuscleMapLabels->True`. `TargetDevice` (`"GPU"` default, `"CPU"`) sets the `-g` flag of `mm_segment.py` and
  `Monitor->True` reports the steps through `MonitorFunction`. It returns `{seg, json}`.
- `SegmentDataGUI[]` is a simple dialog (Legs/UpperLegs/LowerLegs/Shoulder, CPU only). See Q2.

## 11. Recipes

**Add a body location or a new network:**

1. Prepare the data (`PrepareTrainingData` with `OutputLabels` in a new `<Loc>TrainLabels` label file) and train.
2. `CopyTrainedNetwork[outFol, "<FileLoc>", "3D"]`. If the location is new, extend the `Switch` in
   `CopyTrainedNetwork` with the next `N#_` prefix.
3. Register the net and label assets in `PacletInfo.wl`.
4. Add an entry to `$SegmentationLocations` (`Net2D`/`Net3D`, `TrainLabels`, `PositionClasses`, `Offset`) and add the
   location to the relevant `$SegmentationGroups`, or create a group. No code branches are needed: `SegmentData`,
   `SplitDataForSegmentation`, `FindBodyPos` and `ReplaceLabels` are all table-driven.
5. Make sure the train label names exist, with or without `_Left`/`_Right`, in the group's `OutputLabels` file.
6. If it needs a new *position class*, the `"Body"` classifier must be retrained and `$BodyPositionClasses` updated
   (order = classifier index).
7. Update the `SegmentData` usage string and MuscleBidsTools.md (`Segment.Location`).

**Add an augmentation:** add a key to `AugmentationDefaults` and a `Coin[]`-gated block in `AugmentTrainingDataI`
that keeps data and seg consistent (geometric steps must transform both; intensity steps touch data only and come
after `datC` is captured for pretraining).

**Add a loss:** implement it in NeuralNetworkTools (`AddLossLayer`) and add the name to the validation list in
`TrainSegmentationNetwork` and to the `::loss` message and usage.

**Debug training throughput:** use `UseParallelKernels -> {True, 2}` for a small-scale run, watch the
producer-status grid (Produced/Used per link), and check `ReadLinkL` timeouts (120 s at launch).

## 12. Function index

| Function | Role |
| --- | --- |
| `$BodyPositionClasses`, `$SegmentationLocations`, `$SegmentationGroups` | anatomy tables (`$SegmentationGroups` stays private; public `$SegmentationLabels` maps each valid `what` to its output labels asset, used by `scripts/Segment_Nii.wls`) |
| `CopyTrainedNetwork` | install a trained net |
| `GetNeuralNet` / `GetNeuralNetI` / `NeuralNetFunc` | cached net loading |
| `ImportITKLabels`, `MuscleLabelToName`, `MuscleNameToLabel` | label files |
| `ClassifyData`, `FindBodyPos` | body position/side |
| `PatchesToData`, `PatchesToDataI`, `AveragePatches` | patches → volume |
| `DataToPatches`, `GetPatch`, `GetPatchRanges`, `GetPatchRangeI` | volume → patches |
| `SetMXenvironment` | MXNet env presets `StartSegment`/`StartTrain`/`Reset` |
| `SegmentData` | inference entry |
| `KeepMostCertain` | resolve overlapping parts by confidence |
| `ReplaceLabels` | train → output labels |
| `SplitDataForSegmentation`, `CropPart` | anatomical splitting |
| `ApplySegmentationNetwork` | run a net on data or a folder |
| `FindPatchDim` | memory-bounded patch size |
| `TrainSegmentationNetwork` | training entry |
| `MakeTestData` | monitor test slab |
| `FreezeEncoderLayers` | transfer-learning LR multipliers |
| `OneCycleSchedule`, `OneCycleValue` | LR schedule closure + phase function |
| `LaunchTrainingKernels`, `ReadLinkL` | producer kernel start / link read |
| `LoadTrainData`, `PartitionProducerFiles` | data distribution + validation |
| `GetFromBatchQueueL` | link batch source |
| `GetKernels` | legacy Parallel producers + trainer |
| `AugmentTrainingData(I)`, `Coin`, `CoinN`, `ReverseC`, `AddSaltAndRice`, `SaltAndRiceC` | augmentation |
| `MakeBlockMask`, `makeBoxC` | pretraining masks |
| `AugmentImageData` | 2D image augmentation (classifier training) |
| `GetTrainData`, `AddPadding`, `PatchTrainingData` | batch generation |
| `PrepareTrainingData`, `SelectTrainData`, `PrepTrainData`, `CheckSegmentation` | data prep and QC |
| `GridLayout`, `MakeChannelClassGrid`, `MakeChannelGrid`, `MakeChannelClassImage`, `MakeClassImage`, `MakeChannelImage` | images |
| `MakeTrainData`, `NormDat` | contrast-blended multi-channel training data (WIP), input for `PrepareTrainingData` |
| `DiceSimilarity(C)`, `JaccardSimilarity(C)`, `ClassOverlap`, `CompareSegmentations`, `CommonLabels`, `SurfaceDistance`, `SurfaceDistanceI`, `LabelBoxes`, `SufDistFunc`, `GetEdge` | metrics |
| `MakeDistanceMap`, `DistFun` | signed distance |
| `ShowTrainLog`, `LoadLog` | training log viewer |
| `SegmentDataGUI` | dialog |
| `RunMuscleMap`, `FindMuscleMap`, `FindMuscleMapEnv`, `ImportMMLabels` | external MuscleMap |

## 13. Quirks: open and intentional

✔ = confirmed with wolframscript. Ask the user before fixing an open one.

| # | Where | Issue |
| --- | --- | --- |
| Q2 ✔ | `SegmentDataGUI` | **Fixed** asset name. **The GUI is dormant work in progress** (4 regions, CPU only, no vox passed). Only minimal fixes; ask before polishing. |
| Q3 ✔ | `MultiChannel` | **Resolved: deferred.** It was a silent no-op (`ArrayDepth` on the ragged `{dat, seg, vox}`); now `nChan = 1` and the usage says the option has no effect yet. Real behaviour for 4D data: **random-channel training, first-channel inference**. A real implementation must also fix the channel count (4D layout is `{z, c, y, x}`), `MakeTestData`, inference and the `{#}` input wrapping. |
| Q5 | `TrainSegmentationNetwork` | **Intentional.** `nClass` and the test set come from the first file; `PrepareTrainingData` guarantees consistent labels. Do not add a scan over all files. |
| Q8 | leaked private globals | **Fixed.** **Intentional globals (keep):** `segmentWindow` (GUI closes its previous window), `GetNeuralNetI` (session cache), `data`/`batchFunctionL` on producer link kernels, `data` and `queue1..n` on Parallel kernels. |
| Q10 | `SplitDataForSegmentation` | **Open, maybe intentional.** `TargetDevice` ignored for the classifier (hard-coded CPU, small net). |
| Q11 | `MakeTrainData` / `NormDat` | **Needed, WIP.** From the author's shoulder-segmentation notebook: contrast-blended multi-channel training data. Its private `NormDat` shares the name with an unrelated MaskingTools `NormDat` (no clash). |
| Q12 | `CopyTrainedNetwork` without `dim` | **Open.** Gives `N5_UpperLeg_.wlnet`, which matches no asset. |

## 14. Log: fixed quirks

Kept so they are not fixed again.

| # | Where | Issue |
| --- | --- | --- |
| Q1 ✔ | `MakeDistanceMap` usage | **Fixed.** Positive inside, negative outside; usage says so. |
| Q4 ✔ | `GetTrainData` overloads | **Fixed.** The core overload requires `{patch:{__Integer}, nClass_}`; keep the patch integer-typed. |
| Q6 | `SegmentData` / `SplitDataForSegmentation` usage | **Fixed.** Both list all `what` groups; keep them in sync with `$SegmentationGroups`. |
| Q7 | `FindBodyPos` comment | **Fixed** ("at most one jump within 4 slices"). |
| Q9 ✔ | `SegmentData` net check | **Fixed.** Loads the nets of the found locations, `SegmentData::net`, resets MX, returns `$Failed`; BIDS logs it and writes check `"error"`. |
| Q13 ✔ | `GetNeuralNet` | **Fixed.** Failed loads are no longer memoised. |
