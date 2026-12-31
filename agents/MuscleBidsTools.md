# MuscleBidsTools: agent guide to the Muscle-BIDS pipeline

Map of [QMRITools/Kernel/MuscleBidsTools.wl](../QMRITools/Kernel/MuscleBidsTools.wl), the config-driven pipeline from
DICOM to per-muscle Excel sheets. Read it before changing that file. Code state: 5.6.0. Find functions
with a grep for `^Name\[`.

- Call graph diagrams: [MuscleBidsCodeMap.md](MuscleBidsCodeMap.md). Index: [AGENTS.md](../AGENTS.md). Style:
  [CodeStyle.md](CodeStyle.md). Segment step: [SegmentationTools.md](SegmentationTools.md). BIDS/ORMIR-MIDS deviations:
  [BidsCompliance.md](BidsCompliance.md).
- User manual: [QMRITools/BIDS Example/BIDS-config.md](../QMRITools/BIDS%20Example/BIDS-config.md) (for analysts new
  to Mathematica, beginner to expert, each topic explained once, figures in `figures/`). PDF built with
  `python agents/build_pdf.py` (style `agents/manual.css`). **Update the manual and rebuild the PDF when a config key,
  default or check/view function changes.** When manual and code disagree, the code wins.

---

## 1. Rules

- **Steps find their input by rebuilding file names.** Changing a name in one step breaks every later step and existing
  studies on disk (§3, §5). Couplings: [MuscleBidsCodeMap.md](MuscleBidsCodeMap.md) §1.
- **The local variable name is the output suffix** (export by name, §7.3). Renaming a variable renames a file.
- A changed check-file name or write condition also goes into `BidsCheckFiles` (§9).
- Config keys are read with `ConfigLookup` only, with the default in `defaultConfig`; unlisted keys are ignored silently
  (§6). Update the user manual and rebuild its PDF in the same change.
- Fit options go in the shared option list (`denOpts`, `dixOpts`, ...), not in the call, so the json stays right (§7.3).
- The nii header is the only source of scanner geometry, never the json. With positions the data wins over the config
  (§7.2, §7.4).
- **Controlled failure:** log what to fix, write `Check -> "error"`, skip the subject and go on with the others.
- Test on a scratch copy of a study, never on the study itself.
- The Dixon branches are gated `If`s on purpose (§7.3).
- GUI views scan in an outer `With`, never in a `Dynamic` or `Initialization`; variables passed into nested views need
  unique names (§9).
- `scripts/MuscleBids.wls` repeats the step, method and image lists of the GUI: update both (§9).

## 2. How the user runs it

From a notebook in the study folder (`dir`, holds `config.json`):

```wolfram
<< QMRIToolsDev`
ViewConfig[dir]; SelectSubjects[dir]; subs = All;
BidsDcmToNii[dir, ProcessSubjects -> subs]                          (* 1 dicom -> raw nii (dcm2niix) *)
ViewProtocolNames[dir, ProcessSubjects -> subs]; CheckConfigLabels[dir, subs]
MuscleBidsConvert[dir, ProcessSubjects -> subs]                     (* 2 raw nii -> BIDS named nii *)
MuscleBidsProcess[dir, ProcessSubjects -> subs, VersionCheck -> False]      (* 3 fitting *)
MuscleBidsMerge[dir, ...]                                           (* 4 join stacks + register *)
MuscleBidsSegment[dir, ...]                                         (* 5 segmentation *)
MuscleBidsTractography[dir, ...]                                    (* 6 tracts *)
MuscleBidsAnalysis[dir, ..., BidsOutputImages -> "None"]            (* 7 xlsx + images *)
```

Every step is **idempotent** via `*_check.json` files (§8); the user reruns the chain as subjects arrive.
`MuscleBidsGUI[dir]` wraps it (tabs Subjects / Run / Config / Check, own window and kernel, steps in an independent process, §9). `scripts/MuscleBids.wls` is
the command-line version (§9).

Example configs in [`QMRITools/BIDS Example/`](../QMRITools/BIDS%20Example/):

| Config | What it exercises |
| --- | --- |
| `motion_config.json` | 6 `Stacks` per contrast, `Dixon` raw complex, DTI + tractography + harmonic denoise, EPGT2. No duplicate Type+Suffix, so no keys in Targets. Flat `analysis` |
| `motor_config.json` | many regions, `Dixon-A`, `tse`, `Chunks` and `Volumes`. Duplicates, so **every Target starts with a dataset key**. No `analysis` |
| `twitch_config.json` | `Dixon-P` with `Types` vector, Segment `Dimensions: "2D"` + `VoxSize`. Keys |
| `boch_config.json` | `Dixon-B` and mese with `EchoTime`, `conversion.Version: "17"`, **nested `analysis`**, keys containing `_` (Q1) |

## 3. Folder layout and data flow

```text
<dir>/                                   study root; functions SetDirectory here, all folders relative
  config.json
  01_sourcedata/  (folders.dicomData)    <subj> or <subj>_<ses> dicom folders (+ optional per-subject config.json)
  02_rawdata/     (folders.rawData)      DcmToNii_<DateName>.log; sub-<s>/ses-<e>/raw (dcm2niix), dix/ dwi/ quant/ anat/ miss/ (Convert)
  03_derivatives/ (folders.derivedData)  sub/ses/<typefolder>/   Process output (native space)
  04_merged/      (folders.mergeData)    sub/ses/<typefolder>/ + seg/   Merge, Segment, Tractography
  05_analysis/    (folders.analysis)     sub/ses/*.xlsx|wxf|jpg + All_<DateName>.xlsx|wxf
```

| # | Public function | Reads | Writes | Worker | Log |
| --- | --- | --- | --- | --- | --- |
| 1 | `BidsDcmToNii` | dicomData | rawData/sub/ses/raw | `BidsDcmToNiiI` | `rawData/DcmToNii_<date>.log` |
| 2 | `MuscleBidsConvert` | rawData (`raw`) | rawData | `MuscleBidsConvertI` | `<sub/ses>/<nam>_BIDSConvert.log` |
| 3 | `MuscleBidsProcess` | rawData | derivedData | `MuscleBidsProcessI` | `_BIDSProcess.log` |
| 4 | `MuscleBidsMerge` | derivedData | mergeData | `MuscleBidsMergeI` | `_BIDSMerge.log` |
| 5 | `MuscleBidsSegment` | mergeData | mergeData | `MuscleBidsSegmentI` | `_BIDSSegment.log` |
| 6 | `MuscleBidsTractography` | mergeData | mergeData | `MuscleBidsTractographyI` | `_BIDSTractography.log` |
| 7 | `MuscleBidsAnalysis` | mergeData | analysis | `MuscleBidsAnalysisI` | `_BIDSAnalysis.log` |

`<nam>` = `GenerateBidsName[<|sub, ses|>]`. The `Method ->` string of `BidsFolderLoop` is the public name.

Stages share state only through files: stage N finds its input by **regenerating the name** stage N-1 wrote (§5).
Changing a naming rule in one stage breaks every later stage.

## 4. Architecture: the call chain

```text
MuscleBidsX[dir]                    -> MuscleBidsX[dir, GetConfig[dir]]
MuscleBidsX[dir, config]            -> SetDirectory[dir]; MuscleBidsX[folders IN, folders OUT, config["datasets"]]
                                       ("conversion" for step 1, "analysis" for step 7); SetDirectory[old]
MuscleBidsX[inFol, outFol, datDis]  -> BidsFolderLoop[..., Method -> "MuscleBidsX"]
                                       (Analysis afterwards joins all per-subject .wxf into All_<date>.xlsx)

BidsFolderLoop                       one loop for all 7 steps
  for fol in subject/session folders (SelectBids + FilterBidsSubjects; dicom dirs for step 1):
      ass = SubNameToBids[fol, met]; out = GenerateBidsFolderName[outFol, ass]
      {custom, datDis} = CheckConfig[fol, out]                 per-subject patch, copied to out
      datDis = CheckDataDescription[BidsSubjectDatasets[datDisIn, datDis], met]
               (patch only touches datasets of the main config; adds Key/HasDuplicate/InFolder/OutFolder/Class/Suffix)
      SetLogFile/ImportLog/ShowLog
      DcmToNii -> BidsDcmToNiiI;  Analysis -> MuscleBidsAnalysisI per analysis entry
      other    -> per dataset (skip+log if $Failed key), per folIn in SelectBids[fol, InFolder]:
                  Convert[folIn, type, delete] | Process[{folIn, outFol}, type, ver]
                  | Merge/Segment[{folIn, outFol}, {type, datDis}, ver] | Tractography[..., tractMet]
```

- Merge, Segment, Tractography get the **full `datDis`** so Targets can point at other datasets.
- `outFol` given to workers is the **stage root**; workers rebuild sub/ses via `PartitionBidsFolderName[folIn]`.
- Loop options: `Method`, `ProcessSubjects`, `VersionCheck`, `DeleteAfterConversion`, `BidsTractographyMethod`,
  `BidsOutputImages`, `BidsDateCheck`, `BidsShowLog` (default False, gates `ShowLog[]`). Not `BidsIncludeSession` (Q6).

### Subject selection (`ProcessSubjects`)

`SubNameToBids` turns both sides into `<|sub, ses, suf|>`: `"001_2"`, `"sub-001_ses-2"` and folder
`02_rawdata\sub-001\ses-2` all give sub 001 ses 2; `"001"` gives **forced session `001`**, so it does not match
`ses-2`. Pass what `SelectSubjects` copies. Names must not contain `-`, `_`, `.` or spaces.

## 5. The naming system (the core of the file)

```wolfram
bidsClass = {"Volume","Volumes","Stacks","Repetitions","Chunks","Acquisitions","Mixed"};
bidsClassKey = <|"Volume"|"Volumes" -> "vol", "Stacks" -> "stk", "Chunks" -> "chunk", "Repetitions" -> "rep", "Acquisitions" -> "acq"|>;
bidsTypes = <|"T1w"|"T1w-FS"|"T2w"|"T2w-FS" -> "anat", "megre"|"tse" -> "dix",
              "mese"|"T1"|"T2"|"wT2" -> "quant", "dwi" -> "dwi", "seg" -> "seg"|>;  (* unknown -> "miss" *)
```

- `Stacks` is the old name of `Chunks` (same behaviour, entity `stk-` vs `chunk-`). All class → entity mapping goes
  through `bidsClassKey` (`GetClassName`), `BidsKeyName[class]` (`stk` for Stacks else `chunk`) and
  `BidsStackLabel[file]`. `Mixed` passes the checks but has no entity yet (names get a `Null` part).
- `GenerateBidsName`: entities in fixed order `sub, ses, vol, stk, rep, chunk, acq, part`, then `type`, then the `suf`
  list, joined with `_`. `GenerateBidsFileName[root, parts]` = `root/sub-x/ses-y/<BidsType[type]>/<name>`, **no
  extension**.
- `PartitionBidsName` is the inverse. `k-v` tokens become entities; the first other token is `type` **only if** it is a
  `bidsTypes` key; the rest is `suf`. A `suf` token containing any entity key as substring is dropped (a suffix `subX`
  vanishes). `PartitionBidsFolderName[fol]` = `{text before "sub-", parts}`.

```text
PartitionBidsName["sub-001_ses-1_stk-DIXOS_megre_dix_wat"] -> <|sub->001, ses->1, stk->DIXOS, type->megre, suf->{dix, wat}|>
GenerateBidsFileName["04_merged", <|sub->001, ses->1, chunk->BodyDIX, type->seg, suf->{auto,megre,dix,outph}|>]
  -> 04_merged\sub-001\ses-1\seg\sub-001_ses-1_chunk-BodyDIX_seg_auto_megre_dix_outph
GetClassName["Chunks", "DIX-SRC-Body-1"] -> chunk -> DIXSRCBody1
```

| Stage | Entity | Value |
| --- | --- | --- |
| Convert, Process (per acquisition) | `GetClassName[Class, label]` | `StringStrip[label]` (`-_. ` removed) |
| Merge and later (merged) | `BidsKeyName[Class]` | `StringStrip[datasetKey]`, **only if `HasDuplicate`** |

Raw `.../dix/sub-1_ses-1_stk-DIXON1_megre_dix_real.nii` → derived `..._stk-DIXON1_megre_dix_wat.nii` (+ `_check.json`)
→ merged `sub-1_ses-1[_stk-DIXOS]_megre_dix_wat.nii`.

**`Key` and `HasDuplicate`** (added by `CheckDataDescription`): `Key = StringStrip[datasetName]`. `HasDuplicate` is
**one global flag**: True for every dataset as soon as any two share `{Type, Suffix}`. Then every merged name carries
the key and every Target/Segmentation list must start with a dataset key.

**`BuildBidsNameFromConfig`**, three forms:

1. `[{root, parts}, datType]`: merged output base name (`..._[key]_<Type>_<Suffix>`).
2. `[{root, parts}, datType, con_String]`: per-stack input `.nii` names for contrast `con` (one per Label; `Volumes`
   only the first).
3. `[{outRoot, (inRoot,) parts}, {datType, all}, targetList]`: resolves e.g. `["DIX_OS","megre","dix","wat"]`. If
   `First[target]` (stripped) is a known `Key` it is the key, else this dataset's key and the whole list is type+suf.
   A repeated key is dropped, also when only one of the two is stripped (`DTIOS`, `DTI_OS`). Without
   `inRoot` one merged name; with `inRoot` the per-stack derived names of the target dataset (`tarStack` in Merge).
   Non-keyed targets pick the dataset by `InFolder` **and** `Type`, falling back to `InFolder === First[suf]` (Q2).

## 6. Config reference (what the code reads)

`ConfigLookup[assoc, section, key]` falls back to `defaultConfig[section, key]`. **Unlisted keys are ignored
silently.** `MergeConfig` is a recursive deep merge (patch wins).

### Top level

| Key | Notes |
| --- | --- |
| `folders.{dicomData,rawData,derivedData,mergeData,analysis}` | defaults `01_sourcedata` … `05_analysis` |
| `conversion.Version` | → `DcmToNii[UseVersion->]`. `1` (macOS default) → asset `DcmToNii`; else `"DcmToNii-"<>v` (default `"Own"`, e.g. `"17"`) |
| `conversion.MergeEchos` | default True (`-m y`), read with `Lookup`. `false` for classic per-slice Philips Dixon (PACS/XNAT export): `-m y` stacks the R/I echoes in one file in unreliable order. Mag/phase series become one `_phMag` file; Convert skips labels with a `_phMag` file and logs the fix. After `-m n` a classic magnitude has ImageType `MAGNITUDE`, not `MIXED`; Dixon-A reads both |
| `datasets` | one entry per dataset; the name becomes `Key` |
| `analysis` | **flat** (contains `Analysis`, wrapped as `{"Default"->...}`, no key) or **nested** (one block per name = key in file names) |

### Dataset description (`CheckDataDescription[list, met]`)

| Key | Notes |
| --- | --- |
| `Label` | mandatory for Convert. ProtocolName(s) without `WIP `; also globbed in Process/Merge. A name repeated in one list (not `Volumes`) is the n-th series with that name by `SeriesNumber`, stack name `StringStrip[label]<>n` (`BidsStackNames`/`BidsStackIndex`); count mismatch skips the dataset with a log line. Used once: all matches, `CheckPos` takes the last |
| `Type` | `bidsTypes` key, else message and folder `miss` |
| `Class` | default `"Volume"` (string Label); every other class needs a list of ≥ 1 labels (Q8) |
| `Suffix` | default `""` |
| `InFolder` / `OutFolder` | Convert `raw`, else `BidsType[Type]` / always `BidsType[Type]` |
| `Merging` | mandatory for Merge (else "Wrong data description", skipped) |
| `Process`, `Segment`, `Tractography` | optional; missing → the step logs a skip |

### `Process`

| Key | Default | Read in | Meaning |
| --- | --- | --- | --- |
| `Method` | – | Convert, Process | Dixon: `Dixon`, `Dixon-B`, `Dixon-P`, `Dixon-S`, `Dixon-A`; dwi `DTI`; mese `EPGT2`, `Exp` |
| `Types` | `{wat,fat,inph,outph}` | Convert P/S, Process branch 1 | vector = volume order in a 4D nii (P); matrix `[[suffix, tag]..]` = separate files (P: last `_` token of the name; S: `SeriesDescription == label_tag`) |
| `EchoTime` | – | Convert | Dixon-B `[TE1, dTE]` ms. Dixon-A: echo spacing ms, only used when the json files repeat an echo time (some Philips 5.6 and 5.9 scans store 30 ms for every echo after the first); the first echo comes from the data, of the Dixon-B format only `dTE` is used; missing → role skipped + logged. mese: echo spacing ms, switches to single-4D mode, only for non-consistent dcm2niix (else ignored + logged) |
| `MaskComponents` | 2 | all `Mask` calls of Process | 2 = two legs |
| `Masking` | 5 | dwi, mese | `Mask` threshold |
| `FlipPermute` | `{{1,1,1},{x,y,z}}` | DTI prep | `FlipGradientOrientation` |
| `RegistrationDimension` | `"3D"` | DTI prep | `"2D"` → `RegisterCardiacData` (no split) |
| `RegistrationMethod` | `"bspline"` | DTI prep | `MethodReg` |
| `SplitRegistration` | False | DTI prep | `RegisterDiffusionDataSplit` |
| `RicianCorrection` | True | DTI prep | `PCARicianCorrect` of `PCADeNoise`; everything downstream sees corrected data |
| `GradientCorrection` | False | DTI | coil string (`"WA1"`), needs json `Offset` (written by Convert) |
| `IVIMCorrection` | True | DTI | IVIM fit then `IVIMCorrectData` before the tensor |
| `FasciculationDetection` | False | DTI | `FindActivations` on normalised `reg` |
| `FasciculationBvalue` | 0 | DTI | minimum b of the volumes used (`SelectBvalueData`) |
| `AnisotropicFilter` | True | DTI prep | `P2SDenoise` → `filt`; False → copy of `reg`, json `"None"` |
| `DixonFixT2` | True | Dixon-A | True → fitted R2′, R2\* = R2′ + FF-weighted water/fat R2, extra `t2prime`/`r2prime`; False → fitted R2\* |
| `DixonGraphCut` | 3 | Dixon-A | block size, `false` = off |
| `DixonBipolar` | True | Dixon, Dixon-A | `false` for echoes with the same readout direction (one echo per acquisition): no bipolar phase in `DixonPhase` and the IDEAL fit, no `phbpi`, `phbp`, `phbpt` (DixonTools.md §4) |
| `DixonPrecessions` | 1 | Dixon-A, -B | 1 or −1 |
| `DixonUnwrapSplit` | true | Dixon-B | `UnwrapSplit` (two legs, `FindMiddle`); `false` → 3D `Unwrap` for one limb |
| `DixonPhaseCorrection` | False | Dixon, Dixon-A | `true` or the order 1/2/3 (`true` = 2) of the echo phase field in the IDEAL fit (DixonTools.md §5b), `DixonGeometry -> dixAff` (or `dixVox` without header geometry). Needs ≥ 6 echoes. Output `phcal`, json `DixonCorrection` |
| `DixonFixBonds` | False | Dixon, Dixon-A, > 6 echoes | `True` = `[0.85, [0.2, 0.4]]` or `[refFF, [low, high]]`. Outputs `dbond` (free), `dbondw` (used) |
| `DixonFatShift` | False | Dixon, Dixon-A, ≥ 6 echoes | fat frequency shift in the IDEAL fit (DixonTools.md §5c), else logged and skipped. Output `fatsh` (ppm, signed) |
| `EPGFatModel` | `"EPG"` | EPGT2 | `"Jcoupling"` = J-coupled fat ([EPGT2.md](EPGT2.md) §4); needs pulses in `Settings` and `Shift` true, else log, check `error` and skip. Passed on with the json field strength |
| `EPGCalibrate` | True | EPGT2 | False → fat T2 = `EPGFatT2`, B1 per voxel, json `"None, fixed fat T2"` |
| `EPGFatT2` | Automatic | EPGT2 | ms, only with `EPGCalibrate` false. Not a number → `fatLipT2` of the fat model (160 or 220) |
| `EPGB1Range` | `{0.3, 1.0}` | EPGT2 | `[min, max]` of B1 in the fit and the fat calibration, step 0.02. Not two numbers between 0 and 2, or outside 0.3–1 with `"Jcoupling"` → log, check `error` and skip ([EPGT2.md](EPGT2.md) §3) |
| `EPGExchange` | False | EPGT2 | `true` → exchange of muscle water with bound protons, or `[fraction, rate]` ([EPGT2.md](EPGT2.md) §3) |
| `EPGPulseRelaxation` | False | EPGT2 | `true` → relaxation during the pulses, with the pulses of the protocol ([EPGT2.md](EPGT2.md) §3); ignored with fixed flip angles |
| `Settings` | – | EPGT2 | `[[exName, exAngle, {..}], [refName, refAngle, {..}]]` → `GetPulseProfile`, or numbers `[ex, ref]` |
| `Shift` | – | EPGT2 | `true` → fat shift of both pulses from `GetPulseProfile[..., FatFieldStrength -> json field]` (3 T if missing). EPGT2 always uses `DictT2IncludeWater -> True` and `"2compF"` calibration, so `fatfr` is a lipid fraction ([EPGT2.md](EPGT2.md)) |

### `Merging`

| Key | Default | Meaning |
| --- | --- | --- |
| `Target` | – | target list (§5); its space is the common space |
| `Moving` | – | suffix of *this* dataset registered to the target |
| `Process` | – | suffixes carried to merged space; multi-dim (`tens data filt fasc reg`) handled specially. A suffix without a file for every stack is left out, logged and listed as `NotMerged` in the check file; nothing left → skipped |
| `Overlap` | 0 | int or `[overTarget, overNative]`; `0` → no motion correction, no padding. Only without scanner positions |
| `Padding` | 0 | pad the overlap |
| `Motion` | True | `JoinSets[MotionCorrectSets->]`, and whether to register when the target is the same dataset |
| `Reverse` | False | reverse stack order. Only without positions; with positions always True |
| `SplitRegistration` | True | `RegisterDataSplit` for all but the top stacks: True = top 1 whole, integer n = top n, False = none whole; other values warn and count as True. Top = most superior (world +z) with positions, else last with Reverse, else first |

### `Segment`

| Key | Default | Meaning |
| --- | --- | --- |
| `Target` | – | target list, or list of lists (one segmentation each) |
| `Location` | `"Body"` | `SegmentData` group (`$SegmentationGroups`) |
| `Device` | `"CPU"` | `TargetDevice` |
| `Dimensions` | `"3D"` | `"2D"`/`"3D"`; other values warn and become `"3D"` |
| `Method` | `Automatic` | one or a list, each with own tag and check file (`bidsSegTags`): `"Automatic"` (`auto`), `"MuscleMap"` (`musclemap`), `"Registration"` (`reg`; uses `Target`, `Moving`, `Segmentation`, `VoxSize`). Symbol or string. Unknown → log + check `error` |
| `MirrorInference` | True | `MirrorInference` of `SegmentData` (whose own default is False), only for `"Automatic"` |
| `MuscleMapEnvironment` | Automatic | conda env folder (`MuscleMapPythonEnvironment`) |
| `VoxSize` | Automatic | **only used by Registration** |

### `Tractography`

| Key | Default | Meaning |
| --- | --- | --- |
| `Target` | – | tensor, e.g. `["dwi","dti","tens"]`; output base replaces the last element with `trk` |
| `Stopping` | – | `[[targetList, [min,max]], ...]`, rescaled to tensor voxel size |
| `Segmentation` | – | seg target list; needed for tract segmentation and HarmonicDenoise |
| `FlipPermute` | `{{1,1,1},{x,y,z}}` | `TensorFlips` / `TensorPermutations` |
| `TractLength`, `TractAngle`, `TractSeed`, `TractStep` | `{15,500}`, 25, 0.66, `"Automatic"` | seed < 1 → `Scaled`; non-number step → auto |
| `TractMethod`, `TractInterpolation` | `"RK4"`, 0 | `FiberTractography` (also the harmonic run) |
| `SegmentLength` | `{15,500}` | length range for tract segmentation |
| `BoneLabel` | `"Body"` | highest muscle label, parsed like `Segmentation.Labels` (`BidsAnalysisLabels`; invalid → log, step skipped). Muscles 1..n, bones n+1..n+33 |
| `HarmonicDenoise` | False | |

### `analysis` block (per entry)

| Key | Meaning |
| --- | --- |
| `Segmentation.Type` | seg name list (with key when nested and the datasets are keyed, `KeyedInput`) |
| `Segmentation.TypeSegmentation` | optional `{typeName: segNameList ..}`: `Analysis.Types` entries containing `typeName` are measured in that segmentation. Volume, cross-section, labels and images always from `Type`. Missing label → zeros + level-3 log; missing file or other grid → level 3 + `Check -> "error"` |
| `Segmentation.Labels` | `[nMax, what]`, or a number (means `"Body"`) or a word alone (`bidsLabelRange`: Body 799, Legs 90, Shoulder 30, Arm 12, label file = all). `what` = `"Body"`, `"Legs"`, `"Shoulder"`, `"Arm"` or a label file path |
| `Analysis.Types` | `[[ (key,) type, suf.., [params..]] ..]`, last element threaded |
| `Analysis.TractBased` | subset measured only inside the tract density mask |
| `Analysis.MaskErosion` | default True. **Directly in `Analysis`; `Analysis.Options` is not read** (Q4) |
| `Analysis.TractWeighting` | default False; True weights TractBased stats by tract density |
| `Analysis.UseFilter` | `[range, typeList]` → extra `_F` columns, seg masked by `Mask[filterMap, range]` |
| `Analysis.Class` | entity of the **output** names (`Stacks` → `stk`, else `chunk`); inputs use their dataset's Class (Q5) |
| `Images.Reference` / `QuantImages` / `TractImages` | slice positions and background / `[[typeList, colorFunc?, range?, [min,max,label]?] ..]` / `_trk_plot.wxf` |

### Per-subject config overrides

`config.json` (or `<sub-x_ses-y>_config.json`) in a subject folder is a **patch on `datasets`**. `CheckConfig` merges it
and **copies it to the stage output folder**, so it propagates dicom → raw → derivatives → merged (log line
`***** Using custom config *****`). Only entries whose key exists in the main `datasets` are merged (a patch never adds
a dataset). Analysis reads the mergeData copy without exporting it and merges only its optional top-level `"analysis"`
key (`MergeConfig` over the main `analysis`, same shape, so nested analyses need their analysis key); the `Using custom
config` line appears there only when that key exists. `MergeConfig` cannot delete a key: override a `TypeSegmentation`
entry instead of removing it. The dropped-datasets log line and `CheckCustomConfigs` treat `"analysis"` as known.

## 7. The stages in detail

### 7.1 BidsDcmToNii

- Loops over **all directories** in dicomData. `ResetLog[]` once per run.
- Output `rawData/sub-x/ses-y/raw`; **skips if not empty** (to redo, empty `raw`).
- `DcmToNii[{in, out}, MonitorCalc->False, UseVersion->, MergeEchos->]`. Windows naming `%s_%t_%p`.
  `GetProtocolNames` hides files with the `_hhmmss.fff` time pattern.

### 7.2 MuscleBidsConvert → `MuscleBidsConvertI`

One worker per type: `BidsConvertDixon` (megre/tse), `BidsConvertDwi`, `BidsConvertMese`, all taking
`{fol, parts}, {nameIn, stkName}, {files, json}, datType, infoExtra, del`. Per Label it globs
`*<label, spaces→_>*.json` in `raw` (own glob, not `BidsJsonFiles`; a repeated Label takes its n-th series from
`BidsSeriesFiles`), selects with `GetJSONPosition[json, {{key, value}..}, sortKey]` (case-insensitive, `WIP` stripped),
`CheckPos` takes the **last** match and warns. Output json = `MergeJSON[{info, infoExtra}]` (software/version, class
info, `FourthDimension`, `DataClass`). Used raw files are removed by `DelFiles[..., del]`.

Input is dcm2niix output: one 3D file per echo and image type. **Stored output is one 4D nii per image type**
(`{z, t, y, x}`; suffix none, `ph`, `real`, `imag`), json `EchoTime` list (s), `EchoNumber`, `FourthDimension:
"EchoTime"` (`"Diffusion"` for dwi). Scanner Dixon maps are one map per file.

| Type | Method / condition | What it does | Output suffixes |
| --- | --- | --- | --- |
| megre, tse | `Dixon-P` + `Types` vector | one 4D nii, volume i → `Types[[i]]` | `Types` |
| | `Dixon-P` + `Types` matrix | files matched by last `_` token, only those whose `ProtocolName` equals the label. Current dcm2niix tags `water`, `fat`, `inphase`, `outphase` (old: `e1`, `e1a`, `e2`, `e3`) | `Types[[All,1]]` |
| | `Dixon-S` | Siemens, `SeriesDescription == label_tag` | `Types[[All,1]]` |
| | `Dixon-B` | Philips single 4D (mag/real/imag/phase interleaved), needs `EchoTime`; special case ImageType ending `FFE` (B0 only) | `""`, `ph`, `real`, `imag` |
| | `Dixon-A` | **any vendor**. Every file with the exact ProtocolName gets a role from `DixonImageRole`: scanner maps by ImageType end without trailing `MAGNITUDE` (`dixonMapTags`), else (no `DIXON` tag) source type from the last tag (`MIXED`/`MAGNITUDE`, `PHASE`, `REAL`, `IMAGINARY`) or Siemens value 3 (`M`/`P`/`R`/`I`). No role → logged. One file per map (last), source echoes sorted by `EchoTime`, one series per echo time (last), scaled by `DixonSourceScale`: Philips `1000/2047`, phase `π(x-2047)/2047`; Siemens magnitude as stored, phase `π x/4096` (untested, Q15) | maps found (`wat fat inph outph fatfr t2star gof`) and `"" ph real imag` |
| | `Dixon` | per-echo files per ImageType → 4D per ImageType. Philips R12+: `ORIGINAL` vs `DERIVED` reorder; older: Transpose | `""`, `ph`, `real`, `imag` |
| | other | logged and skipped (Q12) | – |
| dwi | Class `Volumes` | labels joined (`ConcatenateDiffusionData`), named after the first | Suffix |
| | other | Siemens → `SeriesDescription`, else `ProtocolName` | Suffix + `.bval/.bvec`, json `Offset` |
| mese | `Process.EchoTime` **and** non-consistent dcm2niix | single 4D nii (`ImportNiiT2` unless json has EchoTime+EchoTrainLength or Siemens); TE = `EchoTime·(1..n)` | Suffix |
| | otherwise | single-echo files sorted by `EchoNumber`, for consistent dcm2niix without the files that have no `EchoTime` (logged, except the scanner map with ImageType `T2_MAP`, the last one, which is exported in ms as `<Suffix>_t2map` with the nii slope and offset applied), cut to `AcquisitionNumber`/`EchoTrainLength`. Consistent dcm2niix: plain `Transpose` + sanity check; older and `SoftwareVersions >= 12`: R12 reorder | Suffix |
| anat / other | – | "Unknown datatype for conversion" | – |

- **Dixon-A echoes** are grouped and sorted by `EchoTime`, then `EchoNumber`: only a repeat of both is a repeated series.
  Echoes with the same stored echo time need a dcm2niix that splits them by the DICOM echo number, older builds stack
  them in one 4D file.
- **Dixon-A advice**: other Dixon methods log "Dixon-A is advised" on consistent dcm2niix data; they are legacy.
- **Dixon-A protocol match**: exact (WIP stripped) **or** with a Philips separate-series prefix `s.<image>` plus space removed
  (`s.water TSE Dixon`, `s.water+fat TSE Dixon` match label `TSE Dixon`); roles still come from ImageType. Only
  Dixon-A; `CheckConfigLabels` and repeated-label stacks stay exact. Site prefixes like `trial` are not stripped:
  use a per-subject config.
- **Consistent dcm2niix** (`BidsDcmConsistentQ`, constants `bidsDcmOwn` = 20260915, `bidsDcmConsistent` = 20261029):
  the json `ConversionSoftwareVersion` build date is the own build or ≥ 20261029 (missing/unparsable = 0 = older).
  These write the same per-echo layout for every Philips release, so the R12 switch is not needed. Consistent mese
  takes the plain `Transpose` path; the sanity check (file count = `EchoTrainLength`, equal dimensions, increasing TE)
  skips with a log line and keeps the source files. Older data keeps the old paths exactly.
- **Parallel import, registration and export** (`BidsParallelMap[func, list]`): a plain `ParallelMap` for complete toolbox
  functions. `PackageLoadParallel` (GeneralTools, private) loads the toolbox once per kernel and sets the working directory
  of the kernels to that of the main kernel at every call. Keep that: the pipeline uses relative paths, and kernels that were
  started elsewhere write to the wrong folder without a message. One item, or code already on a parallel kernel, runs in
  place. `BidsExportNii` takes one map or a list of `{file, data, vox, aff, json}`; maps above 2^28 bytes in memory are
  exported by the main kernel, to not copy them. Export several maps with one `BidsExportNii@Table[{...}, ...]`.
  A stack that can not be read, or a merged type without valid data, stops the merge of that data type with an `error` check.
  Temporary folders of parallel code get their name from `CreateUUID`: kernels with the same seed give the same `RandomString`.
- Non-Windows: files written uncompressed, `CompressNiiFiles` at the end (`compress` flag), every stage.
- **Scanner geometry.** Convert is the only step that can read the scanner position (`DelFiles` may delete the
  dcm2niix files). `BidsAffine[affs]` gives the common affine of a list of affines, or `None` when a file has none or
  they disagree by > 0.01 mm (logged). The sources are read with `BidsImportNii[file | files]` (`ImportNii` "geometry":
  data, voxel size and checked affine in one read) or `BidsImportDiff[file]` (data, gradients, b-values, voxel size,
  affine and header in one read). `BidsAffine[files]` reads only the headers (`BidsFileGeometry` → `NiiFileGeometry`,
  unreadable header logged); use it only when the data is not loaded: without the external tool of `$NiiGzip` (DataConventions.md §4)
  a gz header read unpacks the whole file, so a separate header read next to an import doubles the cost. Output gets
  `NiiOffset -> aff` and a json `"Geometry"` block (`BidsGeometry`). Only where the output grid is the source grid:
  Dixon-P/S/A, `Dixon` before R12, dwi, mese one-file-per-echo. Slice-reshuffling paths (Dixon-B, R12 reorders, old 4D
  mese) keep the default header. `aff` is reset per label. **The nii header is the only source of truth**; no step
  reads positions from the json.

### 7.3 MuscleBidsProcess → `MuscleBidsProcessI`

Finds the sets and calls `BidsProcessDixon` (megre/tse), `BidsProcessDwiPrep` then `BidsProcessDti` (dwi; prep returns
whether it ran) or `BidsProcessMese`, each with its own `Block`, taking `set, {fol, folOut}, datType, verCheck, {keys,
procInfo, mcomp}`. Inputs: `BidsJsonFiles` in `InFolder`. **Sets** = distinct `PartitionBidsName` results (megre/tse
reduced to the first suffix, so all `_dix_*` of a stack form one set). Outputs `GenerateBidsFileName[derivedRoot,
set]_<name>.nii` + `.json`.

**Export-by-name:** `ExportNii[ToExpression[con<>#], vox, outFile<>"_"<>#<>".nii"] & /@ outTypes` with
`con = Context[con]`. **The local variable name is the output suffix.** To add an output: declare it in the `Block`,
name it as the suffix, append to `outTypes`.

| Type | Method | Check file | Outputs |
| --- | --- | --- | --- |
| megre/tse | branch 1: `Dixon-S`, `-P`, `-A` (recon files present; Dixon-A without `Types` takes the maps in `dixonMapRoles` that exist) | `outFile` | found `Types`, `r2star` (if t2star), `watfr`/`fatfr`. Scanner map units as Siemens: `fatfr`, `gof` /1000, `t2star` /10000 (s). No Philips scanner FF/T2\* maps seen yet: check units when they come |
| | branch 2: `Dixon`, `-B`, `-A` (real/imag or mag/ph present). Branch-1 maps are kept (`recOut`) and exported as `<type>scan` (json `DixonSource: ScannerRecon`) | same | `real imag mag ph b0i t2stari b0 t2star r2star inph outph wat fat watfr fatfr itt res snr sig`; Dixon/Dixon-A also `phbp phi phbpt phii phbpi t2prime r2prime` (no `phbpt` at 4 echoes, no `phbp`/`phbpt` at ≤ 3, logged); `dbond` if > 6 echoes; `dbondw` with `DixonFixBonds`; `phcal` with `DixonPhaseCorrection`; `fatsh` with `DixonFatShift` |
| dwi | prep (always) | `outFile_prep` | `raw den reg filt sig snr0 snr` |
| | `DTI` (reruns when prep ran) | `outFile` | `data tens res out s0 l1 l2 l3 md fa rd`, IVIM `mean adci fri s0i`, `field`, `fasc fascm norm` |
| mese | `EPGT2` / `Exp` | `outFile` | `data t2w t2f b1 wat fat fatfr res` / `data t2 s0`; `t2scan` (json `T2Source: ScannerRecon`, ms, not masked) when Convert wrote the scanner map `t2map` |

- **Dixon branches are gated `If`s, not a `Switch`** (intentional, CodeStyle.md §4): Dixon-A runs both, branch 2
  overwrites branch 1 when raw data exists, each has its own "files not found" guard. Export and check file run once
  after both. Branch 2 skips the fit (`!!!!! Dimensions echos not match !!!!!`) when the json `EchoTime` count differs
  from the volumes.
- **Geometry**: every output is on its input grid and gets the affine of the input from the same read as the data
  (`BidsImportNii`/`BidsImportDiff`: `dixAff`, `recAff`, `diffAff`, `t2Aff`); the json `"Geometry"` comes with the source json.
- DTI prep: `SortDiffusionData` → `FlipGradientOrientation` → `Mask` → `PCADeNoise` → `SNRCalc` → register (2D
  `RegisterCardiacData` / 3D `RegisterDiffusionData(Split)`) → `P2SDenoise`. DTI: `filt` → mask → optional
  `MakeGradientDerivatives` → optional IVIM correction → `TensorCalc[iWLLS, RobustFit]` → `ParameterCalc` → optional
  `FindActivations` + `SelectActivations` ([FasciculationTools.md](FasciculationTools.md)).

**Output json = source json + what was run**: `MergeJSON[{json, procInfo, setting}]`. `procInfo` = the config block
resolved against `defaultConfig` (`"ProcessSettings"`, likewise `"SegmentSettings"`, `"TractographySettings"`) plus
`"ProcessVersion"`. Method settings:

- Dixon: `DixonSource`, `Denoise`, `DixonFlippedEchos` (echoes corrected by `FixDixonFlips`, Dixon and Dixon-A), `DixonPhaseEchos`, `DixonPhaseSettings` (Dixon-A), `DixonSettings`, `DixonT2Star`
  (initial T2\* echo, fixed R2Water/R2Fat, definition of R2\*), `DixonPrecessionCheck` (`{Ratio, Result}`).
- EPGT2: `Denoise`, `SliceProfile`, `EPGSettings`, `EPGCalibration`. Exp: `Denoise`, `T2FitSettings`.
- dwi prep: `FlipPermute`, `RicianCorrection`, `Denoise`, `Registration`, `AnisotropicFilter`, registration keys. DTI:
  `GradientCorrection`, `IVIMCorrection` + `IVIMSettings`, `TensorSettings`, `Fasciculation*`.
- Merge: `MergeVersion`, `Merge Target`, `Merge Moving`, overlap, padding, motion, reverse, split, method,
  `Merge Registration`.
- Segment: `SegmentationMethod`; Automatic: source json, `SegmentationSource`, `SegmentData` (`segOpts`),
  `SegmentationNetworks` (from `SegmentationInfo`); MuscleMap: source json, `RunMuscleMap` (device, env) and MuscleMap's
  own json keys prefixed `MuscleMap…` (without `input_image`/`output_image`); Registration: file names + `regOpts`.
- Tractography (json per `.nii`/`.trk`): tracking `TractSource`, `StopFiles`/`StopValues`, `Tractography`; with
  `HarmonicDenoise` instead of the stop files `SegmentationSource`, `HarmonicDenoise`, `StopMask`; tract segmentation `TractSource`, `SegmentationSource`,
  `BoneLabel`, `SegmentTracts`.

**Hard-coded fit options live in one list** (`denOpts`, `dixOpts`, `epgOpts`, `regOpts`, `ivimOpts`, `tensOpts`,
`fascOpts`, `regTar`, `regMov`) used for the call and, via `OptionsToJSON`, the json. Add new options to the list, not
the call. `JSONSafe` turns non-json values (`Automatic`, `Missing`, symbols) into strings; without it the export fails.
`SourceJSON[file]` reads a data file's json (empty if none).

### 7.4 MuscleBidsMerge → `MuscleBidsMergeI`

1. Names: `outFile`, `tarFile` (merged target), `tarStack`, `movStack`, `processStacks`. Missing target or moving file → log +
   `Return[]`; "done" `CheckFile` → skip.
2. `Overlap` → `{overT, overM}`; `MatchQ[overT, 0|{0..}]` → `pad=0`, `motion=False`. Registration by `InFolder`: `dix`
   rigid, `quant` rigid+affine, else (dwi) +bspline.
3. Target: merged `tarFile` of another dataset → import and `SplitSets`. Else import `tarStack`, `JoinSets`, `SplitSets`
   into the moving stacks. An inexact split gives the remainder to the last stack (WARNING); an impossible split
   (`$Failed`) logs SKIPPING + `Check -> "error"`.
4. Moving: import all process types per stack; multi-dim types flattened to 3D (`lengthMD`).
5. Register per stack, in parallel (`BidsAlignStack`), **unless `!motion && sameData`** (`sameData`: `tarStack` names equal `movStack` names apart from
   the contrast). `Moving` contrast → target stack; scalar types into target space, `native` types (`tens`, `fasc`) into
   the target rescaled to native voxel size. With sameData the first stack (last with `Reverse`) is not registered.
   `binary` types (`fasc`) are transformed with nearest neighbour (`TransformMethod -> "Segmentation"`), so they stay 0
   or 1. `SplitRegistration` picks which stacks use the non-split functions (§6). The unregistered stack stays the `JoinSets`
   motion reference.
6. `JoinSets` per type (`overM` for native). `binary` types are not blended: `overDrop` drops half of the overlapping
   slices from each stack, so each slice has the events of one acquisition. A registration that tilts the stack can
   still split an event over two slices, which gives events below the detection size. `nonQuant` (`inph outph wat fat`,
   their `<type>scan` versions, `s0 mean`) are `Ramp`ed and normalised.
7. Export `outFile_<type>.nii` + json, check file.

**Scanner position.** `BidsStackOrder[movStack]` (and `[tarStack]` for an unmerged other-dataset target) reads stack
positions (header only): order along the slice direction, per-pair overlap in slices (warning when > 0.1 slice off),
slice counts (`Slices`, `SlicesRescaled`), affine of the lowest stack and a table. Without positions:
`<|"NoPosition" -> labels|>` and the config path runs as before. A gap or a stack inside another → error,
`Check -> "error"`, dataset skipped. Positions on only one side (moving or target) → config used, log asks to convert
all data the same way. With all positions, **the data wins over the config**:

- stacks reordered by position; `overT`/`overM` = per-pair overlaps, `reverse = True` (`JoinSets[ReverseSets -> True]`,
  lowest stack at index 1; `SplitSets` gets the slice counts);
- log shows stacks and overlaps, a `!!!` line where the config meant something else, and `BidsStackOrder` warnings;
- stacks with another voxel size are rescaled at import to the most common one (`BidsCommonVox`, first in order on a
  tie; `BidsRescaleStacks`), one log line per side; a rescaled lowest target stack rescales the target affine
  (`GeometryRescale`);
- merged header = affine of the lowest stack (native types: `GeometryRescale` to their voxel size; target from another
  merged file: `BidsAffine[tarFile]`; `Padding > 0`: default header);
- json: `Merge Source` (`Geometry`/`Config`), `MergeStacks`, `Merge Config` (only when different), `Merge Overlap`,
  `Merge Reverse`, one `Geometry` block.

**Target by scanner z** (target is another dataset, moving stacks have positions, target has a header): the full target
(merged `tarFile`, or its own stacks joined by their positions; stack counts may differ, e.g. 7 DTI on 6 Dixon) is
rescaled once to native voxel size (`GeometryRescale` with the resized grid's voxel size; non-whole ratios stay up to
~0.1 slice off). `BidsTargetPieces` cuts per moving stack the target slices at its z (in-plane FOV whole; partly outside
→ cut + warning; fully outside or out of order → error, skip). Registration runs on the pieces; `BidsJoinPieces` puts
them back on the full target grid (zero outside coverage). json `Merge Pieces`.

### 7.5 MuscleBidsSegment → `MuscleBidsSegmentI`

- Loops over `BidsSegMethods`; each method has tag `BidsSegTag` and its own check file `..._[key]_seg_<tag>_<Type>`,
  **one per dataset and method, not per target**. `BidsCheckFiles` lists the same.
- Network methods: per target `BidsSegmentRun[method, {data, vox}, datType]` → `{seg, info}` →
  `seg/…_[key]_seg_<tag>_<target...>.nii`. Automatic → `SegmentData[{data, vox}, Location, SegmentationDimension,
  TargetDevice, MirrorInference]`; MuscleMap → `RunMuscleMap` (labels to `MuscleLabels`). Missing input, failed run or non-numeric seg
  (a MuscleMap label without QMRITools name) → log, check `"error"`. **A new method = one `BidsSegmentRun` definition +
  a `bidsSegTags` entry.**
- `Registration`: one `RegisterDataTransform` of `Moving` to `Target`, applied to `Segmentation` → `seg_reg_…`, writes
  its own `Geometry`. Missing files → `"error"`.
- Manual segmentations: `seg_man_…` in `seg`, used if the config names them.

### 7.6 MuscleBidsTractography → `MuscleBidsTractographyI`

Check file state machine on `..._<target minus last>_trk`: `(none) → "track" → "seg" → "done"`.

- `BidsTractographyMethod`: `"Full"`, `"Tractography"` (tracking only), `"Segmentation"` (needs a `.trk`).
- Tracking runs once, on the measured or on the denoised tensor. Without `HarmonicDenoise` it writes `_trk.trk`, with it
  `_trk_har.trk` and `_trk_con/amp/tensH.nii.gz`, and no `_trk.trk`. The segmentation step uses whichever belongs to the
  config.
- With `HarmonicDenoise` the tracts stop at the muscle segmentation dilated by one voxel; `Stopping` is not used. Without
  the segmentation file no tracts are made, only a log line: never fall back to tracts of the measured tensor.
- `_trk_con` holds the three background fields, `_trk_amp` the source strengths of the source phase (scaled per muscle,
  neighbouring muscles summed), `_trk_tensH` the tensor with new directions and unchanged eigenvalues.
- Segmenting writes `_trk_seg.trk`, maps `_trk_{dens,leng,ang,seed,curv}.nii.gz` and `_trk_plot.wxf` (Analysis
  `TractImages`).
- `PlotTracts` draws tracts that have one colour each (`TractColoring` a colour or `"Length"`, so every
  `PlotSegmentedTracts` scene) as one `Tube`/`Line` per colour with a colour directive, not `VertexColors`. The front
  end meshes coloured tubes on one core and very slowly (four-view tract image ~80 s and ~12 GB front-end memory with
  `VertexColors`, ~20 s and 2.5 GB grouped). Colourings that vary along a tract (`"Direction"`, `"Angle"`, maps) need
  `VertexColors` and stay slow; a kernel-built tube mesh renders no faster and is 8× larger.

### 7.7 MuscleBidsAnalysis → `MuscleBidsAnalysisI`

Per analysis entry (`"Default"` or each nested key). `MuscleBidsAnalysis[folder, config]` adds `DataClass` (dataset key
→ Class) and `KeyedInput` (two datasets share Type+Suffix, same rule as `HasDuplicate`) to each nested entry. Input lists
start with the dataset key only when `hasKey && KeyedInput` (`keyIn`, default True for a direct call); `hasKey` alone
sets the output entity and the `type` column. Un-keyed nested blocks serve two segmentations of one dataset or
datasets on separate grids.

- **xlsx part** (check `…_xls`): seg → `SelectSegmentations[1..n]` (one 3D label volume, never split) →
  `BidsMaskSeg` → `BidsLabelSize` (volume, cross-section) → label names → per `Analysis.Types` file `BidsMaskStats`
  median+IQR (mean+SD for `trk_seed`/`trk_dens`, zeros kept only there, same rules as `GetMaskData`). Scaling:
  `fatfr`×100, Dixon `t2star`/`t2prime`×1000. `trk` maps get `Ramp` first (−1 = no tracts). TractBased uses
  `seg ∩ Unitize[dens]` (also for `_F` columns); `TractWeighting` uses `WeightedData`. `MaskErosion` keeps a voxel
  when its 3×3×3 neighbourhood has one label (`MaxFilter == MinFilter` on an `Image3D` "Bit16", identical to
  `DilateMask[seg,-1]` per label). The `_F` masks are the filter on the uneroded labels. Output
  `<sub_ses[_chunk-KEY]>.xlsx` + `.wxf` + `.json` (`AnalysisVersion`, config with defaults, segmentation, filter, tract
  mask, per type file/seg/statistic/scale and source `ProcessVersion`/`MergeVersion`, missing types). The `_xls` check
  is only written when all three exports succeed.
- **One rule for every table value:** a muscle that can be measured gets its number, which can be 0. A muscle that is
  not in the segmentation, or has fewer than 2 usable voxels in the mask, gets `Missing[]` (an empty xlsx cell). The
  limit is in `BidsMaskStats`. Two voxels is the minimum for a spread; a higher limit is a choice of the study, made with
  the `volume` column. Rows come from the labels of the default segmentation, so `volume` is never 0 there, and
  `volume_F` = 0 is measured. `scale` goes on the data, not on the result, because `100 Missing[]` is not an empty cell.
  Fasciculation counts per muscle (not built) have to follow the same rule: no events in a measured muscle is 0. The
  `fasc` map is also 0 where there is no data, so the measured voxels have to come from the DTI data.
- **Label masks are flat voxel indices.** `BidsMaskSeg` returns, per label in `musNr` order, the flat positions of five
  masks: all, eroded, eroded ∩ tracts, filtered, filtered ∩ tracts (`BidsLabelIndex`, empty for a missing label).
  They are built once per segmentation and reused for every data type, so all data must be on the segmentation grid:
  a type with other dimensions is logged, listed under `MissingData` and skipped. Working on the label volume instead of per-label sparse
  masks is what makes this step fast: keep it that way.
- **TypeSegmentation**: imported once (`BidsImportSeg`, the label volume restricted to the default labels plus the
  labels it lacks), then the same `BidsMaskSeg`, picked per type by `MemberQ[datType, key]`. A finished `_xls` skips,
  so a config change needs the check deleted.
- **Controlled failures** (level-3 log, `Check -> "error"`, subject skipped, image part too): invalid
  `Segmentation.Labels`, or `SelectSegmentations` finds no label (Legs range on a Body seg or vice versa; the log names
  the labels present). Not caught yet: a missing `dens` file for TractBased types.
- **Failed import** (`BidsAnalysisImport`): `ImportNii` reads a gz file again when unpacking fails (DataConventions.md §4)
  and gives `$Failed` with a message when that does not help. `BidsAnalysisImport` then throws; the xls part and the image
  part each `Catch` it, log it and write an `error` check (xls: nothing exported; images: the jpgs made so far stay).
  Without the throw `{data, vox} = $Failed` keeps the previous type's array and writes it under the next name.
- **Parallel analysis**: the maps of the xlsx part are imported in one `BidsAnalysisImport[files]` and released after the
  table. The quantitative images are divided over `bidsImageKernels` groups; each kernel imports its own maps and makes
  the images (`BidsQuantImage`, which gives the file name when an import failed). The 3D, grid and tract images
  are made by the main kernel.
- **image part** (check `…_img`): `BidsOutputImages` = `All | Quantitative | Segmentation | Tractography | None`.
- After all subjects: `All_<DateName>.xlsx/.wxf` joins every per-subject `.wxf` not starting with `All`.

## 8. Idempotency: check files

- `MakeCheckFile[base, rules]` (LoggingTools) writes `base_check.json` with `Check`, rules, `ProcessingSoftware`,
  `Version`, `Date`. `CheckFile[base, status, verCheck]`: exists, `Check === status`, and (with `verCheck`) version not
  older than installed.
- **Force a redo**: delete the `*_check.json` (`ManageCheckFiles[dir]`) or `VersionCheck->True` after a bump.
  DcmToNii: empty `raw`. Convert has no check file: it reruns while raw files exist.

| Stage | Check file base | Status |
| --- | --- | --- |
| Process | `derived/.../<set>`, `<set>_prep` (dwi) | `done` |
| Merge | merged `outFile` | `done` |
| Segment | `seg/..._seg_<tag>_<Type>` | `done` / `error` |
| Tractography | `..._trk` | `track` → `seg` → `done` |
| Analysis | `<name>_xls`, `_img` | `done` |

**Outdated inputs** (helpers in the `BidsCheckInputs` cell; dates only, version plays no part):

- Direct inputs: Merge the derived stack checks (`BidsStackChecks`); Segment the merged check of each Target
  (`BidsCheckBase`); Tractography tensor + seg checks; Analysis every check under the merged session folder.
- `BidsDoneQ[base, status, ver, inputs]` = `CheckFile` and no input newer → make-like reruns.
- `BidsInputsUsable[base, inputs, datType]`: an input older than *its own* inputs → log "input is outdated",
  `Check -> "error"`, skip. Analysis passes a 4th argument `False`: warn only.
- Each check stores `"Inputs"` (`<|check base -> Date|>`, `BidsCheckInputs`). Dates via `BidsCheckDateString`
  (guarded: unreadable → `null`, never blocks). Old merged checks without `"Inputs"` fall back to the derived stack
  checks via `bidsDerivedFolder`, set only by the `[dir, config]` wrappers (`Block`).
- `BidsDateCheck` (default True) on Merge/Segment/Tractography/Analysis and their GUI rows; `BidsFolderLoop` blocks
  `bidsDateCheck`, `BidsCheckOutdatedQ` returns False when off. Dynamic scope: a worker called directly sees True.
- Missing checks or dates never block and never force a redo.

## 9. Debugging, check tools and GUI

**Debugging**

- `QMRITools`$Debug = "Bids"` (or a list, or `All`) enables `debugBids[...]` prints.
- `AddToLog` exports the whole `$Log` on every call; `ShowLog[]` opens a live window. Levels 0–5 = indentation,
  `True` = timestamp.
- Most "nothing happened" cases are a **name mismatch**: a Target that does not resolve. Set `$Debug = "Bids"` and
  compare the expected path with the disk.
- `ImportJSON` uses ``Developer`ReadRawJSONFile`` (~30× faster) and falls back to `Import` when the result is not an
  association or list (also covers the function disappearing).

**Check views** (`MuscleBidsConfig[dir]`: Full config / Custom config / Config labels / Protocol names;
`MuscleBidsCheck[dir]`: Convert output / Check files / Report)

- `ViewProtocolNames`, `CheckConfigLabels`, `CheckBidsOutput`, `CheckCustomConfigs` share `BidsCheckView`: MenuView
  per `sub-x_ses-y` (`BidsSubjectList`), bad rows red, problem count in the menu, Reload with scan time, "only
  problems" checkbox (on for labels and convert). Rows from `BidsCheckRows[{fol, parts, datDis}, what]` (one `Switch`:
  Protocol, Labels, Convert) as `{cells, bad}`; the dir-level `BidsCheckRows[dir, subs, "Custom"]` dispatches
  `BidsCustomRows`. **Every table is drawn by `BidsTable[rows, head]`** (styling, scroll above 15 rows, matrix `head`
  allowed); change the look there.
- `BidsSubjectList` joins `dir` itself and falls back to default folders and no datasets without a valid config
  (`BidsConfigQ`). Views expand a relative `dir` first so a later `SetDirectory` cannot break Reload/Run.
- `BidsJsonFiles[folder, labels]` = `*-<StringStrip[label]>_*.json` (the `-…_` delimiters make the label a whole entity
  value), used by the Convert view, `BidsCheckFiles` and Process. `BidsProtocolNames` caches `GetProtocolNames` in
  `$BidsScan`; cleared by a new Protocol scan and by every Reload (a stand-alone `CheckConfigLabels` after raw changes
  shows old names until Reload).
- `CheckConfigLabels`: subjects from rawData (runs after DcmToNii), exact match, custom configs included.
  `GetProtocolNames` skips jsons without a string ProtocolName. Datasets without a Label give no rows.
- `CheckBidsOutput[dir, "Convert"]`: per subject and Label, converted json + nii present (0-byte json = "json empty").
  Checks the Label was converted, not completeness. Volumes: first Label only. Only `"Convert"` is accepted (a later
  step = new `Switch` case in `BidsCheckRows` + widen the pattern).
- `ManageCheckFiles[dir]` (view `BidsCheckFilesView`): tabs per step, subtabs per `Type` (Analysis `xls`/`img`, a last
  **All** subtab with > 1 type), 100 rows per page (thousands of `Dynamic` checkboxes stall the front end), select +
  delete with confirmation. Expected names and write conditions are rebuilt in `BidsCheckFiles` with the workers' own
  calls. **If a worker's check-file name or condition changes, update `BidsCheckFiles` too.** Merge/Segment/Tractography
  are expected only for datasets with raw input for that subject; old-naming check files are not listed.
  `BidsCheckStatus` reads statuses during the scan (`None` missing, `$Failed` unreadable). **Refresh status** re-reads
  only statuses; **Reload** also rebuilds the expected list.
- `CheckCustomConfigs`: per subject one row per leaf setting `Dataset | Setting | Normal | Custom`. The first stage with
  a config file (`BidsCustomRead`, `BidsConfigFile`) is the reference; later stages are bad when the copy is missing
  ("not copied"), unreadable or differs (sorted-key compare). Datasets not in the study config are marked "(not in
  config, ignored)". Source-only subjects are not listed.
- **Problem report** `MuscleBidsReport[dir, step, file]` (md or pdf; `"All"` or one of nine steps). Layers:
  `BidsReportData` (only the scans the step needs; table steps from `BidsCheckRows` bad rows, check steps from
  `BidsCheckFiles` + `BidsCheckStatus` classified by the shared `BidsCheckClass`) → `BidsReportLayout` (format-neutral)
  → `BidsReportMarkdown` / `BidsReportPdf`. Classes ordered error, unreadable, missing, duplicate, outdated. Rows
  `<|Subject, Type, Name, Detail, Log|>` (`BidsLogFile`). No config / subjects / datasets → "Not checked", never "No
  problems found". The report links logs, it does not parse them (an `error` check holds no message).

**Scan first, then draw** (CodeStyle.md §5): views scan in a `With` before the `DynamicModule` (`BidsScanChecks`);
the variable list has bare names, the body assigns. Never scan in a `Dynamic` or `Initialization` (5 s limit →
`$Aborted`, "Unresolved Dynamic Content"). Reload is a queued button. Parallel scanning was measured and rejected
(file-system bound); re-measure only for network drives.

**GUI** (`MuscleBidsGUI[]`, `MuscleBidsGUI[dir]`)

- Three layers. `BidsGUIWindow` opens a window with its own kernel: evaluator `"MuscleBIDS"`, added to `EvaluatorNames`
  of `$FrontEndSession` only, so it is not saved in the user's settings. `BidsGUIStudy` is the folder line (Browse,
  recent studies in ``PersistentSymbol["QMRITools/MuscleBidsStudies"]``) around `BidsGUIView[dir]`, the tabs of one study.
  `BidsNewWindow -> False` gives `BidsGUIStudy` in the notebook.
- `BidsGUIView` is made in the `With` of `BidsGUIStudy` or in a queued button, never in a `Dynamic` (5 s limit).
- **The run must not depend on the GUI kernel.** That kernel has crashed in long runs (access violation inside the Wolfram
  kernel, on log text) and took the linked step kernel with it.

- Config and Check tabs are built inside `Block[{$BidsLazy = True}, ..]`: no scan at open, "Not scanned yet, press
  Reload". Stand-alone functions scan when called. The Check tab does not refresh itself after a step.
- Subject selector shared by Run/Config/Check (`allSubs`, `selSubs`), passed as
  `ProcessSubjects -> Dynamic[If[all, All, sel]]`, resolved by `FilterBidsSubjects` with `Setting` at scan time. **The
  names are unique on purpose**: a same-named inner `DynamicModule` variable (`sel` in `BidsCheckFilesView`) captures
  the outer `Dynamic`. Empty selection → "Select subjects or tick All subjects". `steps`, `optVals`, `msgFile` are
  `With` constants.
- **Run** (`BidsStartRun`): writes a script and starts one kernel for the whole queue. On Windows through
  `Win32_Process.Create` (PowerShell): a `StartProcess` child is killed together with its parent kernel. Other systems use
  `StartProcess` (not tested). Files are in `$TemporaryDirectory`, `MuscleBidsRun_<hash of the study path>_<run>_*`:
  `run.wl` (script), `lock.txt` (process id, kept open by the run), `status.json`, `messages.txt`. The name has no process
  id, so every GUI finds the run of its study.
- **Two runs per study** (`runs = {1, 2}` in `BidsGUIView`): `status`, `tail` and `busy` are lists with one item per run, and
  `BidsStartRun[dir, run, subs, rows]`, `BidsRunID`, `BidsStopRun` and `BidsRunStatus` take the run number. `qStart` uses the
  first free run and refuses subjects of an active run (`BidsSubjectOverlap`; `Subjects` in `status.json`): two runs on one
  subject write the same files. `runView[run]` is the status block of one run.
- `BidsRunSteps` runs in that kernel: the steps in order, `$Output` empty, `$Messages` to `messages.txt`,
  `FrontEndObject::notavail` silenced. A step fails on `$Failed`/`$Aborted`/unevaluated. **Step and option names are
  stored as full-name strings** and are `ToExpression`ed after the load.
- `BidsWriteStatus` merges keys into `$BidsStatus` and writes `status.json` (via `.part` and rename). It does nothing
  without a GUI run (`$BidsStatus = None`). `BidsFolderLoop` calls it per subject with the log file and the counts.
- `BidsRunID`: the run is active when Windows refuses to delete `lock.txt`; elsewhere `kill -0`. `SystemProcesses` takes
  seconds. No process while the status says `Running` means `Crashed`; `Starting` gets 60 s.
- The subject list is one picture (`BidsSubjectPicture`) with a click position (`BidsSubjectAt`, `BidsSubjectPick`), not a
  `CheckboxBar`: with 160 subjects that has 320 dynamic parts, and every click stalled the front end.
- `BidsStopRun` kills the process tree and writes `Stopped`.
- **Queue**: tick per step (`qTick`), one queued **Run selected steps** (`qStart`) in pipeline order, `ChoiceDialog`
  with `BidsQueueText` lines. `Failed` ends the queue. `History` in the status keeps the messages per step. The controls stay
  active for the next run, the run button is disabled when both runs are active.
- **Reopen on a fresh kernel**: `Initialization` only sets `loaded` (``"QMRITools`"`` in `$Packages`). The content of `BidsGUIStudy` is
  `Dynamic[If[!loaded, loadButton, gui], TrackedSymbols :> {loaded}]`, so nothing of the package is evaluated before
  the user clicks **Load QMRITools**, which `Get`s the context from `PackageLoadContext` baked in at creation (dev or
  release). No auto-load by choice. The Config and Check tabs are rebuilt on display, so their state is not saved.
- `BidsRunStatus` gives `{status, last log lines}` and is read every 5 s only while a run is active. It reads
  `status.json` and the last 8000 bytes of the log it names (about 1 ms). Never search the study folders here: that took
  0.6 s for 160 subjects and made the notebook flash. `poll` only sets a variable that changed, so nothing is redrawn
  for nothing. Front end "Launch parallel kernels: At startup" makes every new kernel start a pool: use "When needed".
- `BidsFolder[dir, key]` (full path, default without config) / `BidsFolder[config, dir, key]` (join only). Pipeline
  entry points keep relative folders.

**Command line** (`scripts/MuscleBids.wls`, manual chapter "Running from the command line"): steps in the script kernel, each
`CheckAbort[Check[Quiet[step[dir, opts], FrontEndObject::notavail], msgs = True], $Aborted]` with
`FilterRules[opts, Options[step]]`. Uses `CheckBidsSubjects[dir, subs]` (input check; a subject only in dicomData is
valid) and `MuscleBidsSummary[dir, step]` (problem counts, exit code); both share `BidsReportArgsQ`. Exit codes: 0 ok,
1 invalid input, 2 a step aborted, 3 messages or error/unreadable/missing (outdated with `--versioncheck`) in a check
step that ran, or no subject in rawData to check (Convert and config steps never set 3), 4 no step found data (`Files` of the
summary is 0, no dicom sessions for DcmToNii). `finish` prints the last line `MuscleBids finished, exit code ..`: batches need
it, because wolframscript runs nothing and returns 0 when the full script path has a space. `BidsFolderLoop` prints the
progress line per subject outside a notebook (a GUI run has no `$Output`). `--dryrun` uses the same summary and cannot show
what the date check will redo. The script needs `BidsNewWindow` to exist (5.8.3).
**Its `steps`, `methods`, `images` lists repeat the GUI's `steps`/`optVals`: update both.**

## 10. Recipes

**Add a processing method:** add a `Switch` case in the type's worker (`BidsProcessDixon`, `BidsProcessDti`,
`BidsProcessMese`), or a new worker + case in `MuscleBidsProcessI`. Copy the guard structure (CheckFile → json → nii →
import → compute → export → MakeCheckFile → compress). Name result variables as their suffix, declare them, set
`outTypes`. Conversion differences go in `BidsConvert*`. If merged outputs are multi-dim or native, extend `multDim` /
`native` / `binary` / `nonQuant` in `MuscleBidsMergeI`. Shared behaviour: gated `If`s, not a copied body.

**Add a config key:** default in `defaultConfig`, read with `ConfigLookup`, update §6 and the manual.

**Add a `Type`:** `bidsTypes`, a `mandatory` list in `CheckDataDescription` if needed, cases in Convert and Process.

**Change naming:** trace every stage that regenerates the name (Convert → Process sets → Merge
`BuildBidsNameFromConfig` → Segment/Tractography targets → Analysis → `BidsCheckFiles`). Existing studies on disk depend
on the current names.

## 11. Function index (in file order)

| Functions | Role |
| --- | --- |
| `debugBids`, `dataToLog`, `compress`, `BidsExportNii`, `BidsParallelMap`, `WipStrip`, `StringStrip` | debug/log helpers, compression flag, export of one or more maps, parallel map, strip `WIP` / `-_. ` |
| `BidsType`, `BidsValue`, `BidsString`, `GetClassName`, `BidsKeyName`, `BidsStackLabel`, `BidsStackIndex`, `BidsStackNames`, `BidsSeriesFiles` | entity helpers; last three map repeated Labels to stacks and series |
| `SubNameToBids`, `PartitionBidsName`, `PartitionBidsFolderName`, `GenerateBidsName/FolderName/FileName` | names ↔ parts |
| `SelectBids`, `SelectBidsFolders/Subjects/Sessions`, `FilterBidsSubjects` | find `sub-*/ses-*/<folder>`; the `ProcessSubjects` filter (loop, `GetProtocolNames`, `BidsSubjectList`) |
| `defaultConfig`, `ConfigLookup`, `CheckConfig`, `GetConfig`, `MergeConfig`, `BidsFolder` | config |
| `BuildBidsNameFromConfig` | config target lists → file names |
| `ImportJSON`, `GetJSONPosition`, `MergeJSON`, `SourceJSON`, `OptionsToJSON`, `JSONSafe` | json |
| `ViewConfig`, `MakeTable`, `ViewProtocolNames`, `GetProtocolNames`, `SelectSubjects`, `CheckConfigLabels` | inspection UI (`SelectSubjects[dir, Dynamic[sel]]` reads the folder list once) |
| `BidsJsonFiles`, `$BidsScan`, `BidsProtocolNames`, `BidsSubjectList`, `BidsTable`, `BidsCheckView`, `BidsCheckRows`, `BidsPresentRows`, `CheckBidsOutput`, `CheckCustomConfigs`, `BidsCustom*`, `BidsConfigFile`, `MuscleBidsConfig`, `MuscleBidsCheck` | check views (§9) |
| `ManageCheckFiles`, `BidsCheckFilesView`, `BidsScanChecks`, `BidsCheckStatus`, `BidsReadCheck`, `BidsCheckFiles` | check-file manager |
| `BidsReportData/Layout/Markdown/Pdf`, `BidsCheckClass`, `BidsSessionFolder`, `BidsLogFile`, `MuscleBidsReport`, `BidsReportView/Export`, `BidsReportArgsQ`, `MuscleBidsSummary`, `CheckBidsSubjects` | report, CLI wrappers |
| `MuscleBidsGUI`, `BidsGUIWindow`, `BidsGUIStudy`, `BidsStudyList`, `BidsGUIView`, `BidsQueueText` | GUI |
| `BidsStartRun`, `BidsRunSteps`, `BidsWriteStatus`, `BidsRunStatus`, `BidsRunID`, `BidsStopRun`, `BidsRunFile`, `BidsLogTail` | independent run of the GUI |
| `CheckDataDescription`, `BidsSubjectDatasets`, `BidsFolderLoop` | validation, the driver |
| `BidsDcmToNii(I)` | step 1 |
| `MuscleBidsConvert(I)`, `BidsConvertDixon/Dwi/Mese`, `DixonImageRole`, `DixonSourceScale`, `BidsDcmConsistentQ`, `CheckPos`, `DelFiles`, `BidsFileGeometry`, `BidsAffine`, `BidsImportNii`, `BidsImportDiff`, `BidsGeometry` | step 2 + geometry helpers |
| `BidsStackOrder`, `BidsCommonVox`, `BidsRescaleStacks`, `BidsTargetPieces`, `BidsJoinPieces` | merge geometry |
| `MuscleBidsProcess(I)`, `BidsProcessDixon`, `BidsProcessDwiPrep`, `BidsProcessDti`, `BidsProcessMese` | step 3 |
| `MuscleBidsMerge(I)`, `BidsAlignStack` | step 4, registration of one stack |
| `MuscleBidsSegment(I)`, `BidsSegMethods`, `BidsSegTag`, `BidsSegmentRun` | step 5 |
| `MuscleBidsTractography(I)` | step 6 |
| `MuscleBidsAnalysis(I)`, `BidsAnalysisLabels`, `BidsImportSeg`, `BidsMaskSeg`, `BidsLabelIndex`, `BidsLabelSize`, `BidsMaskStats`, `BidsAnalysisImport`, `BidsQuantImage`, `BidsSliceData`, `Bids2DImage` | step 7 |
| `BidsCheckInputs`, `BidsCheckDate(String)`, `BidsDoneQ`, `BidsInputsUsable`, `BidsCheckOutdatedQ`, `BidsStackChecks`, `BidsCheckBase` | outdated-input checks (§8) |

External: `AddToLog`, `SetLogFile`, `ImportLog`, `ShowLog`, `ResetLog`, `MakeCheckFile`, `CheckFile` (LoggingTools);
`DcmToNii`, `ImportNii*`, `ExportNii`, `CompressNiiFiles`, `NiiFileGeometry`, `GeometryRescale`, `GeometryInfo`
(NiftiTools); `ConvertExtension`, `NiiFileExistQ`, `DateName`, `PackageLoadContext` (GeneralTools); `JoinSets`,
`SplitSets` (ProcessingTools); `SegmentData`, `RunMuscleMap`, `SegmentationInfo` (SegmentationTools).

## 12. Quirks: open and intentional

✔ = confirmed with wolframscript. Ask the user before fixing an open one; some may be relied upon.

| # | Where | Issue |
| --- | --- | --- |
| Q6 | `BidsDcmToNii` options | **Open.** `BidsIncludeSession` declared but never forwarded. |
| Q13 | Convert globbing | **Open.** Convert's own `*<label>*` glob matches longer labels (`DIXON1` ↔ `DIXON10`). Process uses `BidsJsonFiles` (whole entity). |
| Q14 | `BidsFolderLoop` step 1 | **Open.** `CheckDataDescription` runs on the `conversion` block; result unused. |
| Q15 | Convert Dixon-A Siemens | **Open.** Phase/real/imag scaling untested (no data); the log flags it. Magnitude tested. |

## 13. Log: fixed quirks

Kept so they are not fixed again.

| # | Where | Issue |
| --- | --- | --- |
| Q1 ✔ | `BuildBidsNameFromConfig` vs `CheckDataDescription` | **Fixed.** `Key` is stored stripped (`DIX_OS`→`DIXOS`), so the first element of a target is stripped before it is compared. |
| Q2 ✔ | `BuildBidsNameFromConfig` | **Fixed.** Non-keyed targets match `InFolder` and `Type` (megre and tse both in `dix`), fallback folder-only. |
| Q3 ✔ | Merge `SplitRegistration` | **Fixed.** Example configs wrote `"Split"` (never read); renamed. |
| Q4 ✔ | Analysis `MaskErosion` | **Fixed in configs.** Read from `Analysis`, not `Analysis.Options`; example configs moved. `TractWeighting` is read from `Analysis`. |
| Q5 ✔ | Analysis input Class | **Fixed.** Inputs used `Analysis.Class` while Merge names by dataset Class; now `DataClass`. |
| Q7 | Merge | **Fixed.** Moving-files check tested `tarStack`. |
| Q8 ✔ | `CheckDataDescription` | **Fixed.** `Chunks` missing from the label check, misplaced bracket. |
| Q9 ✔ | Segment Registration | **Fixed.** Registered three single slices; string `"Automatic"` wrote `done` without running; missing files crashed. |
| Q10 ✔ | Analysis | **Fixed.** `segF` not in Block locals. |
| Q11 ✔ | Convert dwi | **Fixed.** Without bval/bvec the dataset is logged and skipped and the raw files are kept; it used to delete them without output. |
| Q12 ✔ | Convert megre/tse | **Fixed.** An unknown `Process.Method` is logged and skipped. Anat types are still not converted. |
| Q16 ✔ | Process dwi | **Fixed.** `outTypes` not reset per set: prep outputs of set 1 overwrote set 2. Now per-set reset and per-type worker `Block`s. |
