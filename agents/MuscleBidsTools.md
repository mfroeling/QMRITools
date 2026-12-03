# MuscleBidsTools: agent guide to the Muscle-BIDS pipeline

This is a map of [QMRITools/Kernel/MuscleBidsTools.wl](../QMRITools/Kernel/MuscleBidsTools.wl) (~3700 lines), the
config-driven processing pipeline that goes from DICOM to per-muscle Excel sheets. Read it before you change
anything in that file.

- Code state: as of 2026-12-03 (5.6.0), including the merge by scanner position and the GUI queue.
- Line numbers (`L123`) drift over time. Grep for the function name if a number no longer matches.
- Diagrams of the call graph (who calls what, and why): [MuscleBidsCodeMap.md](MuscleBidsCodeMap.md).
- Index of all agent docs: [AGENTS.md](../QMRITools/AGENTS.md). Code style for this repo: [CodeStyle.md](CodeStyle.md).
  The segmentation step (§6.5) calls `SegmentData`: [SegmentationTools.md](SegmentationTools.md).
- The user manual is [QMRITools/BIDS Example/BIDS-config.md](../QMRITools/BIDS%20Example/BIDS-config.md) (v2.2, 2026-11-18, for analysts new to Mathematica, ordered from beginner to expert: each topic is explained once and linked elsewhere, figures in `figures/`, troubleshooting in "When something goes wrong"),
  built to `BIDS-config.pdf` in the same folder with `python agents/build_pdf.py` (pandoc + headless Chrome, style in
  `agents/manual.css`). It replaces `BIDS-config.docx` (v1.1). **Update the manual when a config key, default or check/view
  function changes, and rebuild the PDF.** Section 9 lists how the old docx differed from the code (history). When
  manual and code disagree, the code wins.

---

## 1. How the user runs it

The user runs everything from a notebook in the study folder (`dir`, the folder that holds `config.json`):

```wolfram
<< QMRIToolsDev`                 (* loads the paclet from the local working tree *)
SetDirectory[NotebookDirectory[]];

ViewConfig[dir]                  (* tabbed view of config.json + defaults *)
SelectSubjects[dir]              (* checkbox UI over dicom folders -> copy list to clipboard *)
subs = All;

BidsDcmToNii[dir, ProcessSubjects -> subs]                          (* 1 dicom -> raw nii (dcm2niix) *)
ViewProtocolNames[dir, ProcessSubjects -> subs]                     (* protocol names for the config *)
CheckConfigLabels[dir, subs]                                        (* check Labels vs ProtocolName *)
MuscleBidsConvert[dir, ProcessSubjects -> subs]                     (* 2 raw nii -> BIDS named nii *)
MuscleBidsProcess[dir, ProcessSubjects -> subs, VersionCheck -> False]      (* 3 fitting *)
MuscleBidsMerge[dir, ProcessSubjects -> subs, VersionCheck -> False]        (* 4 join stacks + register *)
MuscleBidsSegment[dir, ProcessSubjects -> subs, VersionCheck -> False]      (* 5 CNN segmentation *)
MuscleBidsTractography[dir, ProcessSubjects -> subs, VersionCheck -> False] (* 6 tracts *)
MuscleBidsAnalysis[dir, ProcessSubjects -> subs, BidsOutputImages -> "None"](* 7 xlsx + images *)
```

Every step is **idempotent**: it skips work that a `*_check.json` file marks as done (section 7). The user reruns
the whole chain repeatedly as new subjects arrive.

`MuscleBidsGUI[dir]` wraps this chain: tab **Run** has a checkbox per step with a control per option (checkboxes for
`VersionCheck` and `DeleteAfterConversion`, menus for `BidsTractographyMethod` and `BidsOutputImages`), one "Run
selected steps" button that runs the ticked steps as a queue in pipeline order, an "All subjects" toggle with the
`SelectSubjects` list, a Stop button and a live status; tab **Config** is `MuscleBidsConfig[dir]`
and tab **Check** is `MuscleBidsCheck[dir]`. Each step runs in a separate kernel (section 8), so nothing is echoed into the
notebook.

Example configs from real studies are in [`QMRITools/BIDS Example/`](../QMRITools/BIDS%20Example/), next to the
basic `config.json`:

| Config | What it exercises |
| --- | --- |
| `motion_config.json` | Classic: 6 `Stacks` per contrast, `Dixon` (raw complex echoes), DTI with tractography plus harmonic denoise, EPGT2. **No duplicate Type+Suffix**, so there are no keys in the Targets. Flat `analysis`. |
| `motor_config.json` | Many body regions (Head/Calf/Body/Shoulder). `Dixon-A` everywhere (both recon and raw source). `tse` type. `Chunks` and `Volumes` classes. Duplicates everywhere, so **every Target starts with a dataset key**. No `analysis` section. |
| `twitch_config.json` | `Dixon-P` with `Types` vector (4D recon nii). Segment `Dimensions: "2D"` and `VoxSize`. Duplicates, so keys. |
| `boch_config.json` | `Dixon-B` with `EchoTime`, mese with `EchoTime` (4D nii), `conversion.Version: "17"`, **nested `analysis`** (one block per key `OS`/`US`), and keys that contain `_` (see quirk Q1). |

---

## 2. Folder layout and data flow

```text
<dir>/                                   study root; functions SetDirectory here, all folders relative
  config.json
  01_sourcedata/  (folders.dicomData)    <subj> or <subj>_<ses> dicom folders (+ optional per-subject config.json)
  02_rawdata/     (folders.rawData)
    DcmToNii_<DateName>.log
    sub-<s>/ses-<e>/
      raw/                               dcm2niix output, files deleted after Convert (DeleteAfterConversion)
      dix/ dwi/ quant/ anat/ miss/       MuscleBidsConvert output (folder = BidsType[Type])
      sub-<s>_ses-<e>_BIDSConvert.log
      sub-<s>_ses-<e>_config.json        copied per-subject config (if present)
  03_derivatives/ (folders.derivedData)  sub/ses/<typefolder>/   MuscleBidsProcess output (native space)
  04_merged/      (folders.mergeData)    sub/ses/<typefolder>/ + seg/   Merge, Segment, Tractography
  05_analysis/    (folders.analysis)     sub/ses/*.xlsx|wxf|jpg + All_<DateName>.xlsx|wxf
```

| # | Public function | Reads (`folders.*`) | Writes | Worker | `Method->` string | Log file |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | `BidsDcmToNii` | dicomData | rawData/sub/ses/raw | `BidsDcmToNiiI` | `"BidsDcmToNii"` | `rawData/DcmToNii_<date>.log` (one per run) |
| 2 | `MuscleBidsConvert` | rawData (`InFolder` = `raw`) | rawData (in place) | `MuscleBidsConvertI` | `"MuscleBidsConvert"` | `rawData/sub/ses/<nam>_BIDSConvert.log` |
| 3 | `MuscleBidsProcess` | rawData | derivedData | `MuscleBidsProcessI` | `"MuscleBidsProcess"` | `derivedData/sub/ses/<nam>_BIDSProcess.log` |
| 4 | `MuscleBidsMerge` | derivedData | mergeData | `MuscleBidsMergeI` | `"MuscleBidsMerge"` | `mergeData/.../<nam>_BIDSMerge.log` |
| 5 | `MuscleBidsSegment` | mergeData | mergeData | `MuscleBidsSegmentI` | `"MuscleBidsSegment"` | `..._BIDSSegment.log` |
| 6 | `MuscleBidsTractography` | mergeData | mergeData | `MuscleBidsTractographyI` | `"MuscleBidsTractography"` | `..._BIDSTractography.log` |
| 7 | `MuscleBidsAnalysis` | mergeData | analysis | `MuscleBidsAnalysisI` | `"MuscleBidsAnalysis"` | `analysis/sub/ses/<nam>_BIDSAnalysis.log` |

`<nam>` = `GenerateBidsName[<|sub, ses|>]`, for example `sub-001_ses-1`.

Stage dependencies are carried only by files on disk. There is no in-memory state between stages. Stage N finds its
input by **regenerating the file name** that stage N-1 wrote (section 4). Changing a naming rule in one stage therefore
breaks every later stage.

---

## 3. Architecture: the call chain

Every public step uses the same three-tier overload chain, then goes through one shared loop:

```text
MuscleBidsX[dir]                          -> MuscleBidsX[dir, GetConfig[dir]]
MuscleBidsX[dir, config_Association]      -> SetDirectory[dir];
                                             MuscleBidsX[ConfigLookup[config,"folders",IN],
                                                         ConfigLookup[config,"folders",OUT],
                                                         config["datasets"]   (* "analysis" for step 7, "conversion" for step 1 *)
                                                         , opts];
                                             SetDirectory[old]
MuscleBidsX[inFol, outFol, datDis]        -> BidsFolderLoop[inFol, outFol, datDis, Method -> "MuscleBidsX", opts]
                                             (MuscleBidsAnalysis also joins all per-subject .wxf into All_<date>.xlsx afterwards)

BidsFolderLoop (L986)                     one loop, all 7 steps
  for fol in subject/session folders:            (* SelectBids[inFol,"ses"]; dicom dirs for BidsDcmToNii *)
      ass  = SubNameToBids[fol, met]              (* <|sub, ses|> *)
      out  = GenerateBidsFolderName[outFol, ass]  (* outFol/sub-x/ses-y *)
      {custom, datDis} = CheckConfig[fol, out]    (* per-subject config patch, copied to out *)
      datDis = CheckDataDescription[BidsSubjectDatasets[datDisIn, datDis], met]  (* custom config only patches datasets of the main config; the check viewer (BidsCheckFiles) uses the same helper; validate + add Key/HasDuplicate/InFolder/OutFolder/Class/Suffix *)
      SetLogFile/ImportLog/ShowLog
      Switch[met,
        "BidsDcmToNii"       -> BidsDcmToNiiI[fol, out, datDisIn]
        "MuscleBidsAnalysis" -> MuscleBidsAnalysisI[{fol, outFol}, #, versCheck, imOut] & /@ datDis
        _ -> for type in datDis:                 (* each dataset description *)
               if type has $Failed key -> log + skip
               for folIn in SelectBids[fol, type["InFolder"]]:   (* e.g. .../sub-1/ses-1/dix *)
                   Echo[...]; Switch[met,
                     Convert  -> MuscleBidsConvertI[folIn, type, delete]
                     Process  -> MuscleBidsProcessI[{folIn, outFol}, type, versCheck]
                     Merge    -> MuscleBidsMergeI[{folIn, outFol}, {type, datDis}, versCheck]
                     Segment  -> MuscleBidsSegmentI[{folIn, outFol}, {type, datDis}, versCheck]
                     Tracto   -> MuscleBidsTractographyI[{folIn, outFol}, {type, datDis}, versCheck, tractMet]]
      SetLogFile[]
```

Important consequences:

- **Workers get the full `datDis` list (`allType`)** in Merge, Segment and Tractography, so they can resolve
  Targets that point at *other* datasets.
- The loop order is subject → dataset (config order) → input folder. In Merge the target dataset is simply
  rebuilt from derivatives when its merged file does not exist yet, so dataset order is not critical.
- `outFol` passed to workers is the **stage root** (for example `04_merged`), not the subject folder. Workers rebuild
  sub/ses paths themselves through `PartitionBidsFolderName[folIn]` → `{root, parts}`.
- `BidsFolderLoop` options: `Method`, `ProcessSubjects`, `VersionCheck`, `DeleteAfterConversion`,
  `BidsTractographyMethod`, `BidsOutputImages`, `BidsShowLog` (default `False`; gates the `ShowLog[]` popup per
  subject). **`BidsIncludeSession` is not among them** (see Q6).

### Subject selection (`ProcessSubjects`)

`subs` is matched by `SubNameToBids` (L304). Both sides are turned into `<|"sub"->.., "ses"->.., "suf"->{}|>` and
compared:

| Input | Result |
| --- | --- |
| `"001_2"` (dicom folder style) | `<\|sub->001, ses->2\|>` |
| `"001"` (no session) | `<\|sub->001, ses->001\|>`, **forced session `001`** |
| `"sub-001_ses-2"` | `<\|sub->001, ses->2\|>` |
| folder `02_rawdata\sub-001\ses-2` | `<\|sub->001, ses->2\|>` |

So `"001"` will **not** match `ses-2`. Pass what `SelectSubjects` copies (the dicom folder names). Subject and session
names must not contain `-`, `_`, `.` or spaces.

---

## 4. The naming system (the core of the whole file)

### Entities and types

```wolfram
bidsClass = {"Volume","Volumes","Stacks","Repetitions","Chunks","Acquisitions","Mixed"};
bidsClassKey = <|"Volume"|"Volumes" -> "vol", "Stacks" -> "stk", "Chunks" -> "chunk", "Repetitions" -> "rep", "Acquisitions" -> "acq"|>;
bidsTypes = <|"T1w"|"T1w-FS"|"T2w"|"T2w-FS" -> "anat", "megre"|"tse" -> "dix",
              "mese"|"T1"|"T2"|"wT2" -> "quant", "dwi" -> "dwi", "seg" -> "seg"|>;  (* unknown -> "miss" *)
```

`Stacks` is the old (pre-BIDS) name of `Chunks`: they behave the same, only the file entity differs (`stk-` or `chunk-`),
so existing data keeps its names. All class to entity mapping goes through `bidsClassKey` (`GetClassName`),
`BidsKeyName[class]` (dataset key entity, `stk` for Stacks else `chunk`) and `BidsStackLabel[file]` (the `stk` or `chunk`
label of a file). `Mixed` (a mix of Chunks and Volumes) is accepted by the checks but has no entity yet (to do; its file
names get a `Null` part).

- `GenerateBidsName` (L380) writes entities in the fixed order `sub, ses, vol, stk, rep, chunk, acq, part`, then `type`,
  then the `suf` list, all joined with `_`.
- `GenerateBidsFileName[root, parts]` = `root/sub-x/ses-y/<BidsType[type]>/<GenerateBidsName>`, with **no extension**.
  Callers append `.nii`, `.json`, `_<output>.nii`, or use `ConvertExtension`.
- `PartitionBidsName` (L340) is the inverse. `k-v` tokens become entities. The first remaining token becomes `type`
  **only if** it is a key of `bidsTypes`. The rest go to `suf`. A token is dropped from `suf` if it contains any
  entity key as a substring (so a suffix named `subX` would vanish).
- `PartitionBidsFolderName[fol]` = `{text before "sub-", PartitionBidsName[path parts containing "-"]}`. For a bare
  folder it returns the key `"parts"->{}` instead of `"suf"`. That is harmless.

Examples, checked with wolframscript on 2026-09-22:

```text
PartitionBidsName["sub-001_ses-1_stk-DIXOS_megre_dix_wat"]
  -> <|sub->001, ses->1, stk->DIXOS, type->megre, suf->{dix, wat}|>
GenerateBidsFileName["04_merged", <|sub->001, ses->1, chunk->BodyDIX, type->seg, suf->{auto,megre,dix,outph}|>]
  -> 04_merged\sub-001\ses-1\seg\sub-001_ses-1_chunk-BodyDIX_seg_auto_megre_dix_outph
GetClassName["Chunks", "DIX-SRC-Body-1"] -> chunk -> DIXSRCBody1
```

### Which entity carries what, per stage

| Stage | Entity used | Value |
| --- | --- | --- |
| Convert → Process outputs (per acquisition) | `GetClassName[Class, label]`: Volume/Volumes→`vol`, Stacks→`stk`, Chunks→`chunk`, Repetitions→`rep`, Acquisitions→`acq` | `StringStrip[label]` (`-_. ` removed) |
| Merge / Segment / Tractography / Analysis (merged) | `BidsKeyName[Class]`: `stk` if Class=="Stacks", else `chunk` | `StringStrip[datasetKey]`, **only if `HasDuplicate`** |

- Raw file: `02_rawdata/sub-1/ses-1/dix/sub-1_ses-1_stk-DIXON1_megre_dix_real.nii`
- Derived: `03_derivatives/.../dix/sub-1_ses-1_stk-DIXON1_megre_dix_wat.nii` (plus `..._megre_dix_check.json`)
- Merged: `04_merged/.../dix/sub-1_ses-1[_stk-DIXOS]_megre_dix_wat.nii`

### `Key` and `HasDuplicate` (added by `CheckDataDescription`, L874)

- `Key` = `StringStrip[datasetName]`, so `"DIX_OS"` becomes `"DIXOS"`.
- `HasDuplicate` is **one global flag**. It is True for **every** dataset as soon as **any** two datasets share
  `{Type, Suffix}`. Then every merged file name carries the key, and every Target/Segmentation list in the config must
  start with a dataset key (motor, twitch and boch configs). Without duplicates there are no keys and Targets have none
  (motion config).

### `BuildBidsNameFromConfig` (L607–668): turning config lists into paths

It has three forms:

1. `BuildBidsNameFromConfig[{root, parts}, datType]`: the merged output base name of this dataset
   (`..._[key]_<Type>_<Suffix>`).
2. `BuildBidsNameFromConfig[{root, parts}, datType, con_String]`: the list of **per-stack input** `.nii` names for
   contrast `con` (`<Type>_<Suffix>_<con>`, one per Label; for `Volumes` only the first Label).
3. `BuildBidsNameFromConfig[{outRoot, (inRoot,) parts}, {datType, all}, targetList]`: resolves a config target list
   such as `["DIX_OS","megre","dix","wat"]` or `["megre","dix","outph"]`:
   - If `First[target]` is a known `Key`, then key = it, type = next element, suf = rest. Otherwise key = this dataset's
     own key and the whole list is type+suf.
   - Without `inRoot` it returns one merged name `.nii`. With `inRoot` it returns the per-stack derived names of the
     target dataset, used for `tarStack` in Merge.
   - Non-keyed targets pick the target dataset via `#["InFolder"] === First[suf]`. That only works when the dataset's
     `Suffix` equals its BIDS folder (in practice `dix`). It now matches `Type` too, see Q2 (fixed).

### Relation to BIDS and ORMIR-MIDS

Where these names and the sidecar fields deviate from BIDS and ORMIR-MIDS, and the possible fixes, is in
[BidsCompliance.md](BidsCompliance.md).

---

## 5. Config reference (what the code actually reads)

`ConfigLookup[assoc, section, key]` = `assoc[section][key]`, falling back to `defaultConfig[section, key]` (L480).
Keys not listed below are **ignored silently**. `MergeConfig` is a recursive deep merge: the patch wins, nested
associations merge.

### Top level

| Key | Used by | Notes |
| --- | --- | --- |
| `folders.{dicomData,rawData,derivedData,mergeData,analysis}` | all | defaults `01_sourcedata` … `05_analysis` |
| `conversion.Version` | BidsDcmToNii → `DcmToNii[UseVersion->]` | `1` (default on macOS; the default on other systems is `"Own"`) → asset `DcmToNii`; anything else → asset `"DcmToNii-"<>ToString[v]` (for example `"Own"`, `"17"`) |
| `conversion.MergeEchos` | BidsDcmToNii → `DcmToNii[MergeEchos->]` (dcm2niix `-m y`/`-m n`) | `True`; read with `Lookup` so a `conversion` block with only `Version` still works. Set `false` for classic (one file per slice) Philips Dixon, e.g. after a PACS/XNAT export: `-m y` stacks all files of a series before dcm2niix checks real/imaginary, so the 12 R/I echo volumes end up in one file with an unreliable order. Magnitude/phase series become one `_phMag` file (all echoes, both types); since 5.5 `MuscleBidsConvertI` skips any label with a `_phMag` file and logs the fix (before, the `ImageType` ending in `PHASE` made it the `_ph` file and Process found no magnitude). Enhanced MR (one multiframe file) splits within the file either way. After `-m n` a classic magnitude has `ImageType` ending in `MAGNITUDE`, not `MIXED`; Dixon-A reads both (`dixonSourceTags`) |
| `datasets` | steps 2–6 | one entry per dataset; the entry name becomes `Key` |
| `analysis` | step 7 | **flat** (contains `Analysis`, so it is wrapped as `{"Default"->...}` with no key) or **nested** (one block per name, where the name becomes the key used in file names) |

### Dataset description (validated by `CheckDataDescription[list, met]`, L904)

| Key | Required for | Default / derived |
| --- | --- | --- |
| `Label` | Convert (mandatory) | string or list of ProtocolNames (without `WIP `). Also used to glob files in Process/Merge (`*<stack name>*.json`). A name repeated in one dataset's list (not `Volumes`) is the n-th series with that ProtocolName by `SeriesNumber`, stack name `StringStrip[label]<>n` (`BidsStackNames`/`BidsStackIndex`); a name used once keeps the old behaviour (all matches, `CheckPos` takes the last). If the series count differs from the repeat count the dataset is skipped for that subject with a log line |
| `Type` | all | must be a `bidsTypes` key, else message and folder `miss` |
| `Class` | – | default `"Volume"`. Volume needs a string Label; list classes need a list |
| `Suffix` | – | default `""` |
| `InFolder` | – | Convert: `raw`; others: `BidsType[Type]` |
| `OutFolder` | – | always `BidsType[Type]` (set, but hardly used) |
| `Merging` | Merge (mandatory) | a dataset without it is logged as "Wrong data description" and skipped in Merge |
| `Process`, `Segment`, `Tractography` | optional | a missing section means the step logs a skip for that dataset |

### `Process` (MuscleBidsProcess, and a few keys for Convert)

| Key | Default | Read in | Meaning |
| --- | --- | --- | --- |
| `Method` | – | Convert (megre/tse), Process | Dixon: `Dixon`, `Dixon-B`, `Dixon-P`, `Dixon-S`, `Dixon-A`. dwi: `DTI`. mese: `EPGT2`, `Exp` |
| `Types` | `{wat,fat,inph,outph}` (Process only) | Convert Dixon-P/S, Process branch 1 | vector = order of volumes in a 4D nii (Dixon-P); matrix `[[suffix, fileTag]..]` = separate files (Dixon-P: tag is the last `_` token of the file name; Dixon-S: `SeriesDescription == label_tag`) |
| `EchoTime` | – | Convert | Dixon-B: `[TE1, dTE]` ms. mese: echo spacing ms (switches mese conversion to "single 4D file" mode, only for data from a dcm2niix that is not consistent (`BidsDcmConsistentQ`), otherwise ignored and logged) |
| `MaskComponents` | 2 | Process (all `Mask` calls of the `MuscleBidsProcessI` workers: Dixon-P/S, Dixon B0 mask, DTI, EPGT2/Exp) | `MaskComponents`; 2 = two legs |
| `Masking` | 5 | Process dwi/mese | `Mask` threshold |
| `FlipPermute` | `{{1,1,1},{x,y,z}}` | DTI prep | `FlipGradientOrientation` |
| `RegistrationDimension` | `"3D"` | DTI prep | `"2D"` → `RegisterCardiacData` (and disables split) |
| `RegistrationMethod` | `"bspline"` | DTI prep | `MethodReg` |
| `SplitRegistration` | False | DTI prep | `RegisterDiffusionDataSplit` (left/right separate) |
| `RicianCorrection` | True | DTI prep | `PCARicianCorrect` of the `PCADeNoise` call (Rician noise-bias correction of `den`, so `snr`, `reg`, `filt` and the tensor fit see the corrected data). Written to the prep json settings |
| `GradientCorrection` | False | DTI | coil name string (for example `"WA1"`), needs `Offset` in json (written by Convert) |
| `IVIMCorrection` | True | DTI | IVIM fit then `IVIMCorrectData` before the tensor fit |
| `FasciculationDetection` | False | DTI | `FindActivations` on the normalised `reg` data |
| `FasciculationBvalue` | 0 | DTI | minimum b-value of the volumes used for the detection (`SelectBvalueData[{reg, val, grad}, b]`); written to the output json |
| `AnisotropicFilter` | True | DTI prep | `P2SDenoise` → `filt`. False → `filt` is a copy of `reg`; json `"AnisotropicFilter"` is `"None"` |
| `DixonFixT2` | True | Dixon-A | `DixonFixT2` of `DixonReconstruct`. True → fitted R2′, R2\* rebuilt from R2′ + FF-weighted water and fat R2, extra outputs `t2prime`/`r2prime`. False → fitted R2\*, no `t2prime`/`r2prime` files |
| `DixonGraphCut` | 3 | Dixon-A | `DixonGraphCut` of `DixonPhase`: block size in voxels, `false` turns the graph cut off |
| `DixonPrecessions` | 1 | Dixon-A, Dixon-B | `DixonPrecessions` (1 or −1) for `DixonPhase`, `DixonReconstruct` and `DixonPrecessionCheck` |
| `DixonUnwrapSplit` | true | Dixon-B | `true`: `UnwrapSplit` (left and right leg unwrapped separately, `FindMiddle`). `false`: `Unwrap` 3D on the whole volume, for a single limb (arm, one leg) |
| `DixonPhaseCorrection` | False | Dixon, Dixon-A | `DixonPhaseCorrection` of `DixonReconstruct` (`False`, `True`): the unmodelled echo phase (eddy currents of the bipolar readout) is fitted inside the IDEAL fit as one quadratic field over the stack, per echo (DixonTools.md §4b). Coordinates: `DixonGeometry -> dixAff` (scanner, feet-head from the stack centre), or `dixVox` without geometry in the header. Needs ≥ 6 echoes, works without `DixonFixBonds`. Extra output `phcal` ({z, echo, y, x}, rad), json `DixonCorrection` (`PhaseCorrectionInfo` with `Corrected`, coefficients) |
| `DixonFixBonds` | False | Dixon, Dixon-A, >6 echoes | `DixonFixBonds` of `DixonReconstruct` (`False`, `True` = `[0.85, [0.2, 0.4]]`, or `[refFF, [low, high]]`): db fixed to the median db of the voxels with FF > refFF below FF `low`, blended to the fitted db at `high`. Outputs `dbond` (fitted, free db) and `dbondw` (db used), json `DixonCorrection` |
| `EPGCalibrate` | True | EPGT2 | `EPGCalibrate` of `EPGT2Fit`. False → no calibration, the fat T2 is `EPGFatT2` and B1 is fitted per voxel; json `"EPGCalibration"` is `"None, fixed fat T2"` |
| `EPGFatT2` | 150 | EPGT2 | `DictT2fValue` in ms, only used with `EPGCalibrate` false (the calibration replaces it) |
| `Settings` | – | EPGT2 | `[[exName, exAngle, {..}], [refName, refAngle, {..}]]` → `GetPulseProfile`, or plain numbers `[ex, ref]` |
| `Shift` | – | EPGT2 | `true` → fat profile shift from `GetPulseProfile[..., FatFieldStrength -> json MagneticFieldStrength]` (3 T if missing), in profile samples. EPGT2 always runs with `DictT2IncludeWater -> True` and `"2compF"` calibration (Keene 2020 method C, 90/10 adipose tissue), so `fatfr` is a lipid fraction like Dixon; the calibrated `{T2fat, B1}` is logged and written as `EPGCalibration` in the output json. Details: [EPGT2.md](EPGT2.md) |

### `Merging`

| Key | Default | Meaning |
| --- | --- | --- |
| `Target` | – | target list (section 4). Its space becomes the common space |
| `Moving` | – | one suffix of *this* dataset that is registered to the target |
| `Process` | – | suffixes carried to merged space. Multi-dim ones (`tens`, `data`, `filt`, `fasc`, `reg`) are handled specially |
| `Overlap` | 0 | slices; int or `[overTarget, overNative]`. `0` → no motion correction, no padding. Only used when the stacks have no scanner position (§6.4) |
| `Padding` | 0 | pad the overlap |
| `Motion` | True | `JoinSets[MotionCorrectSets->]`, and whether to register when target is same dataset |
| `Reverse` | False | stack order reversed (Body Chunks in the motor/twitch configs). Only used when the stacks have no scanner position; with a position it is always True |
| `SplitRegistration` | **True** | `RegisterDataSplit` for all but the top stacks: True = top 1 whole, integer n = top n whole, False = none split; any other value (0, 2., a string) logs a warning and counts as True. Top = with a scanner position the most superior stack (world +z, also for feet-first data whose slice axis points inferior), else the last stack in the merge order with Reverse, else the first. Fixed 2026-12-03 (BM-3). Example configs used `"Split"` (never read); fixed 2026-10-29 (Q3) |

### `Segment`

| Key | Default | Meaning |
| --- | --- | --- |
| `Target` | – | target list, or list of target lists → one segmentation each |
| `Location` | `"Body"` | `SegmentData` location (`Legs`, `LegsHip`, `LowerLegs`, `Shoulder`, …) |
| `Device` | `"CPU"` | `TargetDevice` |
| `Dimensions` | `"3D"` | `"2D"` or `"3D"` → `SegmentationDimension`; other values log a warning and become `"3D"` |
| `Method` | `Automatic` | one method or a list, each written next to the others with its own tag and check file (`bidsSegTags`): `"Automatic"` (CNN, `auto`), `"MuscleMap"` (`RunMuscleMap`, `musclemap`), `"Registration"` (`reg`, registers an existing segmentation with `Target`, `Moving`, `Segmentation`, `VoxSize`). Symbol and string both work (5.5). An unknown method logs and writes check `error` under its lower-case name |
| `MuscleMapEnvironment` | Automatic | conda environment folder of MuscleMap (`MuscleMapPythonEnvironment`). Automatic searches the usual conda locations |
| `VoxSize` | Automatic | **only used by the Registration method** (the twitch config sets it for Automatic, where it has no effect) |

### `Tractography`

| Key | Default | Meaning |
| --- | --- | --- |
| `Target` | – | tensor, for example `["dwi","dti","tens"]`. The output base replaces the last element with `trk` |
| `Stopping` | – | `[[targetList, [min,max]], ...]`. Rescaled to the tensor voxel size if needed |
| `Segmentation` | – | seg target list (for example `["seg","auto","megre","dix","outph"]`). Needed for segmenting tracts and for HarmonicDenoise |
| `FlipPermute` | `{{1,1,1},{x,y,z}}` | `TensorFlips` / `TensorPermutations` |
| `TractLength` | `{15,500}` | fiber length range |
| `TractAngle` | 25 | maximum fiber angle |
| `TractSeed` | 0.66 | < 1 → `Scaled` |
| `TractStep` | `"Automatic"` | non-number → auto |
| `TractMethod` | `"RK4"` | `TractMethod` of `FiberTractography` (also the harmonic run) |
| `TractInterpolation` | 0 | `InterpolationOrder` of `FiberTractography` (also the harmonic run) |
| `SegmentLength` | `{15,500}` | fiber length range for tract segmentation |
| `BoneLabel` | `"Body"` | highest muscle label, parsed by `BidsAnalysisLabels` like the analysis `Segmentation.Labels` (number, word from `bidsLabelRange`, or both; invalid → log line and the tractography step is skipped). Muscles = 1..n, bones = n+1..n+33 (Body 799 → bones 800–832; `"Legs"` 90 → 91–123, so the back muscles 91–96 count as bone, picture only). The example leg configs set `"Legs"`. Before 2026-11-16 the default was 100, which found no muscle in a `"Body"` segmentation, so harmonic denoise returned the tensor unchanged, and the range was +30 |
| `HarmonicDenoise` | False | |

### `analysis` block (per analysis entry)

| Key | Meaning |
| --- | --- |
| `Segmentation.Type` | seg name list (with key when nested) |
| `Segmentation.TypeSegmentation` | optional `{typeName: segNameList ..}` (for example `{"dwi": ["seg","auto","dwi","dti","s0"]}`). An `Analysis.Types` entry that contains `typeName` is measured in that segmentation instead of `Type`. Volume, cross-section, label columns and images always come from `Type`. The labels of `Type` are looked up in the other segmentation; a missing label gives zeros plus a level-3 log line, extra labels are ignored. A missing file or a different grid logs level 3 and writes `Check -> "error"` (subject skipped). Helpers `BidsImportSeg`, `BidsMaskSeg` (added 2026-11-05) |
| `Segmentation.Labels` | `[nMax, what]`, or a number or a word alone (`BidsAnalysisLabels`: a number alone means `"Body"`, a word alone takes `bidsLabelRange`: Body 799, Legs 90, Shoulder 30, Arm 12, a label file all labels). `what` = `"Body"` (S1 + T1 label files; muscles 101-748, bones 800+, so `[799, "Body"]`), `"Legs"`, `"Shoulder"`, `"Arm"` (older sets), or a path to a custom label file. `"Body"` and `"Shoulder"` were added 2026-10-29 |
| `Analysis.Types` | `[[ (key,) type, suf.., [params..]] ..]`. The last element is threaded (`Thread`) |
| `Analysis.TractBased` | subset analysed only inside the tract density mask (`dwi_dti_trk_dens`, unitized) |
| `Analysis.MaskErosion` | default True. **Must sit directly in `Analysis`; the documented `Analysis.Options.MaskErosion` is ignored** (Q4) |
| `Analysis.TractWeighting` | default False. True weights the TractBased statistics by the tract density (`BidsMaskStats`) |
| `Analysis.UseFilter` | `[range, typeList]` → extra `_F` columns with the seg masked by `Mask[filterMap, range]` |
| `Analysis.Class` | key entity of the analysis output files: `"Stacks"` → `stk`, otherwise `chunk`. The input files use the `Class` of their dataset (Q5) |
| `Images.Reference` | map used for slice positions and seg background |
| `Images.QuantImages` | `[[typeList, colorFunc?, range?, [min,max,label]?] ..]` |
| `Images.TractImages` | `..._trk_plot` (a `.wxf` scene written by Tractography) |

### Per-subject config overrides

Put `config.json` (or `<sub-x_ses-y>_config.json`) in a subject folder. Its content is a **patch on the `datasets`
section** (not a full config). `CheckConfig` finds it in the stage input folder, merges it, and **copies it to the
stage output folder**, so it propagates dicom → raw → derivatives → merged. The log then shows
`***** Using custom config *****`. `CheckConfigLabels[dir, subs]` shows per subject and session which Labels are
missing, including the custom patches. Analysis does not use custom configs. Only patch entries whose dataset key is
in the main `datasets` are merged, so a patch never adds a dataset (a reduced main config, e.g. Dixon only, simply
ignores the DTI/EPGT2 patches).

---

## 6. The stages in detail

### 6.1 BidsDcmToNii (L1104, L1126)

- Loops over **all directories** in dicomData, not `sub-` folders. `ResetLog[]` runs once per run.
- Output `rawData/sub-x/ses-y/raw`. **Skips if that folder is not empty.** To redo a subject, empty `raw`.
- `DcmToNii[{in, out}, MonitorCalc->False, UseVersion->conversion.Version, MergeEchos->conversion.MergeEchos]`. On Windows the naming is
  `%s_%t_%p` (series_time_protocol). `GetProtocolNames` hides files whose name contains the `_hhmmss.fff` time
  pattern.

### 6.2 MuscleBidsConvert → `MuscleBidsConvertI` (L1178)

`MuscleBidsConvertI` finds the files per Label and calls one worker per type: `BidsConvertDixon` (megre/tse, all
Dixon methods), `BidsConvertDwi` and `BidsConvertMese`. They take `{fol, parts}, {nameIn, stkName}, {files, json},
datType, infoExtra, del`.

For each Label (`nameIn`), it globs `*<label with spaces→_>*.json` in the `raw` folder (a repeated Label takes the files of its n-th series from `BidsSeriesFiles`, checked against the repeat count before the loop), imports all json files, and
selects files with `GetJSONPosition[json, {{key, value}..}, sortKey]` (case-insensitive, `WIP` stripped). If several
files match, `CheckPos` takes the **last** one and logs a warning. Output goes to the BIDS type folder with
`MergeJSON[{info, infoExtra}]`, where `infoExtra` holds the conversion software/version plus
`Volume/Stack/Repetition/OverLap...` and `FourthDimension`/`DataClass`. Used raw files are removed with
`DelFiles[..., del]` (nii, nii.gz, json, bval, bvec).

**Input vs stored output.** The *input* is the dcm2niix output in `raw`, which (as BIDS requires) is one 3D file per
echo and per image type. Everything below that says "per-echo files" or "single-echo files" describes this input. The
*stored output* in the type folders is always **one 4D NIfTI per image type with the echoes in the 4th dimension**
(`{z, t, y, x}` in the code): magnitude, phase, real and imaginary each in their own file (suffix none, `ph`, `real`,
`imag`), and the json gets the `EchoTime` list (seconds), `EchoNumber`, and `FourthDimension: "EchoTime"` (`"Diffusion"`
for dwi). Scanner-reconstructed Dixon maps (`wat`, `fat`, `inph`, `outph`) are stored one map per file. After
conversion the per-echo input files are deleted (`DeleteAfterConversion`). This matches the ORMIR-MIDS multi-echo
layout; see [BidsCompliance.md](BidsCompliance.md).

| Type | Method / condition | What it does | Output suffixes |
| --- | --- | --- | --- |
| megre, tse | `Dixon-P` + `Types` vector | one 4D nii, volume i → `Types[[i]]` | `Types` |
| | `Dixon-P` + `Types` matrix | separate files matched by last `_` token, only among files whose `ProtocolName` equals the label (the file glob `*label*` also catches e.g. `SRC-<label>`; fixed 2026-11-26). Current dcm2niix tags: `water`, `fat`, `inphase`, `outphase` (old builds: `e1`, `e1a`, `e2`, `e3`) | `Types[[All,1]]` |
| | `Dixon-S` | Siemens, `SeriesDescription == label_tag` | `Types[[All,1]]` |
| | `Dixon-B` | Philips single 4D (mag/real/imag/phase interleaved). Needs `EchoTime`. Special case when `ImageType` ends in `FFE` (B0-only) | `""`, `ph`, `real`, `imag` |
| | `Dixon-A` | **auto, any vendor** (Philips and Siemens, old and new dcm2niix). Every file with the exact `ProtocolName` gets a role from `DixonImageRole` (next to `BidsDcmConsistentQ`): first the scanner maps by the end of the `ImageType` without a trailing `MAGNITUDE` (`dixonMapTags`: `FAT FRAC`, `T2 STAR MAP`, `GOF`, `WATER`, `FAT`, `IN_PHASE`, `OUT_OF_PHASE`/`OPP_PHASE`), else, when there is no `DIXON` tag (an unknown map gets no role), the source type from the last tag (`MIXED`/`MAGNITUDE`, `PHASE`, `REAL`, `IMAGINARY`) or for Siemens from value 3 (`M`/`P`/`R`/`I`). Files without a role are logged as not used. A scanner map uses one file (the last if repeated). Source echoes are sorted by `EchoTime` (Siemens Eco0 and old dcm2niix have no `EchoNumber`), one series per echo time (the last; before 2026-11-27 repeat scans were stacked, e.g. 18 "echoes") and scaled by `DixonSourceScale`: Philips `1000/2047`, phase `π(x-2047)/2047`; Siemens magnitude as stored, phase `π x/4096` (**untested**, logged, see Q15). A series with both (classic 5.7 GRE Dixon after `-m n`) gets both | the maps found (`wat fat inph outph fatfr t2star gof`), and `"" ph real imag` |
| | `Dixon` | reads the per-echo input files per ImageType (Mixed/Phase/Real/Imaginary), writes one 4D file per ImageType. Philips R12+: `ORIGINAL` (GE-like reorder) vs `DERIVED` (motor/twitch data reorder with RotateRight). Older: Transpose | `""`, `ph`, `real`, `imag` |
| | other Method | **no default branch, silently nothing** | – |
| dwi | Class `Volumes` | several labels joined (`ConcatenateDiffusionData`) into one file named after the first label | Suffix |
| | other | Siemens → match `SeriesDescription`, else `ProtocolName` | Suffix (+ `.bval/.bvec`, `Offset` in json) |
| mese | `Process.EchoTime` present **and** dcm2niix that is not consistent (`BidsDcmConsistentQ`) | single 4D nii (`ImportNiiT2` unless json has EchoTime+EchoTrainLength or Siemens). TE = `EchoTime·(1..n)` | Suffix |
| | otherwise | reads the single-echo input files sorted by `EchoNumber` and writes one 4D file, cut to `AcquisitionNumber`/`EchoTrainLength`. consistent dcm2niix: plain `Transpose` for every release, with a sanity check; older dcm2niix and `SoftwareVersions >= 12`: the R12 reorder | Suffix |
| anat / other | – | "Unknown datatype for conversion" | – |

**Dixon-A advice.** For megre/tse with Method `Dixon`, `Dixon-B`, `Dixon-P` or `Dixon-S`, the convert step logs
"Dixon-A is advised" when the label's files come from a consistent dcm2niix (`BidsDcmConsistentQ`: own build or
20261029+). With those builds Dixon-A is the right method; the others are legacy methods for older dcm2niix output.

**mese and the dcm2niix version** (`bidsDcmOwn`, `bidsDcmConsistent`, `BidsDcmConsistentQ`, next to `MergeJSON`). The
layout of the per-echo files used to depend on the Philips release because older dcm2niix wrote release 12 data in
another order, so the mese conversion switched on `SoftwareVersions >= 12`. The dcm2niix builds shipped with
QMRITools (`dcm2niix-own.exe`, json stamp `v1.0.20260915`, and the official `dcm2niix-20261029.exe`, which contains
the change) write their output (the conversion's input) as one file per echo in the same layout for every release,
never as a 4D nii; the conversion stacks these into the stored 4D file. The conversion therefore
decides on the json `ConversionSoftwareVersion` (build date, `"v1.0.20260915"` -> 20260915; a missing or unparsable
key counts as 0 = older). Consistent means the date is `bidsDcmOwn` (20260915) or at least `bidsDcmConsistent`
(20261029, so every later build too): official builds in between do not have the change. Checked: the official
20261029 build gives voxel data and header identical to the own build on the ses-006 dicoms (its json only differs in
the stamp and an extra `NumberOfKSpaceTrajectories`). Consistent data always takes the plain `Transpose`
path, older data keeps exactly the old paths (4D mode when `Process.EchoTime` is given, R12 reorder). There is no
new `Process.Method`. For consistent data a sanity check (file count equals `EchoTrainLength`, equal dimensions,
increasing `EchoTime`) skips the stack with a log line and keeps the source files instead of failing. Tested on
7_motion_long ses-005 (Philips 5.7.1) and ses-006 (12.3.0): both give the same layout and a clean echo decay, ses-005
is byte-identical to the file the old code made; Bochum Siemens (dcm2niix 2024) and Philips 5.6.1 (dcm2niix 2017)
data stay on the old paths. The legacy `Dixon` method still has its own R12 branch (use `Dixon-A` with the new
dcm2niix).

On non-Windows systems files are written uncompressed and `CompressNiiFiles` runs at the end (`compress` flag, L208).
This applies to every stage.

**Scanner geometry (from 5.6.0).** Convert is the only step that can capture the scanner position, because `DelFiles`
can delete the dcm2niix files. It reads it from the dcm2niix header with `BidsAffine[files]` (next to `DelFiles`): the
common affine of the source files via `BidsFileGeometry` (`NiiFileGeometry` of NiftiTools, header only; a header
that can not be read is logged by file name), or `None` when a file has no geometry
or the files disagree by more than 0.01 mm (one log line each, per call). The output gets `NiiOffset -> aff`, and the json gets a
readable `"Geometry"` block (`BidsGeometry`, from `GeometryInfo`). Geometry is written only where the output grid is the
grid of the source files: Dixon-P, Dixon-S, Dixon-A, `Dixon` before release 12, dwi (also `Volumes`) and mese with one
file per echo (consistent dcm2niix or before release 12). The paths that reshuffle slices (Dixon-B, the R12 reorders,
old 4D mese) keep the default header. `aff` is reset to `None` for every label. The nii header is the only source of
truth: no step reads positions from the json. Data from older versions (default header) gives `None` everywhere and
today's output.

### 6.3 MuscleBidsProcess → `MuscleBidsProcessI` (L1817)

`MuscleBidsProcessI` finds the sets and calls one worker per set and type, each with its own `Block` locals:
`BidsProcessDixon` (megre/tse), `BidsProcessDwiPrep` then `BidsProcessDti` (dwi, the prep returns whether it ran)
and `BidsProcessMese`. They take `set, {fol, folOut}, datType, verCheck, {keys, procInfo, mcomp}`.

Input files are `*<StringStrip[label]>*.json` in the `InFolder`. **Sets** are the distinct `PartitionBidsName` results.
For megre/tse they are reduced to the first suffix, so all `_dix_*` files of one stack form one set.
`outFile = GenerateBidsFileName[derivedRoot, set]`, and outputs are written as `outFile_<name>.nii` + `.json`.

**Export-by-name idiom:** `ExportNii[ToExpression[con<>#], vox, outFile<>"_"<>#<>".nii"] & /@ outTypes`, where
`con = Context[con]` is the Block's private context. The **local variable name is the output suffix**. To add an
output: declare the variable in the `Block` list, give it exactly the suffix name, and append that name to `outTypes`.

| Type | Method | Check file | Outputs |
| --- | --- | --- | --- |
| megre/tse | branch 1: `Dixon-S`, `Dixon-P`, `Dixon-A` (recon files present). Dixon-A without `Types` takes the maps that exist from `dixonMapRoles` and does not log the others as missing | `outFile` "done" | the found `Types`, plus `r2star` (if t2star), `watfr`/`fatfr` (from fatfr file or `DixonToPercent`). Scanner map units for all vendors as Siemens stores them (1 = 0.1 %, 1 = 0.1 ms): `fatfr` and `gof` /1000 (fraction), `t2star` /10000 (s). No Philips scanner FF/T2\* maps seen yet; if they come, check their units |
| | branch 2: `Dixon`, `Dixon-B`, `Dixon-A` (real/imag or mag/ph files present). When branch 1 also found recon files, its maps are kept (`recOut`, copied before branch 2 overwrites the variables) and exported after a successful fit as `<type>scan` with their own json (`DixonSource: ScannerRecon`), listed in the check file `Outputs` | same | `real imag mag ph b0i t2stari b0 t2star r2star inph outph wat fat watfr fatfr itt res snr sig`, plus for Dixon/Dixon-A: `phbp phi phbpt phii phbpi t2prime r2prime` (with 4 echoes Dixon-A does not fit the bipolar time term, no `phbpt`; with ≤ 3 echoes no bipolar phases, no `phbp`/`phbpt`; both logged; all phases diverged in some voxels, DixonTools.md §4b) (Dixon-A fits with `DixonFixT2 -> True`: `r2prime` is the fit, `r2star` = R2' + FF-weighted intrinsic R2, DixonTools.md Q20) (and `dbond` if >6 echoes, CallDB fat model; with `DixonFixBonds` also `dbondw`, with `DixonPhaseCorrection` also `phcal`) |
| dwi | *prep* (always, even without Method) | `outFile_prep` "done" | `raw den reg filt sig snr0 snr` (`reg`/`filt` with bval/bvec) |
| | `DTI` (reruns when prep ran this call) | `outFile` "done" | `data tens res out s0 l1 l2 l3 md fa rd` + IVIM `mean adci fri s0i` + `field` (grad corr) + `fasc fascm norm` |
| mese | `EPGT2` | `outFile` "done" | `data t2w t2f b1 wat fat fatfr res` |
| | `Exp` | same | `data t2 s0` |

**Scanner geometry.** Every Process output is on the grid of its input, so each export passes on the position read
from the input header with `BidsAffine` (`dixAff`, reset per set; `recAff` for the `*scan` maps; `diffAff` for prep
from the raw file and for DTI from the `filt` file; `t2Aff`). The json `"Geometry"` block comes along with the source
json. Merge writes the merged position and one merged `"Geometry"` block (§6.4). Segment (network branch) and Tractography also inherit
the block via `SourceJSON`; that is only right while their output stays on the source grid. Only the Segment
registration branch writes its own (`BidsGeometry`). No code reads the block; it is for readers of the json.

**Output json = source json + what was run.** Every output json is `MergeJSON[{json, procInfo, setting}]`. That is
the source json, then `procInfo` (built once per call: the config `Process` block resolved against `defaultConfig`, so
defaults are listed too, as `"ProcessSettings"`, plus `"ProcessVersion"` = `QMRITools`$InstalledVersion`), then the
method's own settings:

- Dixon: `"DixonSource"` (`ScannerRecon` or `QMRITools`), plus for the fit `"Denoise"`, `"DixonPhaseEchos"`,
  `"DixonPhaseSettings"` (`DixonPhase` options: field strength and `DixonGraphCut`, Dixon-A only), `"DixonSettings"`,
  `"DixonT2Star"` (Dixon/Dixon-A: the first echo of the initial T2*, the fixed `R2Water`/`R2Fat` in 1/s and the
  definition `R2* = R2' + (1 - FF) R2Water + FF R2Fat`) and `"DixonPrecessionCheck"` (`{Ratio, Result}` of
  `DixonPrecessionCheck`, also in the log).
- EPGT2: `"Denoise"`, `"SliceProfile"` (slice range and samples, field strength of the fat shift, or fixed angles),
  `"EPGSettings"`, `"EPGCalibration"`. Exp: `"Denoise"`, `"T2FitSettings"`.
- dwi prep (`settingPre`): `"FlipPermute"`, `"RicianCorrection"`, `"Denoise"` (`denOpts`), `"Registration"` (function
  and `regOpts`), `"AnisotropicFilter"`, the registration config keys. dwi DTI (`settingPro`): `"GradientCorrection"`,
  `"IVIMCorrection"` + `"IVIMSettings"` (`ivimOpts` and the data-derived `init`), `"TensorSettings"` (`tensOpts`),
  `"FasciculationDetection"` + `"FasciculationBvalue"` + `"FasciculationSettings"` (`fascOpts`, cluster size).
- Merge (`MuscleBidsMergeI`): `"MergeVersion"`, `"Merge Target"`, `"Merge Moving"`, overlap, padding, motion,
  reverse, split, method and, when registered, `"Merge Registration"` (`regTar`, `regMov`).

Hard-coded fit options are kept in one options list (`denOpts`, `dixOpts`, `epgOpts`, `regOpts`, `ivimOpts`,
`tensOpts`, `fascOpts`, `regTar`, `regMov`), which is used both for the call
and, via `OptionsToJSON`, for the json, so the two cannot drift apart. Add a new fit option to that list, not to the
call. `JSONSafe` (used by `OptionsToJSON` and `procInfo`) turns values json cannot hold (`Automatic`, `Missing`, other
symbols) into strings; without it the whole export fails.

**Segmentation json** (`MuscleBidsSegmentI`): every segmentation gets a json next to it. It holds `procInfo` (config
`Segment` block with defaults as `"SegmentSettings"`, plus `"ProcessVersion"`), plus:

- automatic (CNN): the source json of the segmented image, `"SegmentationSource"` (file name), `"SegmentData"` (the
  `segOpts` used) and `"SegmentationNetworks"`. The networks come from `SegmentationInfo[what, dim]` in
  SegmentationTools: group, locations, split, classify, the classifier and per location the network asset with its
  file name (the file name carries the network version).
- `"MuscleMap"`: the source json, `"SegmentationSource"`, `"RunMuscleMap"` (device and the conda environment path
  that was used, also when found automatically) and, merged at the top level, the keys of the json MuscleMap writes
  itself with a `MuscleMap` prefix in CamelCase (`MuscleMapRegion`, `MuscleMapModel`, `MuscleMapModelVersion`,
  `MuscleMapDevice`, `MuscleMapInferer`, …), without `input_image`/`output_image` (temporary names).
- `"Registration"`: the target, moving and segmentation file names and the registration options (`regOpts`).

`"SegmentationMethod"` holds the method name in all three.

**Tractography json** (`MuscleBidsTractographyI`): every `.nii` and `.trk` output gets a json with the same base name. It
holds `procInfo` (config `Tractography` block with defaults as `"TractographySettings"`, plus `"ProcessVersion"`), plus per stage:

- tracking (`.trk`): the source json of the tensor, `"TractSource"`, `"StopFiles"`/`"StopValues"` and `"Tractography"`
  (`trackOpts` plus flips and permutations).
- harmonic denoise (`_con`, `_amp`, `_tensH`, `_har.trk`): `"SegmentationSource"`, `"HarmonicDenoise"` (`harmOpts`),
  `"StopMask"` and the tracking options.
- tract segmentation (`_dens`, `_leng`, `_ang`, `_seed`, `_curv`, `_seg.trk`): the source json of the segmentation,
  `"TractSource"`, `"SegmentationSource"`, `"BoneLabel"` and `"SegmentTracts"` (`tsegOpts`).

`SourceJSON[file]` reads the json that belongs to a data file (empty if there is none).

The Dixon branches are **gated `If`s, not a `Switch`**. `Dixon-A` runs both. Branch 2 overwrites branch 1's values
when raw data exists, and each branch's "files not found" guard makes it a no-op when its data is absent. This design
is intentional (see CodeStyle.md, "avoid duplication"). Export and the check file run once after both branches.
Branch 2 also skips the fit (logs `!!!!! Dimensions echos not match !!!!!`) when the JSON `EchoTime` count differs
from the number of volumes, so branch 1 output and the remaining sets are still processed.

DTI prep pipeline: `SortDiffusionData` → `FlipGradientOrientation` → `Mask` → `PCADeNoise` (with `RicianCorrection`) → `SNRCalc` →
register (2D `RegisterCardiacData` / 3D `RegisterDiffusionData(Split)`) → `P2SDenoise` (`filt`).
DTI pipeline: `filt` → mask → optional gradient-nonlinearity correction (`MakeGradientDerivatives`) → optional IVIM
correction → `TensorCalc[iWLLS, RobustFit]` → `ParameterCalc` → optional fasciculation analysis (`FindActivations` +
`SelectActivations`, see [FasciculationTools.md](FasciculationTools.md); `fasc` maps made with 4.5.3-5.3 change on a
rerun with 5.4).

### 6.4 MuscleBidsMerge → `MuscleBidsMergeI` (L2523)

1. Names: `outFile` (merged base), `tarFile` (merged target), `tarStack` (per-stack derived target files), `movStack`,
   `processStacks` (per Process type, per stack). A missing file → log + `Return[]`. Then a "done" `CheckFile` → skip.
2. Settings: `Overlap` gives `{overT, overM}` (target-space and native overlap). `MatchQ[overT, 0|{0..}]` → `pad=0`, `motion=False`.
   Registration method by `InFolder`: `dix` → rigid, `quant` → rigid+affine, else (dwi) → rigid+affine+bspline.
3. Target: if a merged `tarFile` exists and the target is a different dataset → import and `SplitSets` back into
   stacks. Otherwise import `tarStack` and `JoinSets` (motion correct, normalise; one target stack is used as is), then
   `SplitSets` into the moving stacks (one moving stack gets the whole target). When the split does not cover the
   target exactly, the last stack gets the remaining slices and the log gets a WARNING line; only a split that is
   impossible (`$Failed`) logs SKIPPING, writes `Check -> "error"` and stops.
4. Moving: import all process types per stack. Multi-dim types (`tens data filt fasc reg`) are flattened to 3D volumes
   (`lengthMD` remembers the 4th dimension).
5. Registration, per stack, **unless `!motion && sameData`**. `sameData` means the target is a contrast of this
   dataset: the `tarStack` names equal the `movStack` names apart from the contrast (Dixon `outph` with `Moving` `wat`,
   or the same contrast). Register the `Moving` contrast to the target stack. Transform the scalar types into
   target space and the `native` types (`tens`, `fasc`) into the target rescaled to native voxel size. The first stack
   (last one when `Reverse`) is not registered when sameData. `SplitRegistration` decides which stacks use the
   non-split functions: True → the top stack, an integer n → the top n stacks, False → all stacks (top = the superior
   end with a scanner position, else last with `Reverse`, else first). The stack that is not registered stays the
   `JoinSets` motion reference (last with `Reverse`), also when that is the inferior end.
6. `JoinSets` per type (`overM` for native types). `nonQuant` types (`inph outph wat fat s0 mean`) are `Ramp`ed and
   normalised. The multi-dim types are unflattened again.
7. Export `outFile_<type>.nii` + json (source json + `Merge *` settings) and write the check file.

**Scanner position (from 5.6.0).** After the config is read, `BidsStackOrder[movStack]` (and `[tarStack]` when the
target is another dataset that is not merged yet) reads the stack positions (`NiiFileGeometry`, header only). It returns
the order along the slice direction, the overlap per pair in slices (from the overlapping extent in mm over the slice
step of most stacks, rounded, with a warning when more than 0.1 slice off), the slice counts (`Slices`, and
`SlicesRescaled` at the common step), the affine of the lowest stack and a table. Stacks without a position give `<|"NoPosition" -> labels|>`,
and the log line `Stacks from the config` names them. A gap, or a stack inside another, is an error: the
log says so, writes `Check -> "error"` and skips the dataset (it reruns next time). Target pieces outside the
moving stacks are handled the same way. When all stacks have a position, **the data wins
over the config**. When only the moving or only the target data has a position, the config is used without a header
position and the log asks to convert all data the same way:
- the stacks (`movStack`, `tarStack`, `processStacks`) are reordered by position;
- `overT`/`overM` become the per-pair overlaps and `reverse = True`. `JoinSets` gets `ReverseSets -> True`, so the lowest
  stack is at index 1, and `SplitSets` gets the slice counts per stack;
- the log shows the stacks and overlaps used, a `!!!` line when the config (Label order + `Reverse`, `Overlap`) means
  something else, and one line per `BidsStackOrder` warning (orientation, in-plane shift);
- **stacks with another voxel size** (BM-4, 2026-12-03): the target stacks (when the target is built from stacks) and the
  moving stacks are rescaled at import to the voxel size of most stacks (`BidsCommonVox`, the first stack in order when
  tied; `BidsRescaleStacks`), with one log line per side naming the stacks. A rescaled lowest target stack also rescales
  the target affine (`GeometryRescale`). Before, an odd stack was joined in its own spacing (stretched in z, wrong
  seam);
- the merged header gets the affine of the lowest stack. Native types (`tens`, `fasc`) get it rescaled to their voxel
  size (`GeometryRescale`). A target loaded from a merged file of another dataset gives `BidsAffine[tarFile]`;
  `Padding > 0` gives the default header;
- the merged json: `"Merge Source"` (`Geometry`/`Config`), `"MergeStacks"` (table in merged order), `"Merge Config"`
  (the config values, only when they differ), `"Merge Overlap"`/`"Merge Reverse"` with the values used, and one
  `"Geometry"` block instead of the per-stack list.

**Target by scanner z.** When the target is another dataset (not `sameData`), the moving stacks have
positions and the target has a header (`affT`, so not with `Padding > 0`), the target is not split per target stack:

- the full target is the merged `tarFile`, or the target dataset's own stacks joined with their own positions. The
  number of target stacks may differ from `nStack` (TUD: 7 DTI on 6 Dixon);
- the full target is also rescaled once to the native voxel size. Its header is `GeometryRescale` with the voxel size of
  the resized grid, because `RescaleData` rounds the slice count; for non-whole ratios it stays up to ~0.1 slice off;
- `BidsTargetPieces` gives per moving stack the target slices at its scanner z on both grids (only z, the in-plane
  FOV stays whole). A stack partly outside the target is cut with a warning; fully outside or out of order is an error
  that skips the dataset;
- registration is unchanged, on those pieces. `BidsJoinPieces` joins the pieces with the overlaps from their ranges
  and places them on the full target grid, zero outside the moving coverage and in gaps;
- the json gets `"Merge Pieces"` (stack, target and native slices). Dixon wat→outph gives exactly the 3a pieces.

Without positions (old data) the config path runs as before. Segment and Tractography outputs get the header of the
file they were made on (`BidsAffine`).

### 6.5 MuscleBidsSegment → `MuscleBidsSegmentI` (L2865)

- Loops over `BidsSegMethods` (one method or a list). Each method has tag `BidsSegTag` and its own check file
  `..._[key]_seg_<tag>_<Type>`, **one per dataset and method, not per target**. `BidsCheckFiles` lists the same files.
- Network methods (`Automatic`, `MuscleMap`): for each target, `BidsSegmentRun[method, {data, vox}, datType]` gives
  `{seg, json info}` → `seg/…_[key]_seg_<tag>_<target...>.nii`. Automatic calls
  `SegmentData[{data, vox}, Location, SegmentationDimension, TargetDevice]`, MuscleMap calls
  `RunMuscleMap[{data, vox}, TargetDevice, MuscleMapPythonEnvironment]` (labels converted to `MuscleLabels`). A
  missing input, a failed run, or a segmentation that is not numeric (a MuscleMap label without a QMRITools name stays
  a string) is logged, skipped and sets the check status to `"error"`, so the dataset reruns next time. A new
  segmentation method is one `BidsSegmentRun` definition plus a `bidsSegTags` entry.
- `Method "Registration"`: one `RegisterDataTransform` of `Moving` to `Target`, applied to `Segmentation` →
  `seg_reg_…`. Missing files log and give `"error"`. Before 5.5 its check file was `seg_auto_<Type>`, so existing
  Registration data reruns once.
- Manual segmentations follow the pattern `seg_man_…` in the `seg` folder. Analysis and Tractography use whatever the
  config names.

### 6.6 MuscleBidsTractography → `MuscleBidsTractographyI` (L3014)

The check file holds a **state machine** on `outFile = ..._<target minus last>_trk`:

```text
(none) --FiberTractography--> "track" --SegmentTracts+maps--> "seg" --> "done"
```

- `BidsTractographyMethod` controls the steps: `"Full"` runs both, `"Tractography"` only tracking, `"Segmentation"`
  only segmenting (needs an existing `.trk`).
- Tracking writes `_trk.trk`. With `HarmonicDenoise` (needs the segmentation) it also writes
  `_trk_con/amp/tensH.nii.gz` and `_trk_har.trk`, and the segmentation step then uses the `_har` tracts.
- Segmenting writes `_trk_seg.trk`, the maps `_trk_{dens,leng,ang,seed,curv}.nii.gz`, and the plot scene
  `_trk_plot.wxf`, which Analysis `TractImages` imports.

### 6.7 MuscleBidsAnalysis → `MuscleBidsAnalysisI` (L3294)

This step runs per analysis entry: `"Default"` (flat) or each nested key.

- **xlsx part** (check `…_xls`): segmentation → `SelectSegmentations[1..n]` → volume and cross-section → label names
  from `GetAssetLocation["MuscleLegLabels"]` and similar → per `Analysis.Types` file: `GetMaskData` with the median+IQR
  (mean+SD for `trk_seed`/`trk_dens`), via `BidsMaskStats`. Scaling: `fatfr`×100 (dix, t2), `dix t2star`/`dix t2prime`×1000.
  `trk` maps get `Ramp` first: length, angle and curvature are −1 where there are no tracts, and this way they are
  dropped like the zeros of all other maps. TractBased types use `seg ∩ Unitize[dens]`, and with `UseFilter` the
  filtered mask ∩ `Unitize[dens]` (before 2026-11-14 the `_F` columns of TractBased types ignored the filter).
  `TractWeighting` True weights the TractBased statistics by the density (`WeightedData`; its median/IQR quantile and
  the SD over n differ slightly from the unweighted statistics, even with equal weights). `MaskErosion` → `DilateMask[seg,-1]`. Output `analysis/sub/ses/<sub_ses[_chunk-KEY]>.xlsx`
  + `.wxf` + `.json`. The json holds `"AnalysisVersion"`, date, the `Analysis` config with defaults, the segmentation
  (file, labels, erosion, `TypeSegmentation` files), filter and tract mask, per data type the file, segmentation,
  statistic, scale, tract mask and weighting and the `ProcessVersion`/`MergeVersion` of its source json, and the missing data
  types. The `_xls` check file is only made when all three exports return a file name; otherwise the log says
  "Export failed, no check file made", so a rerun tries again. A label with an empty mask (not in the segmentation,
  or removed by erosion or tract weighting) gives zeros for that label: `FindCrop` returns the full range for an
  empty array, so `AutoCropData`, `CropToMask` and `MaskSegmentation` return an empty mask and `GetMaskData` zeros.
  Before this, `FindCrop` returned `$Failed`, the `ApplyCrop` stayed unevaluated, `Transpose` failed, and the xlsx
  export ran out of Java memory.
- **TypeSegmentation**: the segmentations named there are imported once (`BidsImportSeg`), selected for the labels of the
  default `musNr`, eroded and tract-masked like the default (`BidsMaskSeg`), and picked per `Types` entry by
  `MemberQ[datType, key]`. The `UseFilter` masks use the matching segmentation as well. A finished `_xls` check file
  skips the step, so a changed config needs the `_xls` check file deleted.
- **Controlled failures** (log at level 3, `Check -> "error"` in the `_xls` check file, the subject is skipped and the
  step goes on; the check file is not `done`, so a rerun after fixing the config tries again): `Segmentation.Labels`
  is not a number, a word or both (`BidsAnalysisLabels` gives `$Failed`), or `SelectSegmentations[seg, Range[n]]` finds no label (a Legs `[90, "Legs"]` setting on a
  Body segmentation with labels 101-910, or the other way round). The log names the labels the segmentation has. The
  image part is skipped as well. A missing `dens` file for `TractBased` types is not caught yet (`ImportNii` gives
  `$Failed`, `ApplyCrop::dim` follows).
- **image part** (check `…_img`): `BidsOutputImages` = `All | Quantitative | Segmentation | Tractography | None`.
  Slice positions come from `Images.Reference`. Output: 2D quant jpgs with optional `LegendImage`, seg 2D / 3D
  (`_vol`) / `_grid` jpgs, tract 3D jpg.
- After all subjects: `All_<DateName>.xlsx/.wxf` joins every per-subject `.wxf` whose name does not start with `All`.

---

## 7. Idempotency: check files and VersionCheck

- `MakeCheckFile[base, rules]` writes `base_check.json` with `Check`, the rules, `ProcessingSoftware`, `Version`
  (`$InstalledVersion`) and `Date`. It lives in LoggingTools.wl.
- `CheckFile[base, status, verCheck]` is True when the file exists, `Check === status`, and (if `verCheck`) the
  stored version is not older than the installed one.
- **To force a redo, delete the relevant `*_check.json`** (`ManageCheckFiles[dir]` lists and deletes them), or run with `VersionCheck->True` after a version bump. The
  exceptions are DcmToNii (empty the `raw` folder) and Convert (it has no check file: it reruns while raw files exist,
  and `DeleteAfterConversion` removes them).

| Stage | Check file base | Status |
| --- | --- | --- |
| Process | `derived/.../<set>` and `<set>_prep` (dwi) | `done` |
| Merge | merged `outFile` | `done` |
| Segment | `seg/..._seg_<tag>_<Type>`, one per method | `done` / `error` |
| Tractography | `..._trk` | `track` → `seg` → `done` |
| Analysis | `analysis/.../<name>_xls`, `_img` | `done` |

**Outdated inputs (5.4).** The order of the `Date` fields in the check files decides whether a result is still in date.
Version plays no part in this. The helpers are in the `BidsCheckInputs` cell (Bids Support Functions):

- Each step knows its direct input checks:
  - Merge: the derived stack checks, `BidsStackChecks[outFile, derivedFolder]`.
  - Segment: the merged check of each `Segment.Target`, `BidsCheckBase` of the target file.
  - Tractography: the merged tensor check plus the seg check.
  - Analysis: every `*_check.json` under the merged session folder.
- `BidsDoneQ[base, status, ver, inputs]` is `CheckFile` and "no input check newer than this one". A step whose own
  result is older than one of its inputs is redone, which gives make-like reruns: rerun merge, and the next tracto run
  redoes that subject.
- `BidsInputsUsable[base, inputs, datType]` runs before the done test. When an input check is older than *its own* inputs,
  the step logs "input is outdated", writes `Check -> "error"`, and skips the subject. Example: processing was redone
  but merge crashed or was skipped, so seg and tracto must not run on the old merged data. The analysis calls it with
  a 4th argument `False` (not strict): it only logs a warning and goes on, because it reads the finished results. Example:
  a segmentation rerun makes every tract "outdated", but the tracts are still valid for the analysis.
- Option `BidsDateCheck` (default True) on `MuscleBidsMerge`, `Segment`, `Tractography`, `Analysis` and their GUI rows.
  `BidsFolderLoop` blocks the private flag `bidsDateCheck` with it, and `BidsCheckOutdatedQ` returns False when it is
  off: no redo on newer inputs and no skip on outdated inputs, only status and version count (pre-5.4 behaviour).
  The flag is dynamic scope: a worker called directly (outside `BidsFolderLoop`, e.g. from a script) sees the global
  default True.
  The `"Inputs"` key is still written, so turning it back on later works.
- An input's own inputs are the `"Inputs"` key (`<|check base -> Date|>`, written by `BidsCheckInputs` into every merge,
  seg, tracto and analysis check). Both `BidsCheckInputs` and `BidsCheckDate` read the date through
  `BidsCheckDateString` (guarded): a check file that can not be read gives `null` in `"Inputs"` and no date, so the
  check file is still written. For an old merged check without `"Inputs"` they are the derived stack checks.
  This fallback is found through `bidsDerivedFolder`, which only the `MuscleBidsSegment`/`Tractography`/`Analysis`
  `[dir, config]` wrappers set (`Block`). With direct low-level calls, old checks are trusted.
- Missing checks or unreadable dates count as "no date": they never block and never force a redo.

---

## 8. Debugging

- `QMRITools`$Debug = "Bids"` (or a list like `{"Bids", "Unet"}`, or `All`) makes every `debugBids[...]` print (paths, dimensions, positions).
- The log is written continuously: `AddToLog` exports the whole `$Log` on every call. `ShowLog[]` opens a live
  window. Levels 0–5 are indentation, and `True` adds a timestamp.
- `Echo[DateString[], folIn <> " - " <> Key]` prints once per input folder per dataset.
- Helpers: `ViewConfig[dir]`, `GetProtocolNames[dir, sub]`, and `MuscleBidsConfig[dir]`, a TabView of the config tools (Full config = `ViewConfig` in `BidsFullConfigView` with a Reload button, loaded also in a lazy view, Custom config = `CheckCustomConfigs`, Config labels, Protocol names),
  and `MuscleBidsCheck[dir]`, a TabView of the processing checks (Convert output, Check files, Report). `ViewProtocolNames`, `CheckConfigLabels` and `CheckBidsOutput` share `BidsCheckView`: a MenuView per
  `sub-x_ses-y` (from `BidsSubjectList`, same names and order as `ManageCheckFiles`), bad rows with a light red background, the number
  of problems in red in the menu entry, a Reload button with the scan time and an "only problems" checkbox. The
  selected subject is kept when filtering or reloading. Rows come from `BidsCheckRows[{fol, parts, datDis}, what]`
  (one `Switch` on `what`: Protocol, Labels, Convert) as `{cells, bad}`. In Convert a json with 0 bytes (a conversion that
  crashed while writing) is bad and shows "json empty" in the Present column, next to "missing" for a missing nii. `BidsSubjectList` joins `dir` (no `SetDirectory` needed) and falls back to the default folders and no
  datasets when the config is missing or invalid. "Only problems" starts checked for Config labels and Convert output,
  not for Protocol names. Every table (these views and `ManageCheckFiles`) is built by `BidsTable[rows, head]` with rows
  `{cells, bad}`, which sets the styling (grey header, alternating row shading with explicit colours, light red row background for bad rows (missing, unreadable and `error` in Check files), the words missing/unreadable/error in bold red, row dividers, fixed row
  height so checkbox rows match, `LightDarkV` colours) and scrolls (Pane, about 15 rows high) when there are more than
  15 rows; change the look there.
  `ManageCheckFiles` shows the check file name without its `sub-x_ses-y_` prefix, the Subject column has it.
- Scanning: `BidsJsonFiles[folder, labels]` is the `*-<StringStrip[label]>_*.json` glob used by the Convert view,
  `BidsCheckFiles` and `MuscleBidsProcessI`. The `-…_` delimiters make the label a whole name entity; before
  5.6 it was `*<label>*`, so label `DIXON-4` also picked up `vol-DIXON4b` as an extra stack. `MuscleBidsConvertI` keeps its own glob (spaces become `_`, no strip).
  `BidsProtocolNames[folder]` caches `GetProtocolNames` in `$BidsScan`, so Protocol names and Config labels read
  the raw json once. The cache has no expiry: a new Protocol names scan (`BidsCheckRows[.., "Protocol"]`) and every Reload clear it, so `MuscleBidsCheck` shares it between its tabs, while a stand-alone `CheckConfigLabels` after a change in the raw data shows the old names until Reload.
  Measured on a 29 subject study: Protocol names 9.5 s to 0.7 s, Config labels 9.7 s to 0.06 s, Convert output and
  Check files about 2 s (about 65 ms per subject, 1 ms per glob, no single hotspot).
- `ImportJSON` uses ``Developer`ReadRawJSONFile`` (about 30 times faster than `Import[.., "RawJSON"]`, same result) and
  falls back to `Import` when its result is not an association or list (unreadable file). The function is undocumented;
  if a Wolfram version drops it the call stays unevaluated, which also is not an association or list, so the fallback
  covers that case too.
- The views (`BidsCheckView`, `BidsCheckFilesView`, `MuscleBidsGUI`) expand a relative `dir` first, so a later `SetDirectory` cannot break Reload or Run. When no subjects are found and the config is missing or invalid (`BidsConfigQ`) the view says so; the GUI Config tab shows a text instead of `ViewConfig` in that case. `steps`, `optVals` and `msgFile` of the GUI are constants in the `With`, not `DynamicModule` variables.
- `ManageCheckFiles` reads the status of every check file during the scan (`BidsCheckStatus`: base -> `None` missing,
  `$Failed` unreadable, else the json), so the `Dynamic` only draws; Reload rescans both, Delete updates the stored
  statuses. Rows with missing, unreadable or `error` status are bad (red row).
- Scan first, then draw: `BidsCheckView` and `BidsCheckFilesView` (the view behind `ManageCheckFiles`) scan in a `With`
  before the `DynamicModule` is made (`BidsScanChecks` returns the expected files and their statuses), so the data is
  loaded while the cell evaluates (the cell is busy, about 2 s per view) and the view only draws it. The variable list
  of the `DynamicModule` has bare names only and the body assigns the scan result and the state (CodeStyle.md §1).
  Do not scan inside a `Dynamic` or `Initialization`: the 5 s Dynamic limit gives `$Aborted`, and a long
  `Initialization` gives "Unresolved Dynamic Content" and the "Disable Dynamic Evaluation" dialog. Reload rescans
  (queued button) per view.
- Subject selection in the GUI: the Run, Config and Check tabs show the same selector (`all`, `sel`). Config and Check get
  `ProcessSubjects -> Dynamic[If[all, All, sel]]`; `FilterBidsSubjects` resolves a `Dynamic` with `Setting` when a scan
  runs, so Reload (and a report export) scans the subjects selected at that moment. With an empty selection Reload and
  export do not scan but show "Select subjects or tick All subjects", the same text as Run. The GUI variables are
  named `allSubs` and `selSubs` on purpose: a view's own `DynamicModule` variable with the same name (`sel` in
  `BidsCheckFilesView`) becomes the same `sel$$` in the boxes and captures the reference, so Reload saw the empty
  check-file selection.
- Lazy views in the GUI: `MuscleBidsGUI` builds its Config and Check tabs inside `Block[{$BidsLazy = True}, ..]`, so the
  views skip the scan in their `With` (scan result `None`, time "not scanned yet") and the GUI opens at once (about
  0.05 s instead of the sum of six scans, 6 s on a 166 subject study, much more on large ones). A lazy view says "Not
  scanned yet, press Reload", and the first scan is that queued Reload button: there is no automatic scan when a tab
  is first shown, because that would run inside a `Dynamic` (see above). The stand-alone functions (`MuscleBidsConfig`,
  `MuscleBidsCheck`, `CheckBidsOutput`, `ManageCheckFiles`, ...) keep `$BidsLazy = False` and scan when called. The
  GUI Check tab does not rescan by itself after a step ran: press Refresh status (below) or Reload.
- Refresh status (`BidsCheckFilesView`): rebuilding the expected check files (`BidsCheckFiles`, name building from
  the config and a glob per dataset) is the larger part of a scan, reading the status files (`BidsCheckStatus`) the
  smaller. After a step has run only the statuses change, so **Refresh status** re-reads the known files (0.3 s against
  1.9 s on a 166 subject study) and **Reload** also rebuilds the expected list (new subjects or datasets). Both use
  the shared `scan`/`stat` state and the `upd` counter.
- Parallelizing the scan was measured and rejected: reading 2485 check files took 0.5 s serial and 0.49 to 0.57 s with
  8 subkernels (3.6 s to launch them), and the name building would need the package in every subkernel. The reads are
  limited by the file system, not the kernel. Measure again if a study lives on a network drive.
- `BidsConvertMese`: when no json has exactly the protocol name (the glob matches by substring), it logs
  and skips; before it crashed on `Last[{}]` in `CheckPos`.
- `ViewProtocolNames[dir]`: series number and protocol name per session, duplicates bad (Duplicate column "yes"). Needs only the folders from
  the config, so it works while the config is being written.
- `CheckConfigLabels[dir, subs]`: per dataset Label, present among the protocol names (exact match, custom config
  included); missing is bad. Subjects come from rawData (not dicomData as before), so it runs after `BidsDcmToNii`.
  `GetProtocolNames` skips jsons without a string ProtocolName. Datasets without a Label give no rows in any view.
- `CheckBidsOutput[dir, "Convert"]`: per subject and Label, are the converted json and nii files in the BIDS type folder.
  It uses the same `*<StringStrip[label]>*.json` glob that Process uses to find its input. It checks that a Label was
  converted, not that every contrast is complete. A Volumes dataset is checked by its first Label only, because the
  converter joins all its Labels into one file named after the first. Only `"Convert"` is accepted so far (the
  pattern is the literal); a later step is a new case in the `Switch` of `BidsCheckRows[{fol, parts, datDis}, what]` plus widening
  that pattern.
- `ManageCheckFiles[dir]`: TabView per step, tabs on the left like `ViewConfig` (Process, Merge, Segment, Tractography, Analysis; the data type subtabs also on the left) of the **expected** check
  files with their status; existing ones can be selected and deleted per tab to force a rerun. Each step has a subtab
  per data type (`Type`); Analysis has `xls` and `img` subtabs (`<key> xls` when there are several analysis keys, so
  images can be redone without redoing the tables); with more than one data type a last **All** subtab lists all check
  files of the step; the buttons act on one subtab (all its pages). A subtab shows 100 rows per page with a page bar,
  since every row has its own `Dynamic` checkbox and thousands of them at once stall the front end ("Disable Dynamic
  Evaluation" dialog). Reload rescans the
  expected check files (new subjects or datasets appear), shows the scan time and keeps the selected tabs. The delete
  confirmation lists the files. The expected names
  and the conditions under which a worker writes them (Process: method per type, Analysis `img`: not with
  `BidsOutputImages -> "None"`) are rebuilt in `BidsCheckFiles` with the same calls the workers use (section 7).
  **If a worker's check-file name or condition changes, update `BidsCheckFiles` too.** Process expectations come from the raw files on disk, so a missing raw file shows up
  in `CheckBidsOutput`, not here. Merge, Segment and Tractography are only expected for a dataset that has raw input
  files for that subject (since 2026-11-18; before, a subject without for example a DTI scan always showed missing
  Merge and error Segment rows). Analysis is still expected per analysis entry. Check files from old naming (for example no dataset key) are not listed.
- **Custom configs** (`CheckCustomConfigs[dir]`, also tab **Custom config** of `MuscleBidsConfig`, report step `"Custom configs"`): a per-subject config
  (patch on `datasets`, source `<dicomData>/<sub>_<ses>/config.json`, copied by every step as `<sub-x_ses-y>_config.json`
  to rawData, derivedData and mergeData; analysis does not use it) is listed per subject with one row per leaf setting
  `Dataset | Setting | Normal config value | Custom config value` (two header rows: the group labels "Normal config" and "Custom config" above the "Value" columns, so `BidsTable`, `BidsReportGrid` and `BidsReportGridCells` accept a matrix `head`; problem text goes in the last column; `BidsCustomRows[config, dir, entry]` as `{cells, bad}`, dispatched
  from the dir-level `BidsCheckRows[dir, subs, "Custom"]`, subjects without a custom config are dropped). The first
  stage (source, raw, derived, merged) that has a config file is the reference, read with `BidsCustomRead` (Missing,
  `$Failed` when unreadable, or the Association; `BidsConfigFile` is the shared file search of `GetConfig`). Every later
  stage whose subject folder exists is a bad row when its copy is missing ("not copied"), unreadable, or has other
  parsed content ("differs from <stage>", compared with sorted keys because the copies are re-exported). Setting rows
  are information in the report, the bad rows are the classes `outdated` (not copied, differs) and `unreadable`. A
  dataset name that is not in the study config is marked "(not in config, ignored)", not a problem; BidsFolderLoop logs these ignored datasets per subject. Source-only subjects (no
  `02_rawdata` folder yet) are not listed, like in the other tabs.
- **Problem report** (`MuscleBidsReport[dir, step, file]`, tab **Report** of `MuscleBidsCheck`): exports the wrong files
  of the check tools as md or pdf, for `"All"` (one total report) or one of the nine steps (Protocol names, Config
  labels, Convert, Custom configs, Process, Merge, Segment, Tractography, Analysis). Problems are grouped by class in the order error,
  unreadable, missing, duplicate, outdated; a single-step report is step then class, the total report is class then step. Layers:
  `BidsReportData[dir, subs, imOut, step]` (only the scans the step needs; table steps from `BidsCheckRows` bad rows,
  check steps from `BidsCheckFiles` + `BidsCheckStatus` classified by the same `BidsCheckClass` as the Check tab, so the
  report and the tab cannot differ) -> `BidsReportLayout` (format-neutral: Title, Fields, Notes, Summary, Sections with
  their `BidsReportColumns`) -> `BidsReportMarkdown` or `BidsReportPdf` (renderers only). Rows are
  `<|Subject, Type, Name, Detail, Log|>` (`BidsReportItem`); Log is the per-subject log relative to the study
  (`BidsLogFile`, session folder from `BidsSessionFolder`). Without a valid config only Protocol names is checked and the
  other steps say "Not checked"; no subjects or no datasets also give "Not checked", never "No problems found". The
  report starts with the study, date, version, subject and dataset counts. The pdf uses the built-in `Export` of a
  notebook (A4, 8 pt tables of 30 rows per cell, text built as boxes so it is not math-spaced); its look is still to be
  refined after user feedback. The Report tab (`BidsReportView`) scans only when a button is pressed (`BidsReportExport`,
  file name `<study>_report_<step>_<date>.<ext>` from `BidsReportFile`). An `error` check file holds no message; the
  reason is in the log (for Segment the line `The segmentation file does not exist: <path>` of the last run, usually a
  Merge that was skipped), the report links the log and does not parse it.
- `MuscleBidsGUI[dir]` runs one step at a time in a **child kernel** (`BidsStartStep`: `LinkLaunch[First[$CommandLine] <> " -wstp"]`,
  then loads the QMRIToolsDev or QMRITools context from `PackageLoadContext[]` (GeneralTools, private, shared with `LaunchTrainingKernels`)). In
  the child `$Output` is empty and `$Messages` goes to a file in `$TemporaryDirectory`, so nothing reaches the notebook
  and the messages are shown in the Messages pane ("Done with messages"). `FrontEndObject::notavail` is silenced
  because `BidsFolderLoop` calls `ShowLog[]` in every subject and the child has no front end.
  **Step and option names go over the link as full-name strings** and are resolved with `ToExpression` after the load:
  symbols sent as symbols arrive before the package is loaded in the child, and a short name like `MuscleBidsProcess`
  becomes an empty `Global`` symbol, so the step silently does nothing. The child returns `"Failed"` when the step gives
  `$Failed`, `$Aborted` or stays unevaluated (e.g. `GetConfig` failed), else `"Done"`; `BidsStepStatus` maps
  `ReturnPacket["Failed"]` to state `Failed`.
  **Queue:** the Run tab has a checkbox per step (`qTick`) and one queued **Run selected steps** button (`qStart`), which
  takes the ticked rows from `steps` (so always pipeline order) and asks `ChoiceDialog` with the lines of
  `BidsQueueText[names, ticked, qOpt, qSubs]` (steps, subjects, gaps between the first and last ticked step,
  `DeleteAfterConversion` for Convert, `VersionCheck` per step; list logic only, no scan). The rest waits in `qRows`. The subjects and options are
  copied into `qSubs`/`qOpt` before the dialog and every step of the queue runs with that copy (5.6; before, each
  step read the live controls when it started).
  The poll starts the next row when a step ends `Done` or `Done with messages` (same rule as the script); `Failed`,
  `Crashed`, Stop or a failed launch empty `qRows`. Each finished step goes into `qHist` `{step, state, s, msgs}`, so the
  messages of earlier steps survive the deletion of their message file. `Initialization` empties the queue, so a reopened
  notebook never resumes. The Run tab is a `Grid`, a row per step: tick, short name, a column per `optCols` option (`VersionCheck`,
  `BidsDateCheck`) and the other options with an `optLab` label; the header checkbox ticks all steps. While a link is
  open the step checkboxes, the header checkbox and "Run selected steps" are
  disabled, and so are the option controls (Stop is enabled); the subject selection stays enabled because the Config
  and Check tabs share it, and the running queue uses its copy; a failed launch shows "Crashed: Could not start the kernel". `BidsFolder[dir, key]` gives a
  config folder as a full path (default when the config is missing); `BidsFolder[config, dir, key]` only does the join
  and is also used by `BidsSubjectList` and `BidsCheckFiles`. The pipeline entry points keep passing the relative folder
  names to `BidsFolderLoop`. The message file name contains a hash of the study path and the `$ProcessID` of the
  notebook kernel (two GUIs, also on the same study, do not share it) and is deleted when the step ends.
- `BidsStepStatus` is polled every 2 s, only while a step runs (a `Refresh[..., UpdateInterval -> 2]` inside a
  `Dynamic` that tracks `link`, outside the tabs; polling when idle made the cell bracket flash). It drains the link (a
  return packet = finished, a dead link = crashed) and reads the newest `*_BIDS<Step>.log` under the step's output folder
  that is newer than the start time and belongs to a subject of the run (`runSubs`, `All` or the `sub` names of the
  selection, so a second GUI on other subjects of the same study does not show up) (`DcmToNii_*.log` for step 1): last line = "now", number of logs = subjects started
  (against the sessions in rawData, approximate for Analysis). Stop (`qStop`) asks for confirmation and closes the link (unless the step ended meanwhile); that
  also ends the child and its parallel subkernels. Unfinished subjects have no check file and are redone. Only one
  step runs at a time (a queue runs its steps one after the other, a new child per step) because steps depend on each
  other's output and each child starts its own parallel pool.
  A `config.json` edited during a run is picked up per subject, and the child loads the package from disk, so it can be
  newer than the code in the notebook kernel. If the front end is set to "Launch parallel kernels: At startup", every
  child starts a full pool of its own, so use "When needed" or "Manual".
- **Command line** (`scripts/MuscleBids.wls`, user help in `scripts/Readme.md`): runs the steps like `BidsStartStep`
  but in the script kernel, one after the other, each wrapped in `CheckAbort[Check[Quiet[step[dir, opts],
  FrontEndObject::notavail], msgs = True], $Aborted]` (the `Quiet` is needed for the same `ShowLog[]` reason; `Check`
  ignores quieted messages). Stdout only gets the `MonitorFunction` lines, `AddToLog` writes the log file only. Each
  step gets `FilterRules[opts, Options[step]]`. It uses two public wrappers: `CheckBidsSubjects[dir, subs]` (per name the
  `sub-x_ses-y` sessions it selects in the dicom folder names, with method `"Sub"`, and in rawData, with
  `FilterBidsSubjects`/`SubNameToBids`, so a new subject that is only in dicomData is valid) for the input check, and
  `MuscleBidsSummary[dir, step]` (`BidsReportData` counted per step and class, `"Checked"` as in the report) for the
  summary and the exit code. `MuscleBidsReport` and `MuscleBidsSummary` share `BidsReportArgsQ[fun, dir, step]` for the
  folder and step check (`fun::dir`, `fun::step`). Exit codes: 0 ok, 1 invalid input, 2 a step aborted (chain stops),
  3 messages, or error/unreadable/missing (outdated with `--versioncheck`) in a check step that ran; Convert and the
  config steps never set 3 because a missing label is often normal. The script checks that the two wrappers exist, since
  it lives in the repo and can meet an older release paclet. The step and value lists (`steps`, `methods`, `images`)
  repeat the GUI's `steps` and `optVals`: update both when a step or option value is added.
- Most "nothing happened" cases are a **name mismatch**: a Target list that does not resolve to an existing file.
  Set `$Debug = "Bids"` and compare the printed expected path with the files on disk.

---

## 9. Differences from BIDS-config.docx (v1.1, history)

Fixed in the v2.0 manual ([BIDS-config.md](../QMRITools/BIDS%20Example/BIDS-config.md)); kept here as a record.

| Manual says | Code does |
| --- | --- |
| Classes are `Chunks` / `Acquisitions` | `Volume` (default), `Volumes` (dwi concat), `Stacks`, `Chunks`, `Repetitions`, `Acquisitions`, `Mixed` |
| After merging the key becomes `acq-<KEY>` | the key is `stk-<KEY>` (Stacks) or `chunk-<KEY>` (everything else), and only when `HasDuplicate` |
| `megre` → dix | `tse` → dix as well |
| Dixon method `Dixon` only | `Dixon`, `Dixon-B`, `Dixon-P`, `Dixon-S`, `Dixon-A`. mese: `EPGT2`, `Exp` |
| `Analysis.Options.{MaskErosion,TractWeighting}` | `Options` is not read. `MaskErosion` and `TractWeighting` must sit directly under `Analysis` |
| Merging key `SplitRegistration` (defaults) | correct. The example configs used `Split` (ignored); fixed 2026-10-29 |
| `ViewConfigFile` | the function is `ViewConfig` |
| not documented | Segment `Dimensions`/`Method`/`VoxSize`; Tractography `TractLength`/`TractAngle`/`TractSeed`/`TractStep`/`SegmentLength`/`BoneLabel`/`HarmonicDenoise`; Analysis `UseFilter`; nested analysis blocks; per-subject configs; `conversion.Version` strings |

---

## 10. Known quirks and likely bugs

These were verified by reading the code. The ones marked ✔ were also confirmed with wolframscript. Ask the user before
"fixing" any of them, because some may be relied upon.

| # | Where | Issue |
| --- | --- | --- |
| Q1 ✔ | `BuildBidsNameFromConfig` L641 vs `CheckDataDescription` L895 | `Key` is `StringStrip`ped (`DIX_OS`→`DIXOS`), but `isKey` compares the **unstripped** `First[target]`. Dataset names containing `_ - . space` are therefore never recognised as keys in Merge/Segment/Tractography targets (the boch config). Analysis strips correctly. Both lines come from the same refactor commit (509747d6). |
| Q2 ✔ | `BuildBidsNameFromConfig` | Non-keyed targets resolve the target dataset through `InFolder === First[suf]`, which only works when Suffix == BIDS folder (`dix`). Fixed 2026-11-18: match `InFolder` **and** `Type` first (GRE `megre` and TSE `tse` both in `dix` used to resolve to the first dataset), falling back to the old folder-only match when that finds nothing, so targets that worked before resolve the same. |
| Q3 ✔ fixed | Merge L2606 | Reads `Merging.SplitRegistration` (default True). The example configs wrote `"Split"`, so split registration was always on. Example configs renamed to `SplitRegistration` on 2026-10-29, so the `false` values there now take effect. |
| Q4 ✔ fixed (configs) | Analysis L3308 | `MaskErosion` is read from `Analysis`, not `Analysis.Options`. The example configs now write `MaskErosion` directly under `Analysis` (2026-10-29); their dead `TractWeigthing` key was dropped. `TractWeighting` is read from `Analysis` since 2026-11-14 (before it was hard-coded False, and its rounded density mask was a cut-off at 0.5× the median, not a weighting). |
| Q5 ✔ fixed | Analysis | **Fixed 2026-12-03 (5.6).** The input key entity came from `Analysis.Class` while Merge names the files by the **dataset** Class, so with Stacks + duplicates (boch config) the analysis looked for `chunk-KEY` and the files were `stk-KEY`. `MuscleBidsAnalysis[folder, config]` now adds `DataClass` (dataset key → Class) to each analysis entry and the input names use it; `Analysis.Class` only names the output files. |
| Q6 | `BidsDcmToNii` options | `BidsIncludeSession` is declared but never forwarded (`BidsFolderLoop` does not know it, and `SubNameToBids` always uses the default True). |
| Q7 fixed | Merge | The "moving files" existence check tested `tarStack` again instead of `movStack`. Now tests `movStack`. |
| Q8 ✔ fixed | `CheckDataDescription` | **Fixed 2026-12-03 (5.6).** `Chunks` was missing from the label check, so any Chunks label passed, and the list rule had a misplaced bracket. Now: `Volume` needs a string label, every other class a list of one or more labels (a single-label Stacks list is allowed). A failed check drops that dataset with a message. |
| Q9 ✔ fixed | Segment "Registration" | **Fixed 2026-11-27 (5.5).** `Table[..., {i,1,3}]` over `tar[[{i}]]` registered three single slices and wrote a 4D stack; now one registration of the whole target. The "already done" log read `datType["key"]` (`Missing`), now `"Key"`. The string `"Automatic"` matched no branch but wrote `done`; methods are now strings (`ToString`) and an unknown method gives `error`. Missing registration files are logged instead of crashing `ImportNii`. |
| Q10 ✔ fixed | Analysis L3373 | `segF` was not in the `Block` locals (added 2026-10-29). |
| Q11 | Convert dwi | A missing bval/bvec only logs a warning, but the export then runs with an undefined `data`/`vox`. |
| Q12 | Convert megre/tse | An unknown `Process.Method` has no default `Switch` branch, so conversion silently does nothing. Anat types are not converted at all ("Unknown datatype"). |
| Q13 | Process/Convert globbing | `*<StringStrip[label]>*` also matches longer labels (`DIXON1` matches `DIXON10`). |
| Q14 | `BidsFolderLoop` for BidsDcmToNii | `CheckDataDescription` runs on the `conversion` block, which is not a dataset description. The result is unused. |
| Q15 | Convert Dixon-A, Siemens source | Siemens phase, real and imaginary scaling in `DixonSourceScale` (phase `π x/4096`, real/imag as stored) follows the dcm2niix range but is not tested: no Siemens phase data yet. The convert log flags it. Siemens magnitude echoes are tested (Bochum, 2026-11-27). |
| Q16 ✔ fixed | Process dwi | **Fixed 2026-12-03 (5.6).** The DTI fit added to `outTypes` without resetting it, so it re-exported the prep outputs (with the fit json) and, with several sets, the names of the previous set. When set 1 was prepped in the same call and set 2 only needed the fit, set 1's `raw`/`den`/`reg`/... arrays were written over set 2's prep files. Now reset per set, and each data type runs in its own worker `Block`. |

---

## 11. Recipes

**Add a processing method** (for example a new mese fit):

1. Add a `Switch` case under the type in its worker (`BidsProcessDixon`, `BidsProcessDti`, `BidsProcessMese`), or
   a new worker plus a case in `MuscleBidsProcessI` for a new type. Copy the guard structure (CheckFile → json exists →
   nii exists → import → compute → export → MakeCheckFile → compress).
2. Name each result variable exactly as its output suffix, add it to the Block locals, and set `outTypes`.
3. If conversion differs, add the case in the worker of that `Type` (`BidsConvertDixon`, `BidsConvertDwi`,
   `BidsConvertMese`).
4. If the new outputs must be merged, the user lists them in `Merging.Process`. If they are multi-dim or must stay
   native, extend `multDim` / `native` / `nonQuant` in `MuscleBidsMergeI`.
5. If the method shares behaviour with an existing one, prefer gated `If`s or a broader alternation over copying a
   body (the Dixon-A precedent).

**Add a config key:** give it a default in `defaultConfig` (L480) and read it with `ConfigLookup[datType, section, key]`.
Update this file's section 5.

**Add a new `Type`:** add it to `bidsTypes`, add a `mandatory` list for it in `CheckDataDescription` if needed, then add
cases in Convert and Process.

**Change naming:** stop and trace every stage that regenerates the name (Convert output → Process sets → Merge
`BuildBidsNameFromConfig` → Segment/Tractography targets → Analysis `fileName`). Existing study folders on disk depend
on the current names.

---

## 12. Function index

| Function | Line | Role |
| --- | --- | --- |
| `debugBids`, `dataToLog`, `compress` | L195–208 | debug/log helpers, compression flag |
| `WipStrip`, `StringStrip` | L240–243 | remove `WIP`, remove `-_. ` |
| `BidsType`, `BidsValue`, `BidsString`, `GetClassName`, `BidsKeyName`, `BidsStackLabel`, `BidsStackIndex`, `BidsStackNames`, `BidsSeriesFiles` | L250–380 | entity helpers; the last three map repeated Labels to numbered stacks and series |
| `SubNameToBids` | L296 | sub/ses from a name or folder (subject matching) |
| `PartitionBidsName`, `PartitionBidsFolderName` | L340, L366 | name → parts |
| `GenerateBidsName/FolderName/FileName` | L380–419 | parts → name/path |
| `SelectBids`, `SelectBidsFolders/Subjects/Sessions` | L430–469 | find `sub-*/ses-*/<folder>` dirs |
| `FilterBidsSubjects[fols, subs, met]` | after `SelectBids` | the `ProcessSubjects` filter, shared by `BidsFolderLoop`, `GetProtocolNames`, `BidsSubjectList` (and so all check views) |
| `defaultConfig`, `ConfigLookup`, `CheckConfig`, `GetConfig`, `MergeConfig` | L480–600 | config. `CheckConfig[fol]` reads the custom config without the copy to the output folder |
| `BuildBidsNameFromConfig` | L607–668 | config target lists → file names |
| `ImportJSON`, `GetJSONPosition`, `MergeJSON` | L679–709 | json selection/merge |
| `ViewConfig`, `MakeTable`, `ProcessImage` | L720–757 | config viewer UI |
| `ViewProtocolNames`, `GetProtocolNames`, `SelectSubjects`, `CheckConfigLabels` | L764–865 | inspection UI. `SelectSubjects[dir, Dynamic[sel]]` stores the selection in the caller's variable; From/To dropdowns + Select range add a block of the sorted folder names. The folder list is read once when the panel is built; new dicom folders appear after toggling "All subjects" |
| `BidsFolder` (two forms) | after `GetConfig` | full path of a config folder |
| `BidsJsonFiles`, `$BidsScan` / `BidsProtocolNames` | after `GetProtocolNames` | json label glob, protocol-name cache (section 8) |
| `BidsSubjectList`, `BidsTable`, `BidsCheckView` / `BidsCheckRows` / `BidsPresentRows`, `CheckBidsOutput`, `CheckCustomConfigs`, `MuscleBidsConfig`, `MuscleBidsCheck` | after `CheckConfigLabels` | check views and the shared table (section 8) |
| `ManageCheckFiles` / `BidsCheckFilesView`, `BidsScanChecks` / `BidsCheckStatus` / `BidsReadCheck`, `BidsCheckFiles` | after `MuscleBidsCheck` | check-file manager, scan of the expected check files and their status (section 8) |
| `BidsCustomRows`, `BidsCustomStages` / `BidsCustomRead` / `BidsCustomSettings` / `BidsCustomProblem`, `BidsCustomItems` / `BidsCustomInfo` (report side), `BidsConfigFile` | after `BidsPresentRows` | custom config list, stage comparison and its report rows (section 8) |
| `BidsReportData` / `BidsReportLayout` / `BidsReportMarkdown` / `BidsReportPdf`, `BidsCheckClass`, `BidsSessionFolder` / `BidsLogFile`, `MuscleBidsReport`, `BidsReportView` / `BidsReportExport` | after `BidsCheckFiles` | problem report export and its tab (section 8) |
| `BidsReportArgsQ`, `MuscleBidsSummary`, `CheckBidsSubjects` | after `MuscleBidsReport` | shared dir/step check, problem counts and subject check for `scripts/MuscleBids.wls` (section 8) |
| `MuscleBidsGUI`, `BidsStartStep`, `BidsStepStatus` | after `BidsCheckFiles` | pipeline GUI, child-kernel start of a step, status poll (section 8) |
| `CheckDataDescription` | L874, L904 | validate and complete dataset descriptions |
| `BidsFolderLoop` | L986 | the shared driver |
| `BidsDcmToNii` / `I` | L1100 / L1126 | step 1 |
| `MuscleBidsConvert` / `I`, `CheckPos`, `DelFiles`, `BidsFileGeometry`, `BidsAffine`, `BidsGeometry`, `BidsStackOrder`, `BidsCommonVox`, `BidsRescaleStacks`, `BidsTargetPieces`, `BidsJoinPieces` | L1152 / L1178, L1768, L1778 | step 2; geometry helpers also used by steps 3–6 (`BidsStackOrder`, `BidsTargetPieces`, `BidsJoinPieces` by Merge) |
| `MuscleBidsProcess` / `I` | L1791 / L1817 | step 3 |
| `MuscleBidsMerge` / `I` | L2497 / L2523 | step 4 |
| `MuscleBidsSegment` / `I` | L2839 / L2865 | step 5 |
| `MuscleBidsTractography` / `I` | L2988 / L3014 | step 6 |
| `MuscleBidsAnalysis` / `I` | L3256 / L3294 | step 7 |

External dependencies: `AddToLog`, `SetLogFile`, `ImportLog`, `ShowLog`, `ResetLog`, `MakeCheckFile`, `CheckFile`
(LoggingTools.wl); `DcmToNii`, `ImportNii*`, `ExportNii`, `CompressNiiFiles` (NiftiTools.wl); `ConvertExtension`,
`NiiFileExistQ`, `DateName` (GeneralTools.wl); `JoinSets`/`SplitSets` (ProcessingTools.wl); `SegmentData`
(SegmentationTools.wl); `FiberTractography` and the tract maps (TractographyTools.wl); `DixonReconstruct`,
`EPGT2Fit`, `TensorCalc`, `IVIMCalc` and the registration functions from their respective files.
