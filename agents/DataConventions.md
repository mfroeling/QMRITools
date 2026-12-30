# QMRITools data conventions: agent guide

These are the array layouts, axis orders and units that the ~950 public functions assume. Getting one wrong rarely
errors; it gives **silently wrong numbers**. Check this page before passing data between functions, writing a new
fit, or reading or writing NIfTI.

- Index of all agent docs: [AGENTS.md](../AGENTS.md). Related: [ToolboxStructure.md](ToolboxStructure.md)
  (where functions live), [MuscleBidsTools.md](MuscleBidsTools.md) (the pipeline that chains these conventions).
- Sources: the code and usage strings. Where a usage string disagrees with the code, both are
  listed. Trust the code and ask the user before "fixing" either.

---

## 1. Rules

- 4D data is `{z, t, y, x}`, `vox` is `{z, y, x}` in mm (§2, §3).
- Echo times: **ms** for `T2Fit`, `T1Fit` and `EPGT2Fit`, **seconds** for the Dixon functions. Json sidecars are in
  seconds (§6).
- Never change the import flips: existing arrays and trained networks depend on them. Do not flip axes by hand (§4.1).
- Use `GeometryDefault` for a default position, never a copy of the formula (§4.1).
- Resample labels with `RescaleSegmentation`, never `RescaleData` (§7).
- Keep data, gradients and b-values in step with the helper functions, not by indexing (§5).
- When a usage string and the code disagree, trust the code and ask before fixing either.

## 2. Array layout

| Data | Layout | Notes |
| --- | --- | --- |
| 3D volume | `{z, y, x}` = `{slices, rows, columns}` | the first index is the slice |
| 4D volume | **`{z, t, y, x}`**: slices first, then volumes/echoes/diffusion directions/channels | not `{t, z, y, x}`. Many helpers `Transpose` to `{t, z, y, x}` internally and back |
| 2D image | `{y, x}` | |
| Multi-channel NN data | `{z, c, y, x}` | same slot as time. `GetTrainData` picks a random `c` (SegmentationTools.md Q3) |
| Tensor (in memory) | `{6, z, y, x}` with components **`{xx, yy, zz, xy, xz, yz}`** | `TensMat` converts a component vector to the 3×3 matrix |
| Tensor (on disk / nii) | `{z, 6, y, x}` | the BIDS pipeline does `Transpose[tens]` before `ExportNii` and after `ImportNii` |
| Split segmentation | `{z, n, y, x}` masks (0/1, SparseArray) + `labels` list | output of `SplitSegmentations`, input of `MergeSegmentations` |

Useful helpers: `Transpose[data]` swaps the first two levels (`{z,t,…}` ↔ `{t,z,…}`), and `RotateDimensionsLeft` and
`RotateDimensionsRight` move the first axis to the end and back (used before per-voxel fits). `data[[All, 1]]` takes
the first volume of 4D data. This is how `SegmentData` and `ApplySegmentationNetwork` treat 4D input.

## 3. Voxel size

- **`vox` = `{z, y, x}` in mm**, in the same order as the array. `ImportNii` returns
  `Reverse[pixdim[[2 ;; 4]]]` and `ExportNii` writes it back reversed.
- Example: `{6., 1.5, 1.5}` means 6 mm slices with 1.5 mm in-plane. `SegmentData` rescales to exactly this for 3D
  networks.
- Resampling functions take `{voxFrom, voxTo}`: `RescaleData[data, {vox1, vox2}]` and
  `RescaleSegmentation[seg, {vox1, vox2}]`. The output grid changes size, so pad or crop (`PadToDimensions`) when two
  arrays must match.
- The `PlotData` and `PlotData3D` usage strings say vox is "(z,x,y)". That is a naming slip: the value is the same
  `{z, y, x}` vector used everywhere.

## 4. NIfTI I/O

| Function | Returns / does | Defaults to know |
| --- | --- | --- |
| `ImportNii[file]` | `{data, vox}` in the layout above; orientation flips are applied from the header (`NiiFlip`) | **`NiiScaling -> False`**: raw stored values, no slope/intercept. Pass `NiiScaling -> True` for quantitative maps that were stored scaled. `NiiMethod` gives header, TR, rotation, etc. Little-endian numeric data is read as raw bytes in one go (`NiiReadWXF`: WXF header + `BinaryDeserialize`, ~3x faster); big-endian, bit, RGB and complex data fall back to `BinaryReadList`. The built-in GZIP import takes a temporary name from the random numbers and fails when that name exists, for example after a repeated `SeedRandom`: a `.gz` file is tried up to 10 times. Set a fixed seed inside `BlockRandom`. A file without data gives `$Failed` and `ImportNii::read` |
| `ExportNii[data, vox, file]` | writes nii / nii.gz | `CompressNii -> True`. The BIDS code writes uncompressed on non-Windows systems and runs `CompressNiiFiles` afterwards. gz goes through the external tool of `$NiiGzip` (below) |
| `$NiiGzip` | external gzip tool for nii.gz | `Automatic`: bundled pigz on Windows, built-in GZIP elsewhere; `True`: pigz or gzip found on the system (opt-in, e.g. Mac); a path; `False`: always built-in. `ExportNii` writes the nii to a local temp folder and compresses it with the tool (pigz 4 threads); `NiiFileGeometry` pipes only the first 352/544 bytes (`NiiPipeHeader`), so a gz header read costs ms instead of an unzip. Any failure falls back to the built-in GZIP (`$Debug = "Nifti"` shows it). Full imports keep the built-in GZIP: on Windows a process pipe goes through a file anyway, no gain |
| `ImportNiiDiff[file]` | `{data, grad, bval, vox}` (bvec/bval with the same base name) | **`FlipBvec -> True`**: gradients are converted from the bvec file with `{1, -1, 1} RotateLeft[g]`. The BIDS pipeline instead uses `FlipBvec -> False` and then `FlipGradientOrientation[grad, flip, perm]` from the config |
| `ExportBval`, `ExportBvec`, `ExportBvalvec` | write the FSL-style text files | |
| `ImportNiiDix`, `ImportNiiT2`, `ImportNiiT1` | vendor-specific corrections for scanner-exported maps | |

Orientation: don't flip axes by hand after `ImportNii`. Use the header-aware import, and fix gradient or tensor
orientation with `FlipGradientOrientation` / `FlipTensorOrientation`, or the `TensorFlips` / `TensorPermutations`
options.

### 4.1 Orientation and geometry

- **Import flips** (`NiiFlips`, shared by the import and the geometry): y is always reversed, x is reversed when
  `srow_x[1] > 0` (always with `NiiFlip -> False`), z never. This is not a full reorientation: z is not normalised and
  for sagittal/coronal data the x test looks at a near-zero element. **Do not change it**: existing arrays and trained
  networks depend on it. dcm2niix can store the same orientation differently (seen in one study: 3D Dixon srow_x +1.5, 2D DTI
  −3, same `ImageOrientationPatient`). The x test brings both to the same internal orientation, checked on real data.
- **Export** (`ArrangeData`) reverses x and y. The default header has positive srows, so import → export → import gives
  the same array. With `NiiOffset -> aff` this holds for an `aff` that came from an import (see below for others).
- **Geometry**: `ImportNii[f, NiiMethod -> "geometry"]` gives `{data, vox, aff}`. `aff` is the 4×4 affine from the
  internal index `{k, j, i}` (1-based, `{z, y, x}`, time excluded for 4D) to scanner mm (RAS). It's taken from the sform,
  falling back to the qform. `None` for a file without geometry, which includes the default QMRITools header.
  `ExportNii[..., NiiOffset -> aff]` writes it back: sform, qform, qfac from the determinant. Public helpers in
  NiftiTools (from 5.6.0): `GeometryRescale[aff, voxOld, voxNew]` (FOV-edge aligned, like `RescaleData`), `GeometryInfo[aff, dims]` (readable
  summary for json; its `Origin` is the centre of voxel (1, 1, 1), not the edge of the field of view), `NiiFileGeometry[file]` (`{aff, {z, y, x} size}` from the
  header only, any extension, `.gz` fallback, `{None, None}` on a failed read; used by the BIDS pipeline,
  MuscleBidsTools.md §7.2; `NiiFileGeometry[hdr]` takes the header of `ImportNii` "header"). A header read of a `.gz`
  file with the built-in GZIP unpacks the whole file: when the data is imported anyway, take the affine from `ImportNii` "geometry". `JoinSets`/`SplitSets` (ProcessingTools) take per-pair overlaps: with
  `ReverseSets -> True` and stacks sorted along their slice direction, index 1 of the joined volume is slice 1 of the
  lowest stack, so the joined affine is that stack's affine (BIDS Merge, MuscleBidsTools.md §7.4). `PadOverlap -> p`
  means every set carries `p` extra slices at both ends (`SplitSets` adds them, `CorrectJoinSetMotion` too):
  `JoinSets` uses `overlap + 2p` per pair, also for zero overlaps, and cuts `p` slices at the outer ends. An `aff` that didn't come from the import, with internal x pointing to world +x, re-imports
  x-mirrored, but with an `aff` that still describes it correctly. `ExportNii` gives `ExportNii::mirror` for such an
  `aff` (`aff[[1, 3]] > 0`). Mirroring on export can not prevent it: the importer always gives the array x along world −x.
- The geometry is taken as mm: `xyzt_units` is not read (neither is it for the voxel size). A file with only a qform
  is rebuilt from the float32 quaternion, which is exact to about 1e-3 mm near 180° rotations (a limit of the format).
  Its x flip still follows `sRowx`, the unused s-form values left by the writer; the affine matches the array, but the
  array orientation is arbitrary. `ImportNii` gives `ImportNii::qform` for such a file. dcm2niix and QMRITools always
  write both forms, so the flip rule is kept (it must not change, see above).
- **Default header** (no `NiiOffset`): identity rotation, translation −(n−1)/2·vox mm in both forms, so the centre of
  the field of view is at world 0, and form code 2 ("Coregistration") in both forms. Code 2 is the marker: a
  QMRITools file with code 1 ("Scanner Position") has real geometry. Axial scans without angulation also have an
  identity rotation and can sit near the centred offset, so the offset alone can't tell them apart. Older default
  headers have code 1 and +n/2·vox mm (5.6.0), or the sform in voxels (n/2) with the qform in mm (4.10.2 to 5.5.0).
  `NiiAffine` (`NiiFileGeometry`, "geometry") gives `None` for a "Created with QMRITools" file with code 2 or with one
  of the old offsets. The description also carries the version. Only translation and code differ, not the rotation,
  so the import flip and the arrays never depended on them.
- `GeometryDefault[dim, vox]` (NiftiTools, public) is the affine of that default header, in the same form as an
  imported `aff`. Use it wherever a default position is needed, never a copy of the formula.
- **Tract coordinates** (TractographyTools): internal mm in `{z, y, x}`, voxel k centred at (k − ½)·vox
  (`TractIndexMatrix`, the same as `MakeIntFunction` with `CenterVoxel`). `ExportTCK`/`ImportTCK` write and read world
  RAS mm and `ExportTrackVis`/`ImportTrackVis` TrackVis v2 `.trk` (voxmm plus `vox_to_ras`), both through
  `aff` (`None` = `GeometryDefault`), so tracts and maps exported with the same `aff` overlay. `ImportTrackVis` takes
  the x flip from `vox_to_ras` as `NiiFlips` does, so its tracts match `ImportNii` of the reference. It calls the
  private `NiiIndexMatrix` with its full context (coupling: change one, check the other). QMRITools' own `.trk`
  (`ExportTracts`/`ImportTracts`) is another format with the same extension, holding internal coordinates.
- Export is NIfTI-1 only: `ExportNiiDefault` sets the version to 1 (user decision, no need for NIfTI-2 export).
  The NIfTI-2 branches in `MakeNiiHeader` and the private `NiiVersion` import-converter option are kept but unused; NIfTI-2
  export would also need its header keys fixed. The user-header check in `MakeNiiHeader`
  (`Length[header] === 44 | ...`) is not a valid test. NIfTI-2 *import* works (fixed in 5.6.0).

## 5. Diffusion

- **Gradients** `grad`: a list of unit vectors `{{x, y, z}, ..}`, one per volume. The unweighted volume is
  `{0, 0, 0}`.
- **b-values** `bval`: s/mm², one per volume, 0 for unweighted.
- `Bmatrix[bval, grad]` gives the 7-element form `{-bxx, -byy, -bzz, -bxy, -bxz, -byz, 1}`. `Bmatrix[{bval, grad}]`
  gives the 6-element form. `BmatrixConv` converts between them.
- **`TensorCalc`** takes bval in s/mm² and returns a tensor in **mm²/s** (layout `{6, z, y, x}`).
- **`ParameterCalc[tens]`** returns `{l1, l2, l3, MD, FA}` with the eigenvalues and MD in **10⁻³ mm²/s** (so
  muscle MD ≈ 1.5). FA is unitless, 0–1.
- **IVIM** (`IVIMCalc`, `IVIMCorrectData`): f is a fraction 0–1, and D and D* (pD) are in **mm²/s**. The BIDS code
  multiplies ADC by 1000 before export, so the stored `adci` is in 10⁻³ mm²/s.
- `SortDiffusionData`, `ConcatenateDiffusionData` and `SelectBvalueData` keep data, grad and bval in step. Use them
  instead of indexing volumes by hand.
- Gradient-nonlinearity correction (`MakeGradientDerivatives[vox, "WA1"|"WA2"]`) needs the scanner `Offset` that the
  BIDS conversion writes into the json.

## 6. Relaxometry and Dixon units

- **`T2Fit`, `T1Fit` and `EPGT2Fit` return times in the units of the input times.** Pass echo times in ms to get
  T2 in ms. The BIDS pipeline passes `1000 echos` (json `EchoTime` is in seconds), so the stored T2 maps are in ms.
  EPG pulse angles are in degrees.
- **Dixon** (`DixonReconstruct`, `DixonPhase`, `SimulateDixonSignal`):
  - fractions (`watfr`, `fatfr`) are 0–1;
  - B0 is in Hz;
  - the input phase data are in radians (−π…π), the fitted phase maps (`phi0`, bipolar) are in cycles;
  - field strength is in tesla (`DixonFieldStrength`).
- **Echo times for Dixon are in seconds**.
  - The model multiplies `2π · echo` by fat frequencies in Hz (field × γ × ppm).
  - The initial T2\* is clipped to `{0, 0.25}`, i.e. 250 ms in seconds.
  - The BIDS pipeline passes the json `EchoTime` (seconds) directly and later multiplies `t2star` by 1000 for
    display.

  So T2\* and R2\* come out in s and 1/s, confirmed by the user and a synthetic round-trip. Dixon phases
  (`phi0`, bipolar) are in cycles. `SimulateDixonSignal[echo, fr, ...]` takes the *water* fraction `fr`.
- With complex amplitudes (`DixonConstrainPhase -> False`, the default and the BIDS setting) `phi0` is not fitted, because
  the amplitude phases already carry it. The `phi0` output is the phase of W+F at TE = 0. With real amplitudes
  (`DixonConstrainPhase -> True`) `DixonReconstruct` first fits complex amplitudes and uses that fit as the start.
- `DixonPhase` measures B0 from a pair of in-phase echoes, so B0 is only known modulo 1/dt (500 Hz for the motion
  protocol); a wrong alias is a water-fat swap. Alias selection and the graph cut: DixonTools.md §4.
- `DixonToPercent` uses magnitude discrimination (Liu, 10.1002/mrm.21301) in both modes: the minor component is
  `1 - major/|W+F|`, so noise can make it slightly negative. `clip` only sets the range (`{0,1}` or `{-0.1,1.1}`).
  For ROI means keep the negatives (`DixonClipFraction -> False`); clipping at 0 biases low fractions upward.
- Philips raw Dixon scaling used in conversion: magnitude `1000 x / 2047`, real/imag `1000 (x − 2047) / 2047`, phase
  `π (x − 2047) / 2047`.
- In the BIDS analysis output (xlsx), `fatfr` is shown ×100 (percent) and Dixon `t2star` ×1000 (ms). The stored maps
  keep the raw units above.

## 7. Masks and segmentations

- **Mask**: numeric 0/1 array with the data's 3D layout. `MaskData[data, mask]` accepts 2D/3D masks for 2D/3D/4D
  data.
- `Mask[data, min]` / `Mask[data, {min, max}]` threshold in **data units**. The pipeline usually normalises first
  (`Mask[NormalizeData[data], 5 | 10 | 15, …]`), so thresholds like 10 refer to the normalised scale (§8).
- **Segmentation**: 3D integer label array, **0 = background**, labels follow an ITK-SNAP label file
  (`ImportITKLabels`, `MuscleLabelToName`, `MuscleNameToLabel`).
- In the muscle label sets, muscles use low numbers and bones sit above a cut-off: `BoneLabel` in the tractography
  config and `n` in `analysis.Segmentation.Labels` (`"Body"` = 799, bones 800+; legacy `"Legs"` = 90). Tractography
  takes the next 33 labels as bone (MuscleBidsTools.md §6).
- Networks: training targets are `ClassEncoder[seg, nClass]` with `nClass = max label + 1`. Network output goes
  through `ClassDecoder` back to labels 0..nClass−1. `ReplaceLabels` then maps training labels to output labels by
  muscle name (SegmentationTools.md §10).
- Segmentations are resampled with `RescaleSegmentation` (label-safe), never `RescaleData`.

## 8. Intensity normalisation

- `NormalizeData[data]` (default method `"Set"`) scales to the mean signal. For 4D data it uses the first volume.
  `NormalizeMeanData` does the same on the mean over the 4th dimension.
- `NormalizeMethod -> "Uniform"` maps the histogram to a uniform 0–1 distribution, with 0 treated as background.
  **All network inputs use this** (`ApplySegmentationNetwork`, `GetTrainData`, `MakeTestData`).
- Augmentation assumes data scaled so that roughly Q99 = 1. That is why salt/pepper noise uses 1./0. (CodeStyle.md
  §11).

## 9. Time, files and misc

- TR and TE in json sidecars (dcm2niix) are in **seconds**. Convert explicitly where a function expects ms (§6).
- Tract files: `.trk` with `ExportTracts` / `ImportTracts` (`{tracts, vox, dim, seeds}`). The tract maps
  (`TractDensityMap` and others) take `vox` and `dim` of the target grid. The coordinate frame of the tract points
  is in §4.1.
- Check files, logs and BIDS names: see MuscleBidsTools.md §5 and §8.

## 10. Quick sanity checks (typical healthy-muscle values)

- `Dimensions[data]` for a 4D diffusion set should read `{nSlices, nVolumes, nRows, nCols}`, and `Length[bval]` should
  equal `nVolumes`.
- `Length[vox] == 3`, and `Dimensions[data][[{1, -2, -1}]] vox` gives the field of view in mm, z first.
- Muscle DTI after `ParameterCalc`: MD ≈ 1.3–1.7 and FA ≈ 0.15–0.4. Values around 0.0015 mean the 10⁻³ scaling was
  skipped. Values around 1500 mean it was applied twice.
- Muscle T2 from EPG ≈ 25–40 (ms). Values around 0.03 mean the echoes were passed in seconds.
