# DixonTools: agent guide

This is a map of [QMRITools/Kernel/DixonTools.wl](../QMRITools/Kernel/DixonTools.wl) (~2200 lines). The file holds
chemical-shift-encoded water-fat separation: the field-map initialisation (`DixonPhase`), the iterative IDEAL fit with a
multi-peak or composition-based fat model (`DixonReconstruct`), fat fraction calculation, signal simulation, echo-time
optimisation and phase unwrapping. Read this before changing that file.

- Code state as of 2026-12-03 (5.6.0). Line numbers (`L123`) drift over time; grep for the function name if one no longer
  matches.
- Index of all agent docs: [AGENTS.md](../QMRITools/AGENTS.md). House style: [CodeStyle.md](CodeStyle.md). Units and
  array layouts: [DataConventions.md](DataConventions.md) §5. The main consumer is the BIDS pipeline:
  [MuscleBidsTools.md](MuscleBidsTools.md) (`BidsProcessDixon`, called by `MuscleBidsProcessI`).
- Method background: Froeling & Heskamp, NMR Biomed 2024, 10.1002/nbm.5217 (fat models, constrained vs unconstrained
  initial phase). The code has been updated since that paper (see Q19).
- `CholeskySolve` (used inside `DixonFitC`) lives in **GeneralTools.wl**. `T2Fit` is in RelaxometryTools,
  `PCADeNoise` in DenoiseTools.

---

## 1. The pipeline (BIDS method `Dixon-A`, raw complex echoes)

```
real, imag {z, echo, y, x}
  → background mask (Mask 15, MaskComponents -> 2, dilation 1) → PCADeNoise (complex, patch, kernel 5)
  → DixonPhase       : start maps {b0, t2star, phi0, phib} + echoes used, graph cut (§3)
  → DixonReconstruct : IDEAL per voxel, "CallDB" (>6 echoes) or "Fixed" (§4); BIDS drops the bipolar
                       phase terms with few echoes (phbpt at ≤ 4, phbp at ≤ 3 echoes)
       → optional echo phase correction: one smooth field in the fit (DixonPhaseCorrection, §4b)
       → DixonFit/DixonFitC (complex amplitudes; constrained mode: two stages)
       → R2 clip, φ0 = Arg(W+F), median filter field maps, DixonFitFC refit
       → optional double bond fixed in low fat voxels (DixonFixBonds)
       → in/out-phase images, proton-density conversion, DixonToPercent
  → DixonPrecessionCheck on the fitted FF (log + json)                          (Q21)
  → export + json (source json + config Process block + version + Dixon settings, MuscleBidsTools.md §6)
```

On real data (320 × 320 × 31, 10 echoes, 3 T) one stack takes about 2 min: denoise 25–55 s, `DixonPhase` 20–40 s,
`DixonReconstruct` 20–30 s with `Parallelize -> True`, peak memory about 4.4 GB.

## 2. Signal model, conventions and units

**Signal.** `S(t_n) = exp(ψ(t_n)) · Σ_species ρ_s A_s(t_n)` with (Froeling 2024 eq. 7)

`ψ(t) = −R2'·t + 2πi(B0·t + θ0·(−1)^n + φ0 + θ1·(−1)^n·t)`

| Parameter (index in `DixonPhases`) | Symbol | Unit | Output name (BIDS) |
| --- | --- | --- | --- |
| 1 R2 (R2* or R2' with `DixonFixT2`) | R2' | 1/s | `r2star`, `t2star` = 1/R2 in s |
| 2 B0 | B0 | Hz | `b0` |
| 3 bipolar phase | θ0 | cycles | `phbp` |
| 4 initial phase | φ0 | cycles | `phi` |
| 5 bipolar phase drift | θ1 | Hz | `phbpt` |

- **Echo times are in seconds.** Frequencies are `γ · B · ppm` in Hz with water at 0 (`dixFreq` holds ppm − 4.7).
  `DixonPrecessions` (default +1) sets the rotation sense of the fat peaks relative to water. It is vendor/convention
  dependent and is not detected yet (Q21).
- `n` runs from 1, so echo 1 has bipolar sign −1 (`vp = (-1)^Range[ne]` in both `DixonPhase` and `DixonReconstruct`).
- **Amplitude matrix.** `matA` columns: water, then the fat basis. Complex amplitudes are fitted in real block form
  `[[Re A, −Im A], [Im A, Re A]]` (`matAc`); constrained (real) amplitudes as `Join[Re A, Im A]`.
- **Phase matrices.** `matC` (complex, `{1, I, I, I, I} vec`) demodulates; `mat` (real, `{1,-1,-1,-1,-1} vec` stacked
  with `vec`) times the fitted signal (`sol`) or its real/imag swap (`solR`) gives the Jacobian columns of ψ. Together
  with `matA` that is the IDEAL matrix B (Yu 2007 eq. A.4/A.5). Both are built for the selected phases only.

**Fat models (`GenerateAmps`).** The 10 peaks of `dixFreq` with proton counts from Hamilton (Froeling 2024 Fig. 1D):
`{9, 6(cl−4)−8db+2idb, 6, 4(db−idb), 6, 2idb, 2, 2, 1, 2db}`, total `6cl − 2db + 2`. A string model gives a linear basis:
water column (amplitude `Round[100/(nVar+1)]`, conditioning only), the constant fat column C0 and one column per free
variable. "Fixed" = {17.31, 2.62, 0.46}; "CallDB" = cl = 16.29 + 0.39 db, idb = −0.73 + 0.45 db (newer than the paper,
Q19). A matrix of amplitudes instead of a string gives the classic fixed multi-peak model (`dixAmp`). After the fit
water and fat are converted to proton density with the model's total proton count; extra signals (e.g. `dbond`) are
ratios to the fat amplitude.

## 3. `DixonPhase` (L242): start maps

Returns `{{b0 (Hz), t2star (s), phi0 (cycles), phib (cycles)}, {e1, e2, n}}`. It iterates (`MaxIterations` 15) over three
estimates, each removed from the data before the next round:

1. **B0** from the phase difference of echoes `e1, e2` (`FindInPhaseEchos`, both near in-phase for the multi-peak fat).
   For the motion protocol (TE 1.24 ms + 1 ms) that is echoes {2, 4}, dt = 2 ms. The phase is unwrapped with the
   weighted least-squares DCT solver (`UnwrapDCTi`, mask weights).
2. **Bipolar phase θ0** from echo triplets, `S_n² / (S_{n−1} S_{n+1})`, in which B0 cancels.
3. **Initial phase φ0** from Bydder (2011) eq. 10, `½ arg{(AᴴS)ᵀ Re(AᴴA)⁻¹ (AᴴS)}`; `ph1` holds 2φ0.

Then, after the loop:

- **`RestoreDC`** (inside the unwrap function, every iteration): the DCT solution has zero mean, which loses the global
  phase. The constant is restored as the circular mean of (wrapped − unwrapped) inside the mask.
- **`SelectAlias`** (after the loop and the R2* fit): B0 from a pair 2 ms apart is only known modulo 1/dt = 500 Hz, and
  θ0 from the triplets modulo 0.25 cycles. With ΔTE = 1 ms the two are the same degree of freedom: (B0 − 500 Hz,
  θ0 − 0.25) gives the same signal. The unwraps do not fix either between disconnected objects (the legs), so per object
  (the largest is the reference), on data with phases and decay (R2* clipped to [0, 200]) removed:
  1. **θ0** (`AlignBipolar`, `BipolarPlane`, before `SelectAlias`): θ0 is never unwrapped over the gap. Per object a
     linear phase is fitted to the echo triplets `S_n² / (S_{n−1} S_{n+1})` (slopes from neighbour products of the unit
     triplets `Sign[trip]`, which do not wrap, Q28; offset from the triplets around the object centroid), and the θ0 map is wrapped to within half a cycle of
     it. The triplets hold no B0 and no φ0 (only with equal echo spacing, otherwise this step is skipped with
     `DixonPhase::spacing`, Q29), so this is the absolute θ0 per object (matches the raw triplet θ0 within
     0.01–0.02 on 30 stacks). Why: the true θ0 differs between the legs (right ≈ −0.05, left ≈ +0.07 cycles on this
     scanner), half the 0.25 ambiguity, so unwrapping or aligning across the gap is ill-posed. Anchoring the plane at the
     grid corner instead of the centroid gave the equivalent pair (θ0 + 0.25, B0 − 500 Hz) on one wide object.
  2. **B0 parity** (`AliasResidual`): the water-fat residual (free complex amplitudes) of the even and the odd alias,
     **each minimised per voxel over ±min(0.18 fs, 0.2/dt)** (78 Hz at 3 T; the windows must not overlap). Without that
     refinement the test is wrong when the start B0 is biased: at 3 T the alias (500 Hz) and the fat shift (434 Hz) are
     only 66 Hz apart, so with a 44 Hz bias "swapped fat 22 Hz off" fits better than "water 44 Hz off". One global
     parity from the residual summed over the objects, after aligning the objects to the reference by mean B0 (B0
     differs much less than 500 Hz between the legs).
  3. **B0 alias** within that parity (k ∈ −2…2): the reference takes the smallest mean field.
  History: per-object residual at the start field (ses-005 calf failed); 5.3.0 global alias with mean alignment and a
  common θ0 (Q25: 4 of 15 calves swapped); 11-16 per-object θ0/B0 with plane fits at the midpoint (patchy swaps and
  0.5 pp left-right FF bias in K:\MOTION, Q27).
- T2* from a log fit of the magnitude from the first echo after 0.75 · in-phase period.
- **`GraphCutField`** (`DixonGraphCut`, default 3 = block size in voxels, `False` = off; Q15): chooses per block between
  the water and fat solution of B0, on data with θ0 and decay (R2* clipped to [0, 200]) removed.
  1. Data term: the VARPRO residual `r(f) = c0 + 2 Re Σ c_τ e^(2πi f τ)` (amplitudes projected out with the
     `DixonAmplitudes` matrix, φ0 absorbed). The c_τ are linear in the data, so they are summed exactly over in-plane
     blocks of ds × ds voxels (`BlockSum`), one matrix product per slice.
  2. Per block the residual on a 5 Hz grid of ±min(1.25 fs, 1/(2 ΔTE)) around the block mean B0; two candidates =
     the two deepest local minima at least fs/2 apart (`GraphCutCandidatesC`, parabolic refinement).
  3. Energy: block residual (relative to the median signal energy) plus `min(E_p, E_q) (Δf/fs)²` between 6-connected
     blocks (3D, equal weights; at ds = 3 the blocks are 4.5 mm in-plane vs 6 mm slices). The candidates are sorted on
     field, so with a convex penalty the binary problem is submodular and one minimum cut solves it globally.
  4. Cut with `FindMaximumFlow` + residual-graph reachability. `FindEdgeCut` silently returned an empty cut on
     ~120k nodes, do not use it.
  5. Output per voxel (Q27): the start field moved by the step to the chosen candidate (`b0s`), blended with the block
     field (`cand`) by the fat fraction at the block field, and fully the block field where the two differ by more
     than fs/4 (ramp from fs/8). Reason: the block minimum is biased in lean muscle (≈ −35 Hz in K:\MOTION 069, enough
     for the CallDB IDEAL fit to slide into the glycerol peak and give FF 0.97 patches), while the start field is biased
     in fat (marrow 142: +55…80 Hz, marrow swapped without the cut) and can be far off in steep fields (107 ankle leg:
     +93 Hz, whole leg swapped). Then one Bydder step re-estimates φ0 per voxel.
  Cost on 320 × 320 × 31: ds 2 ≈ 33 s (264k blocks), ds 3 ≈ 11 s, ds 4 ≈ 8 s (≈ 5 s fixed data term). ds 2, 3 and 4
  differ in 0.2% of voxels; λ (smoothness weight) 0.1–10 changed little, so it is fixed at 1.
- φ0 gets one global sign correction (phase of the summed W+F), not a per-voxel one: per voxel it soaks up the B0 fat
  bias and noise.

Known limitation: echoes 2 and 4 are 0.15 cycles apart in fat phase, so B0 in fat starts ≈ 70 Hz off (Q16).

## 4. `DixonReconstruct` (L480) and the IDEAL fit

- Overloads fill missing start maps with 0. Options: §9 function index, usage strings in the file.
- `sel` = requested phases (`DixonPhases`, default R2 and B0 only). **With complex amplitudes
  (`DixonConstrainPhase -> False`, default) φ0 is not fitted** (`fitSel` drops index 4): a common phase can sit in φ0 or
  in the amplitude phases, which makes B singular (condition ≈ 10¹⁶). The φ0 output is then `TotalPhase` = Arg(W+F) at
  TE = 0, so the output structure is unchanged.
- **Constrained mode** (real amplitudes) first runs the complex-amplitude fit and uses its R2, B0, θ and Arg(W+F) as start
  values. Real amplitudes cannot absorb a phase error, and from the `DixonPhase` start (fat-biased B0) the fit diverged
  in fat (18% swaps in the phantom before, 0–2 after).
- `DixonFit` (L677) builds `matC`/`mat` for a phase selection and runs `DixonFitC` either directly (Listable) or with
  `ParallelMap` over slices (`Parallelize`, default True).
- **`DixonFitC`** (L707) per voxel: demodulate, ρ = A⁺ s, residual, B = [Jacobian of ψ · fitted signal, A], solve the
  normal equations with `CholeskySolve` and keep the first `Length[sel]` entries, update. Stop when
  `Total[{1,1,100,100,100}[[sel]] · |Δφ|] < DixonTolerance` (R2 in 1/s, B0 in Hz, phases ×100 in cycles) or after
  `DixonIterations`. The convergence check comes before the update, so the returned ρ/rms belong to the returned φ.
  Compiled with `"InlineExternalDefinitions" -> True`: no `MainEvaluate`, no `CompiledFunctionCall` (CodeStyle.md).
- Output filter (`DixonFilterOutput`, default True): R2 clipped to [1, 200] s⁻¹, field maps median filtered
  (`DixonFilterType`, `DixonFilterSize`), then `DixonFitFC` refits the amplitudes with the final maps. `res` is always
  scaled like the signals.
- Output: `{{watFr, fatFr}, {watSig, fatSig, model params…}, {inph, outph}, {{b0, phb, ph0, phbt}[[sel]], {t2, r2}}, itt,
  res}` (the phase list holds only the selected phases).

## 4b. Echo phase correction and fixed double bond (2026-11-27, in-model field 2026-12-02)

Two options of `DixonReconstruct`, both off by default (output then identical to before, checked with `===` on
MOTION 145 DIXON3 for defaults, BIDS options, BIDS + `DixonFixBonds` and 6 echoes "Fixed"). Background and real-data
results: the MOTION left-right drift study (author's research folder, `drift_report.md`, README step 4, `paper.md`
section C "Physical form of the correction").

- **`DixonPhaseCorrection`** (`True`/`False`, 5.6.0; any other value gives `DixonReconstruct::opt` and counts as `False`). The echo phase the model cannot describe (eddy currents of the
  bipolar readout, ±50 mrad, mirrored between the legs) is fitted as **one smooth quadratic field over the whole mask**,
  with its own coefficients per echo, inside the fit:
  1. a short `DixonFit` (3 iterations) from the start maps;
  2. `DixonPhaseMap` on its FF and B0: low-FF voxels (FF < 0.3, signal above 10% of the 98% quantile,
     `DixonSignalMask`); per voxel the echo phase without B0 and without the water-fat signal of the current FF ("Fixed"
     composition for string fat models), unwrapped along the echoes, projected on the null space of the fitted echo-time
     terms (offset, and B0, θ0, θ1 when selected, from `vec`; with all phases this is {1, t, (−1)^n, (−1)^n t}); weighted
     least squares (√ of the mean |S|² over the echoes, normalised) on the monomial basis {1, x, y, z, x², y², z², xy, xz,
     yz} (`DixonSpatialBasis`), coefficients {10, echo}; the field is evaluated on all mask voxels. No FF regressors (the
     fat is in the model) and no objects (MR fields are continuous; objects stay only for `AlignBipolar`/`SelectAlias`);
  3. the data are multiplied by `Exp[-I field]` and the fit continues from the short-fit maps with `DixonIterations`
     (`itt` is from this fit).
  Skipped with fewer than fitted terms + 2 echoes (`::pcor`, 6 with all phases; checked before the fit, so the output
  equals the option off) or fewer than 240 low-FF voxels (field 0, the fit is still split 3 + `DixonIterations`). Phase terms that are not fitted end up in the field (notebook default R2/B0
  only: 136 mrad rms on 145 DIXON3, against 15.5 with all phases).
- **`DixonGeometry`** (`None`, voxel size `{z, y, x}`, or the 4×4 affine of `ImportNii` "geometry" / `BidsAffine`):
  coordinates of the field, in units of 100. `None`: voxels from the image centre; voxel size: mm from the image centre;
  affine: scanner mm, left-right and anterior-posterior from the isocentre (world origin, the table only moves
  feet-head), feet-head from the stack centre (the table moves the stack to the isocentre; Philips does not allow
  off-centre stacks in feet-head; same assumption as the DTI gradient correction `"Offset"`). The full quadratic basis is
  closed under affine coordinate changes, so the field and the FF are the same for all three (145 DIXON3: max |ΔFF|
  6e-12 for a 10° rotated test affine); only the coefficients differ, and only the affine makes them comparable between
  stacks and sessions. BIDS passes `dixAff`, or `dixVox` when the header has no geometry (data converted before
  029bce3f).
- **Why one global, weighted field** (prototype `scripts/inmodel_test.wls`, variant imGQw, 6 subjects × DIXON3/4): the
  5.5.0 version (linear map per object/leg from a first fit, then a full refit) left a lateral R−L excess in the thigh
  (vastus lateralis); a quadratic per object only shifted the level, an unweighted global field was worse than per leg.
  The |S|²-weighted global quadratic removes the lateral excess (lateral third lower than 5.5.0 in 12/12 stacks,
  lateral − medial ~0), thigh R−L 0.26 → 0.16 pp (towards EPG), lower leg ~0.46 pp (= EPG). Voxels > 5 pp from 5.5.0
  (1.4%) are the noisy skin/air rim, no swaps. Alternating short fits and map updates converge in one round (33 → 2 →
  0.3 mrad), so a single map step is used.
- **Toolbox check** (5.6.0, same 12 stacks, `scripts/toolbox_test.wls`, `data/toolbox_test_*.tsv`): R−L per leg third
  equals imGQw within noise (toolbox − imGQw mean −0.03 pp, sd 0.07, whole leg; no lateral offset), lateral third lower
  than 5.5.0 in 12/12, lateral − medial −0.06 (imGQw +0.04, 5.5.0 +0.33), thigh R−L 0.13, lower leg 0.43 pp; rms
  residual phase within 0.6 mrad of the 2-round prototype; 33–71 s per stack (prototype 54–115 s), 4.7 GB. Worst
  thigh of the 5.5.0 study vs EPG (MOTION 141 DIXON3, 5.5.0 +0.87 pp, EPG −1.24 pp): R−L per third 0.42/0.38/0.57
  (5.5.0 derivative) → 0.29/0.15/0.25 pp, the change is in the left leg. 125 DIXON3 has 8303 voxels > 5 pp from the
  imGQw maps, location not checked (likely the rim, as for imGQw vs 5.5.0).
- **History** (5.5.0, 2026-11-27): `"Linear"`/`"Quadratic"` per object (`DixonObjects`, touching thighs split at
  `FindMiddle`) with FF/FF² nuisance terms, then a full refit. Removed in 5.6.0; 5.5.0 derivatives are not reproducible
  with 5.6.0 (MOTION is rerun). Findings that still hold: subtracting the water-fat signal is needed when muscle FF hardly
  varies (FF regressor only: phantom −0.45 pp); without fixed bonds the free db reacts to leftover phase, so use the two
  options together for "CallDB"/"FitDB"; the full fit after the correction matters (B0 in muscle moves ~−0.2 Hz, thigh FF
  0.5 pp).
- **6 echoes**: BIDS uses the "Fixed" fat model (no free db, `DixonFixBonds` off), the null space has 2 dimensions per
  echo and the correction runs (145 DIXON3 first 6 echoes: 3.7 mrad rms, 18 s for 16 slices). Not validated against EPG.
- **4 echoes with all phases**: some voxels diverge (`Infinity::indet` serially; in parallel the overflow sends
  `DixonFitC` into its slow uncompiled fallback, > 300 s for 2 slices), with or without the correction. Without θ1t
  (`DixonPhases -> {True, True, True, True, False}`) or with R2/B0 only it runs (145 DIXON3 first 4 echoes, 16 slices);
  5 echoes run with all phases. BIDS Dixon-A therefore drops θ1t for 4 echoes and θ1 and θ1t for ≤ 3 echoes (logged, no `phbpt` / `phbp` output, `phbp` is 0 in the precession check). The echo check comes before the fit: a correction skipped for too few echoes gives
  output identical to the option off (only the info is added), no short fit.
- **`DixonFixBonds`** (`True` = `{0.85, {0.2, 0.4}}`). Only for `"CallDB"`/`"FitDB"` (else `::bond`). `DixonFixBond`:
  reference db = median free db where FF > 0.85 and signal is high (fallback 2.62, the "Fixed" value, with < 100
  voxels); amplitudes refitted with db fixed (`DixonFitFC`, final maps); fixed below FF 0.2, free above 0.4, linear blend
  in between (`low = high` is a hard switch). Runs after the correction, as the last step.
- Output: a 7th element `<|"PhaseCorrection" -> {z, echo, y, x} rad, "PhaseCorrectionInfo", "BondFit" -> free db,
  "BondFitInfo"|>`. `"PhaseCorrectionInfo"` is always there with the option on: `"Corrected"`, and `"Reason"` (and
  `"Voxels"`) when skipped, else `"Voxels"`, `"Weights"`, `"Coordinates"` (`"Scanner"`, `"Millimeter"`, `"Voxel"`),
  `"Basis"`, `"Coefficients"` {10, echo} in rad, `"Units"`. `"PhaseCorrection"` only when corrected. BIDS exports
  `phcal`, `dbond` (free), `dbondw` (used), the info in the json key `DixonCorrection`, and logs the voxels and
  coordinates or the reason for skipping.
- Shared helpers: `DixonAmpComplex` (complex species matrix), `DixonAmpMatrix` (real block form),
  `DixonComplexSignal`, `DixonSignalPD` (proton density), `DixonFatFraction`, `DixonSignalMask`, `DixonGeometryType`,
  and `ObjectMasks` (one mask per connected object, used by `AlignBipolar` and `SelectAlias`). `FitGradientMap`
  (GeneralTools, used by `DixonFitPhase`) solves with `LeastSquares` on a numeric monomial basis.

## 5. Other functions

- **`DixonToPercent`** (L842): magnitude discrimination (Liu 2007) in both modes: the minor component is
  1 − major/|W+F|, which can be slightly negative from noise. `clip` only sets the range ({0, 1} or {−0.1, 1.1}). For ROI
  means use `DixonClipFraction -> False`; clipping at 0 biases low FF upward.
- **`SimulateDixonSignal`** (L883): `fr` is the **water** fraction, echo times in s, T2 in s (Q18).
- **`FindInPhaseEchos`** (L906): ranks echo pairs by in-phase-ness, phase difference, echo distance and first echo;
  falls back to `{1, n}` without a phase check.
- **`OptimizeDixonEcho`**: Manipulate with the condition number of the amplitude matrix A only (not the full Jacobian).
- **Unwrapping**: `UnwrapDCT`/`UnwrapDCTi` (least squares, Ghiglia-Romero PCG with DCT preconditioner, zero-mean
  output) are used by `DixonPhase`. `Unwrap`/`UnwrapSplit` (Herráez/Abdul-Rahman quality-guided path) are only used by
  BIDS `Dixon-B`.

## 6. Why water-fat swaps happen (verified on a synthetic phantom)

- **IDEAL is a local Gauss-Newton fit per voxel.** Its capture range is about half the fat shift (≈ ±200 Hz at 3 T).
  Everything depends on the start B0.
- **With ΔTE = 1 ms a 500 Hz B0 error is exactly a sign flip on every other echo**, which the bipolar phase models
  exactly (θ0 = 0.25 cycles plus a φ0 shift). With bipolar terms fitted, IDEAL cannot correct a wrong alias; only
  `DixonPhase` can (θ0 from triplets is B0-free there).
- Before the 2026-11 fixes, `DixonPhase` lost the global B0 offset (zero-mean unwrap): global offsets of 200 Hz gave 35%
  swapped voxels, ≥ 260 Hz about 98%. Now offsets up to 300 Hz, −434 Hz (scanner locked on fat) and a 300 Hz jump
  between the legs all give the correct B0.
- Remaining: isolated voxels (0.2–0.4% in the phantom) at fat/muscle edges from the B0 fat bias (Q16), and local swaps
  inside one object where the field is steep (Q15).

## 7. Known quirks and likely bugs

✔ marks items confirmed with wolframscript on 2026-11-10. Ask the user before fixing any open one.

| # | Where | Issue |
| --- | --- | --- |
| Q1 ✔ | `DixonToPercent` | **Fixed.** The `clip=True` branch used \|F\|/\|W+F\| in water-dominant voxels (the noise-biased estimator, the reverse of Liu): FF 2% read 4%. Both branches now use Liu; `clip` only sets the range. |
| Q2 ✔ | MuscleBids `Dixon-B` start B0 | **Fixed.** Divided by n·ΔTE instead of the first-to-last span (17% low with 6 echoes). Now `Last − First` echo time. |
| Q3 ✔ | usage strings | **Fixed.** Units (s, cycles), defaults (`DixonPrecessions` 1, `DixonTolerance` 1, absolute `DixonMaskThreshold` 0.1), `DixonFixT2` values, output structure, `UnwrapThresh` range, `OptimizeDixonEcho` forms. |
| Q4 ✔ | `DixonPhase` unwrap | **Fixed.** The zero-mean DCT solution lost the global phase; `RestoreDC` restores it. |
| Q5 ✔ | `DixonPhase` B0 alias | **Fixed.** B0 is known modulo 1/dt. `SelectAlias` aligns the objects by mean B0 and picks one global alias by the summed residual. The DC loss (Q4) and the alias were the cause of whole-leg swaps (motion study ses-006 calf: fixed by `RestoreDC`; ses-005 calf, one leg: fixed by the global alias, a per-object choice picked the wrong one). |
| Q6 ✔ | `DixonPhase` φ0 | **Fixed.** The final sign step added Arg to the variable that holds 2φ0 (half correction), and the DC loss removed a constant φ0. Now a global sign on the restored map. |
| Q7 ✔ | `DixonReconstruct` φ0 with complex amplitudes | **Fixed.** Fitting φ0 next to complex amplitudes was singular (PseudoInverse hid it, the φ0 map was arbitrary). φ0 is no longer fitted there; output = Arg(W+F). |
| Q8 ✔ | constrained mode | **Fixed.** Diverged in fat voxels (18% swaps) from the fat-biased start; now starts from the complex-amplitude fit. Relevant for the constrained rows of Froeling 2024 Fig. 7. |
| Q9 ✔ | `DixonFitC` speed | **Fixed.** `PseudoInverse` ran through `MainEvaluate` every iteration. Now an inlined `CholeskySolve`: ~7× faster, same results. A compiled-function call inside it crashed the parallel subkernels; that is why `CholeskySolve` is a plain `Function` (CodeStyle.md). |
| Q10 ✔ | `DixonFitPhase -> True` | **Fixed.** The start-map loop ran over `Length[sel]` instead of all 5 maps, breaking partial phase selections. |
| Q11 ✔ | `DixonFitC` output | **Fixed.** ρ/rms belonged to the φ before the last update. |
| Q12 ✔ | `res` | **Fixed.** Scaled only when the output filter was on. |
| Q13 | output median filter | **Intentional, keep.** The median pulls B0 toward 0 at the mask edge. A background fill (`FillBackground`) was tried and **removed on request**: with the extended BIDS masks the effect is negligible and the fill complicates consistency. Do not re-add. |
| Q14 ✔ | MuscleBids `Dixon-B` | **Fixed.** Did not pass `DixonFieldStrength`, so it always assumed 3 T. Now in `dixOpts`. |
| Q15 ◐ | local swaps | **Partly fixed (2026-11-13).** `GraphCutField` in `DixonPhase` (§3, default on). Motion ses-002 DIXON1: 3% of voxels change FF by > 0.3, mostly in the end slices; the user judged it an improvement, especially in the subcutaneous fat at the edges. Voxel-to-voxel striping finer than a block remains: there the two residual minima are almost equally deep. Original note: inside one leg where B0 is steep (calf end slices, B0 +200…+300 Hz) swaps remain, in old and new code. Needs a spatial method (region growing / graph cut). The ses-005 left calf (fibularis brevis/tertius and FHL ~96% FF) turned out to be a whole-leg alias swap, not a local one; fixed in Q5. Swapped legs also show unrealistic T2*; a post-fit check per object (T2* or FF far off from the other objects) is an option if swaps remain. |
| Q16 | `DixonPhase` B0 in fat | **Open.** Echoes {2, 4} are not exactly in-phase for fat: B0 starts ≈ 70 Hz off in fat. Causes the 0.2–0.4% isolated swaps. |
| Q17 | input shapes | **Open, existing.** `DixonReconstruct` needs 2D/3D images (mask uses `Closing`); single voxels or `{echo, n}` fail. `DixonPhase` hangs on a single 2D image. **Guards added 2026-12-03 (5.6):** all-zero data gives `DixonPhase::empty` and zero maps (before, a cascade through the graph cut ran into the memory limit), `DixonReconstruct::empty` and a numeric output (the 1/0 in `scale` and in `NormDat` of `NormalizeData` are guarded); fewer than 3 echoes gives `DixonPhase::echo` and `$Failed`; echoes that are not ascending skip the graph cut with `DixonPhase::order` (nothing is sorted); `DixonSignalMask` takes its quantile over numeric values only (a non-numeric voxel counts as no signal, the data is not changed). |
| Q18 | `SimulateDixonSignal` | **Kept.** `fr` is the water fraction; usage documents it, behaviour kept for existing notebooks. |
| Q19 | "CallDB" coefficients | **Intentional.** Newer than the paper (16.29 + 0.39 db vs 16.32 + 0.38 db). |
| Q20 ◐ | BIDS settings | **T2 part done (2026-11-14).** BIDS `Dixon-A` now runs `DixonFixT2 -> True` (intrinsic T2 of water and each fat peak fixed to `DixonRelaxivity`, R2' fitted), as in Froeling 2024. Motion study prototype (ses-005/006 thigh and calf, 8 slices): L−R FF 0.84→0.55, 0.46→0.21, 0.60→0.42 pp, residual −13–15%; 1–4% of mask voxels (fat-rich, half on the rim) change FF by > 30 pp, check visually. Exports `t2prime`/`r2prime` (the fit) and an effective `r2star` = R2' + (1−FF)·R2w + FF·R2f (R2f amplitude-weighted over the default `DixonAmplitudes` peaks), `t2star` = 1/`r2star`. T1 correction still off. A bipolar **amplitude** term was tested for Q22 and rejected (wrong sign, worse fit). |
| Q21 | `DixonPrecessions` | **Checked, not auto-set.** `DixonPrecessionCheck` (after the fit) compares the current and the opposite precession sense on a fixed random sample of 20000 voxels above the 0.9 FF quantile: B0 × R2 grid, water-fat model with complex amplitudes, bipolar phase removed. Ratio < 0.9 "ok", > 1.1 warning (`Message`), else "undecided". The BIDS pipeline logs it and writes it to the json (`DixonPrecessionCheck`). Voxel selection was tested on 4 real stacks (original and conjugated): high-FF voxels separate best (worst 0.59 vs 1.70), water voxels carry nothing (≈ 1.0), "brightest" was marginal in the calf (0.93 vs 1.07). Phantom: 0.08 vs 12.3. Final function on the 4 stacks: hip 0.28/0.33 ok, calf 0.52/0.63 ok; conjugated 1.59–3.59, all warned; ~6 s per stack. |
| Q22 ◐ | left-right FF gradient | **Option added (2026-11-27), off by default; in-model global field in 5.6.0 (2026-12-02).** Cause found: unmodelled echo phase from eddy currents of the bipolar readout, absorbed by the free db; `DixonPhaseCorrection` + `DixonFixBonds` (§4b) remove the R12 step and drift on 16 MOTION subjects. 5.5.0 (per leg, linear) left a lateral R−L excess in the thigh; the 5.6.0 \|S\|²-weighted quadratic field over the whole stack removes it (12/12 stacks, toolbox check: lateral − medial −0.06 pp), thigh R−L 0.13 pp, lower leg 0.43 pp (lower leg = EPG; thigh still to be checked against EPG after the MOTION rerun). Original note: The residual left-right FF differences (paper: 0.5–0.64% unconstrained) form a smooth gradient along the readout (left-right). Candidates: odd/even **amplitude** alternation of the bipolar readout (not modelled; Yu 2010 corrects it), coupling of the fitted θ0 with FF. B1 in the T1 correction gives only ±0.16% FF. Chemical-shift displacement (0.31 px per echo, alternating) is an edge effect and does not explain a smooth gradient. Not affected by the Q1–Q12 fixes: motion study ses-005/006, 32 swap-free muscles each, mean Dixon R−L FF −0.54% / −1.00% new vs −0.53% / −0.99% old (left higher in 20/32 and 26/32), while T2-mapping FF of the same muscles gives R−L +0.03% / +0.02% (15/32) and correlates weakly with the Dixon difference. So it is a Dixon bias, not anatomy. Next test: odd/even amplitude map. |
| Q23 ✔ | `Unwrap` family | **Fixed.** Unused Block variables removed. `UnWrapC` merges groups with full-array operations; a union-find version gave identical output but only 7.2 → 6.8 s on two calf stacks (`UnwrapSplit`, 3D), so it was not kept. Used only by `Dixon-B`. |
| Q25 ✔ | `SelectAlias` regression (5.3.0) | **Fixed (2026-11-16).** K:\MOTION, 15 subjects, 5.3.0 vs the July run: a whole calf swapped in MOTION003, 009, 013 and 014 (FF 2–4% → 15–98%, T2* 35–100 ms; EPG FF normal). Not caused by `DixonGraphCut` or `DixonFixT2` (swap identical with both off). Two mechanisms, both from the global alias with mean-B0 alignment (§3): a θ0 quarter-cycle alias in one leg (014, 009, 003; θ0 jump 0.15–0.21 cycles at the gap midpoint), and the residual at the fat-biased start field picking the wrong alias (013). Now per object: θ0 and B0 aligned by plane fits at the midpoint, parity from the field-refined residual. All four stacks fixed. Validation in §8. |
| Q27 ✔ | θ0 per leg, graph cut bias | **Fixed (2026-11-23).** K:\MOTION 161 subjects after the Q25 fix: patchy or whole-leg calf swaps in 019, 023, 026, 029, 063, 064, 084, 106, 128, 129, 137, 142, and a +0.5 pp left-right calf FF bias in the 20–22 Nov runs (EPG FF symmetric). Cause 1: θ0 aligned over the gap, but the legs' true θ0 differ by ≈ 0.13 cycles (half the ambiguity), so one leg ended 0.10–0.21 off; now absolute per object from the triplets (`AlignBipolar`, §3). Cause 2: the graph cut replaced B0 by its block minimum, biased in lean muscle (069, 064 patches); now blended with the start field (§3 `GraphCutField` step 5). 31 stacks all symmetric and clean (§8). |
| Q28 ✔ | θ0 plane slope on the hip | **Fixed (2026-11-25).** K:\MOTION 5.4.0: one side of the hip swapped in 14 stacks (DIXON1 of 054, 056, 065, 068, 081, 089, 097, 099, 116, 126, 143, 149, 157, and 145 DIXON2), θ0 of that side 0.25 off, B0 fine. The legs join in the pelvis, so one `BipolarPlane` spans both sides, and its slopes from neighbour triplet products were weighted by signal⁸: a few bright voxels made the x slope 2× too steep (054: 0.0016 vs 0.0007 cycles per voxel), one side ended beyond the ±0.125 snap. Slopes now from `Sign[trip]` (unit weight). 11 stacks (054, 143, 089, 157, 055 D1; 145, 100 D2; 107, 019 D6; 029, 142 D5) all within 0.03 of the raw triplet θ0 per side, Q27 cases unchanged. |
| Q26 ✔ | BIDS `Dixon-B` single limb | **Fixed (2026-11-23).** `Dixon-B` always used `UnwrapSplit`, which assumes two legs (`FindMiddle`). On arm data (SMA AMC) it warned `FindMiddle::mid` and cut at the middle column, so the two halves of the arm were unwrapped separately (possible 2π step in the start B0). New `Process` key `DixonUnwrapSplit` (default `true`); `false` runs `Unwrap` 3D on the whole volume. |
| Q24 ✔ | BIDS `Dixon-A` | **Fixed (2026-11-12).** `DixonPhase` was called without `DixonFieldStrength`, so the start maps always used 3 T fat frequencies. On 1.5 T data this gave a global water-fat swap (and looked like a precession −1 problem). Now gets `field` from the json. |
| Q29 ✔ | unequal echo spacing | **Guarded (2026-12-03, DX-13).** The triplets cancel B0 only with equal echo spacing (and assume the polarity alternates by echo number, true for one bipolar train). With steps that differ by more than 1 % `DixonPhase` skips `AlignBipolar`, keeps the fitted θ0 and gives `DixonPhase::spacing`. Synthetic 6 echoes with unequal steps: b0 29.5 Hz (true 30), θ0 0.092 cycle (true 0.1). |

## 8. Real-data validation

Motion study (`7_motion_long`, author's data), subject 1, sessions 1 and 6, stacks DIXON1 (hip) and DIXON6 (calf),
Dixon-A settings, new code against the existing derivatives:

- ses-006 calf: old output had the **whole left leg swapped**; new output correct (both legs B0 ≈ −150 Hz), except the
  end slice (Q15).
- Hips and ses-001 calf: practically identical to old (median B0 difference 0 Hz, 85–96% of voxels within 10 Hz); the
  rest is the noise rim of the extended mask.
- B0 spans about −100 … +300 Hz across each stack (shim), which is the range where the old code failed.

Q25 validation (2026-11-16, K:\MOTION ses-001, BIDS settings, scripts were in the session scratchpad): new `DixonPhase`
against the saved 5.3.0 start maps on DIXON3/5/6 of subjects 001–015 (42 stacks): 37 identical, the 4 swapped calves
fixed (both legs FF 11–27%, θ0 with the normal left-right sign), 008 DIXON6 one leg B0 +818 → −178 Hz (a 1000 Hz alias,
same FF). 7_motion_long sub-MOTION001 ses-001/005/006 calf identical (the Q5 cases stay fixed). MOTION140 hip (full
swap in the old code) and MOTION021 knee (DIXON4, mess in the April 2025 output) are correct in 5.3.0 and unchanged.

Q27 validation (2026-11-23, one stack at a time, `DixonGraphCut` 3, `DixonFixT2` True, CallDB): per leg median FF,
share FF > 0.5, mean B0 and θ0 against the raw triplet θ0. All 31 stacks left-right symmetric and visually clean:
K:\MOTION 003, 009, 013, 014 (Q25 cases), 019 D5/D6, 023 D4/D5, 026 D6, 029 D5, 050 D6, 063 D5/D6, 064 D5/D6, 069 D5,
084 D5/D6, 100 D2 (one object, thighs touching), 103 D5, 104 D6, 106 D5/D6, 107 D6, 116 D6, 128 D5/D6, 129 D5/D6,
130 D6, 137 D5/D6, 142 D5/D6, and 7_motion_long sub-001 ses-005/006 DIXON6. θ0 within 0.01–0.03 of raw (except the
single-object 100 D2, where the raw mean is not a fair reference). Graph cut on vs off before the blend: off swaps the
142 tibia marrow, on gave patches in 069/064 muscle; the blend fixes both and 107.

## 9. Recipes

**Synthetic phantom.** Two discs (legs), subcutaneous fat ring (FF 0.92), muscle (0.03), marrow (0.95); smooth B0 plus
a global offset; φ0 = 0.15 cycles; θ0 left-right gradient; R2 40 s⁻¹; noise 1%; echoes `(1.24 + Range[0, 9])/1000.`.
Signal per echo `msk Exp[-40 t + 2πi(φ0 + B0 t + (−1)^e θ0)] ((1 − FF) + FF fatBasis[t])` with `fatBasis` from
`GenerateAmps["Fixed"]` normalised. Layout for `DixonPhase`/`DixonReconstruct`: `{z, echo, y, x}`. Score: median B0
error and voxels with |FF − true| > 0.4 (swaps).

**Light tests** (64 GB machine, the user often runs parallel kernels; see the memory notes):

- One kernel, `Parallelize -> False`, 2–4 slices. A phantom check takes seconds.
- Anything that goes through `ParallelMap`/`DistributeDefinitions`: also run once with `LaunchKernels[2]` and
  `CloseKernels[]` (Q9 crashed only there).
- Old against new in one kernel: run, then `Unprotect["QMRITools`DixonTools`*"]` and `Get` the HEAD version of the
  file (from `git show HEAD:...`), run again. Without `Unprotect` the reload silently fails.
- Check compiled code with `CompilePrint`: no `MainEvaluate`, no `CompiledFunctionCall`.
- Wrong precession sign = conjugated data (imag → −imag), a free test case on real data.

## 10. Function index

| Function | Line | Role |
| --- | --- | --- |
| `DixonPhase` | L242 | start maps (B0, T2*, φ0, θ0) |
| `RestoreDC`, `AlignBipolar`, `BipolarPlane`, `SelectAlias`, `AliasResidual` | L416– | constant after unwrap; absolute θ0 per object from the triplets; one global B0 alias (objects aligned by mean B0, field-refined residual parity) |
| `GraphCutField` | L450 | graph cut start B0 (Q15), helpers `BlockSum`, `EdgeParts` (also used by `AlignBipolar`), `GraphCutCandidatesC` |
| `ApplyPhase`, `DotAc` | L396, L405 | compiled helpers of `DixonPhase` |
| `FixDixonFlips`, `FindComplexFlips` | L418 | 180° volume flips (commented out in the BIDS pipeline) |
| `DixonReconstruct` | L480 | IDEAL reconstruction and outputs |
| `DixonFit`, `TotalPhase` | L677, L691 | serial/parallel fit call; Arg(W+F) in cycles |
| `DixonPhaseMap`, `DixonGeometryType`, `DixonSpatialBasis`, `DixonFixBond` | L1081– | echo phase field (coordinates, quadratic basis) and fixed double bond (§4b) |
| `DixonAmpComplex`, `DixonAmpMatrix`, `DixonComplexSignal`, `DixonSignalPD`, `DixonFatFraction`, `DixonSignalMask` | L1075–, L1230– | shared helpers: species matrices, complex signals, proton density, fat fraction, signal mask |
| `ObjectMasks` | L468 | one mask per connected object (`AlignBipolar`, `SelectAlias`) |
| `InOutPhase`, `DixonFitC`, `DixonFitFC` | L698, L707, L760 | compiled: in/out phase, IDEAL loop, amplitude refit |
| `GenerateAmps` | L792 | fat model basis from strings or amplitudes |
| `DixonToPercent` | L842 | fractions with magnitude discrimination |
| `DixonPrecessionCheck` | L893 | precession-sense check after the fit (Q21) |
| `SimulateDixonSignal`, `FindInPhaseEchos` | L883, L906 | simulation; echo pair for B0 |
| `Wrap`, `UnwrapList`, `Unwrap`, `UnwrapSplit` | L946– | quality-guided unwrapping (`Dixon-B`) |
| `UnwrapDCT`, `UnwrapDCTi`, `MakeWeights`, `MaskWeights`, `SolvePoisson` | L1283– | least-squares DCT unwrapping |
| `OptimizeDixonEcho` | L1442 | echo-time condition number explorer |
