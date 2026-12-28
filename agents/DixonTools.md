# DixonTools: agent guide

Map of [QMRITools/Kernel/DixonTools.wl](../QMRITools/Kernel/DixonTools.wl): chemical-shift-encoded water-fat
separation. It covers the field-map initialisation (`DixonPhase`), the IDEAL fit with a multi-peak or
composition-based fat model (`DixonReconstruct`), fat fractions, simulation, echo-time optimisation and unwrapping. Read
this before changing that file. Code state: 5.6.0. Find functions with a grep for `^Name\[`.

- Index: [AGENTS.md](../AGENTS.md). Style: [CodeStyle.md](CodeStyle.md). Units: [DataConventions.md](DataConventions.md)
  §6. Main consumer: `BidsProcessDixon` ([MuscleBidsTools.md](MuscleBidsTools.md) §7.3).
- Method: Froeling & Heskamp, NMR Biomed 2024, 10.1002/nbm.5217 (fat models, constrained vs unconstrained phase). The
  code has changed since (Q19, Q20, §5b).
- `CholeskySolve` (used in `DixonFitC`) is in GeneralTools, `T2Fit` in RelaxometryTools, `PCADeNoise` in DenoiseTools.
- Validation data and scripts are with the author, not in this repo.

---

## 1. Rules

- **Echo times in seconds**, B0 in Hz, θ0 and φ0 in cycles, θ1 in Hz (§3).
- A wrong B0 or θ0 alias is a water-fat swap that the fit cannot repair; only `DixonPhase` can (§7). Rerun the regression
  stacks (§11) after changing `DixonPhase`.
- With complex amplitudes φ0 is not fitted: the fit would be singular (§5).
- Echoes without alternating readout direction (one echo per acquisition) need `DixonBipolar -> False` (§4).
- `DixonPhaseCorrection`, `DixonFixBonds` and `DixonFatShift` are off by default, and off must stay identical (`===`) to
  the code without them (§5b, §5c). Use the first two together for "CallDB"/"FitDB".
- The echo phase is one smooth field over the whole mask, never per leg or object (§5b).
- Do not use `FindEdgeCut` (silently returns an empty cut, §4) and do not re-add `FillBackground` before the median
  filter (Q13).
- `DixonFitC` must compile without `MainEvaluate` and `CompiledFunctionCall`; test the parallel path too (§8).
- Fit Dixon on its own data (user decision). Other contrasts (EPG) are for comparison only.

## 2. The pipeline (BIDS `Dixon-A`, raw complex echoes)

```text
real, imag {z, echo, y, x}
  → background mask (Mask 15, MaskComponents -> 2, dilation 1) → PCADeNoise (complex, patch, kernel 5)
  → FixDixonFlips    : echoes with a 180° phase flip multiplied by −1, whole volume and per body part (§6)
  → DixonPhase       : start maps {b0, t2star, phi0, phib} + echoes used, graph cut (§4)
  → DixonReconstruct : IDEAL per voxel, "CallDB" (>6 echoes) or "Fixed" (§5); BIDS drops phbpt at ≤ 4, phbp at ≤ 3 echoes
       → optional echo phase correction (DixonPhaseCorrection, §5b)
       → optional fat frequency shift (DixonFatShift, §5c)
       → DixonFit/DixonFitC (complex amplitudes; constrained mode: two stages)
       → φ0 = Arg(W+F), R2 clip, optional median filter field maps (DixonFilterOutput), DixonFitFC refit
       → optional fixed double bond in low-fat voxels (DixonFixBonds)
       → in/out-phase images, proton density, DixonToPercent
  → DixonPrecessionCheck on the fitted FF (log + json) (Q21)
```

One stack (320 × 320 × 31, 10 echoes, 3 T) takes ~2 min (denoise 25–55 s, `DixonPhase` 20–40 s, reconstruct 20–30 s
parallel, 33–71 s with phase correction), peak ~4.5 GB.

## 3. Signal model, conventions and units

`S(t_n) = exp(ψ(t_n)) · Σ_species ρ_s A_s(t_n)`, `ψ(t) = −R2'·t + 2πi(B0·t + θ0·(−1)^n + φ0 + θ1·(−1)^n·t)` (Froeling
2024 eq. 7).

| `DixonPhases` index | Symbol | Unit | BIDS output |
| --- | --- | --- | --- |
| 1 R2 (R2* or R2' with `DixonFixT2`) | R2' | 1/s | `r2star`, `t2star` (s) |
| 2 B0 | B0 | Hz | `b0` |
| 3 bipolar phase | θ0 | cycles | `phbp` |
| 4 initial phase | φ0 | cycles | `phi` |
| 5 bipolar phase drift | θ1 | Hz | `phbpt` |

- **Echo times in seconds.** Frequencies `γ · B · ppm` Hz, water at 0 (`dixFreq` = ppm − 4.7). `DixonPrecessions`
  (default +1) sets the rotation sense of fat; vendor dependent, not detected (Q21).
- `n` runs from 1, so echo 1 has bipolar sign −1 (`vp = (-1)^Range[ne]` in both `DixonPhase` and `DixonReconstruct`).
- `matA` columns: water, then fat basis. Complex amplitudes in real block form `[[Re A, −Im A], [Im A, Re A]]`
  (`matAc`); constrained as `Join[Re A, Im A]`. `matC` (complex) demodulates; `mat` (real, stacked) times `sol`/`solR`
  gives the Jacobian columns of ψ. With `matA` that is IDEAL matrix B (Yu 2007 A.4/A.5), built for the selected phases.
- **Fat models (`GenerateAmps`)**: 10 peaks of `dixFreq`, Hamilton proton counts
  `{9, 6(cl−4)−8db+2idb, 6, 4(db−idb), 6, 2idb, 2, 2, 1, 2db}`, total `6cl − 2db + 2`. A string model gives a linear
  basis: water column (amplitude `Round[100/(nVar+1)]`, conditioning only), constant fat column, one column per free
  variable. "Fixed" = {17.31, 2.62, 0.46}; "CallDB" = cl = 16.29 + 0.39 db, idb = −0.73 + 0.45 db. An amplitude matrix
  instead gives the classic fixed multi-peak model (`dixAmp`). Water and fat are converted to proton density with the
  model's proton count; extra signals (`dbond`) are ratios to fat.

## 4. `DixonPhase`: start maps

Returns `{{b0 (Hz), t2star (s), phi0 (cycles), phib (cycles)}, {e1, e2, n}}`. Loop (`MaxIterations` 15), each estimate
removed before the next:

1. **B0** from the phase difference of echoes `e1, e2` (`FindInPhaseEchos`; for example TE 1.24 + 1 ms: echoes
   {2, 4}, dt 2 ms), unwrapped with weighted least-squares DCT (`UnwrapDCTi`).
2. **θ0** from echo triplets `S_n² / (S_{n−1} S_{n+1})` (B0 cancels).
3. **φ0** from Bydder 2011 eq. 10; `ph1` holds 2φ0.

- **`RestoreDC`** (in the unwrap, every iteration): the DCT solution has zero mean; restore the constant as the
  circular mean of (wrapped − unwrapped) in the mask.
- **Aliases.** B0 from a 2 ms pair is known modulo 500 Hz, θ0 modulo 0.25 cycles, and with ΔTE = 1 ms
  (B0 − 500 Hz, θ0 − 0.25) is the same signal. Unwraps do not fix either between disconnected objects (legs). Per object
  (largest = reference), on data with phases and decay (R2* clipped [0, 200]) removed:
  1. **θ0 absolute per object** (`AlignBipolar`, `BipolarPlane`): a linear phase fitted to the triplets per object
     (slopes from neighbour products of the **unit** triplets `Sign[trip]`, Q28; offset from triplets around the
     **centroid**; a corner anchor gave the equivalent alias pair). The θ0 map is wrapped to within half a cycle of it.
     Needed because the legs' true θ0 differ by about half the ambiguity, so aligning across the gap is ill-posed (Q27).
     Only with equal echo spacing, else skipped with `DixonPhase::spacing` (Q29).
  2. **B0 alias class** (`AliasResidual`): with the two echoes N steps apart there are N different aliases (at least 2 are
     tested; N = 2 for ΔTE 1 ms and echoes {2, 4}, 3 for the clinical 6-echo scans). Water-fat residual of each, **minimised
     per voxel over ±min(0.18 fs, 0.2/dt)** (non-overlapping windows). Without that refinement a biased start B0 picks the wrong one
     (at 3 T alias 500 Hz and fat shift 434 Hz are 66 Hz apart). One global class from the residual summed over
     objects, after aligning objects by mean B0.
  3. **B0 alias** within the class (k ∈ −N…N): the reference takes the smallest mean field.
- T2* from a log fit of the magnitude from the first echo after 0.75 · in-phase period.
- **`GraphCutField`** (`DixonGraphCut`, default 3 = block size, `False` = off; Q15), on data with θ0 and decay removed:
  1. Data term: VARPRO residual `r(f) = c0 + 2 Re Σ c_τ e^(2πi f τ)` (amplitudes projected out, φ0 absorbed); the c_τ
     are linear in the data, so summed exactly over ds × ds in-plane blocks (`BlockSum`).
  2. Per block residual on a 5 Hz grid of ±min(1.25 fs, 1/(2 ΔTE)) around the block mean B0; two candidates = the two
     deepest minima ≥ fs/2 apart (`GraphCutCandidatesC`, parabolic refinement).
  3. Energy: block residual (relative to median signal energy) + `min(E_p, E_q) (Δf/fs)²` between 6-connected blocks.
     Candidates sorted on field + convex penalty → submodular, one min cut is globally optimal. λ fixed at 1 (0.1–10
     changed little); ds 2/3/4 differ in 0.2% of voxels (ds 3 ≈ 11 s).
  4. Cut with `FindMaximumFlow` + residual reachability. **`FindEdgeCut` silently returned an empty cut on ~120k nodes;
     do not use it.**
  5. Per voxel (Q27): start field moved by the step to the chosen candidate, blended with the block field by the FF at
     the block field, fully the block field where they differ by > fs/4 (ramp from fs/8). The block minimum is biased
     in lean muscle (IDEAL slides into the glycerol peak, FF 0.97 patches), the start field in fat and steep fields;
     the blend handles both. Then one Bydder step re-estimates φ0.
- **`DixonBipolar -> False`** leaves θ0 out: no bipolar step, no `AlignBipolar`, `phib` is 0. For echoes with the same
  readout direction, e.g. every echo its own acquisition. With θ0 free, (B0 − fs/2, θ0 − 0.25) is the same signal, and at
  ΔTE 0.76 ms (fs/2 = 658 Hz) that false field is only 224 Hz from a water-fat swap, so parts of a leg swap. BIDS also
  leaves θ0 out of the IDEAL fit. With 4 echoes θ0 and FF are nearly the same phase pattern: a θ0 of 13 mrad is about
  1 pp FF in lean muscle.
- φ0 gets one **global** sign correction (phase of summed W+F); per voxel it soaks up the B0 fat bias and noise.
- Known limitation: echoes 2 and 4 are 0.15 cycles apart in fat phase, so B0 in fat starts ≈ 70 Hz off (Q16).

## 5. `DixonReconstruct` and the IDEAL fit

- Overloads fill missing start maps with 0. Options and outputs: usage strings.
- `sel` = requested phases (`DixonPhases`, default R2 and B0). **With complex amplitudes (`DixonConstrainPhase ->
  False`, default) φ0 is not fitted** (`fitSel` drops index 4): it would sit in φ0 or in the amplitude phases, B is
  singular. φ0 output = `TotalPhase` = Arg(W+F) at TE 0.
- **Constrained mode** (real amplitudes) first runs the complex fit and starts from its R2, B0, θ and Arg(W+F); from
  the fat-biased `DixonPhase` start it diverged in fat.
- `DixonFit` builds `matC`/`mat` and runs `DixonFitC` directly (Listable) or `ParallelMap` over slices (`Parallelize`).
- **`DixonFitC`** per voxel: demodulate, ρ = A⁺ s, residual, B = [Jacobian of ψ · signal, A], normal equations via
  `CholeskySolve`, keep the first `Length[sel]`, update. Stop when `Total[{1,1,100,100,100}[[sel]] · |Δφ|] <
  DixonTolerance` or `DixonIterations`. The check comes **before** the update, so ρ/rms belong to the returned φ.
  Compiled with `"InlineExternalDefinitions" -> True`: no `MainEvaluate`, no `CompiledFunctionCall` (CodeStyle.md §10).
- After the fit, always: R2 clipped [1, 200] and `DixonFitFC` refits amplitudes. With `DixonFilterOutput` (default False, Q37)
  the field maps are median filtered in between (`DixonFilterType`, `DixonFilterSize`); only then `DixonFitPhase` fits the
  output phase maps. `res` always scaled like the signals.
- Output: `{{watFr, fatFr}, {watSig, fatSig, model params…}, {inph, outph}, {{b0, phb, ph0, phbt}[[sel]], {t2, r2}},
  itt, res}`, plus a 7th element with §5b options.

## 5b. Echo phase correction and fixed double bond

Both off by default; off gives output identical (`===`) to the code without them.

- **`DixonPhaseCorrection`** (`True`/`False`/`1`/`2`/`3`; the number is the order of the field, `True` = 2; other
  values `DixonReconstruct::opt`, count as False). The echo phase the
  model cannot describe (eddy currents of the bipolar readout, ±50 mrad, mirrored between legs) is fitted as **one
  smooth quadratic field over the whole mask, own coefficients per echo**, inside the fit:
  1. a short `DixonFit` (3 iterations) from the start maps;
  2. `DixonPhaseMap`: low-FF voxels (FF < 0.3, signal > 10% of the 98% quantile, `DixonSignalMask`); per voxel the
     echo phase without B0 and without the water-fat signal of the current FF ("Fixed" composition for string models),
     unwrapped along echoes, projected on the null space of the fitted echo-time terms (offset, and B0, θ0, θ1 when
     selected); |S|²-weighted least squares on {1, x, y, z, x², y², z², xy, xz, yz} (`DixonSpatialBasis`; order 1 keeps the first 4,
     order 3 adds the 10 cubic monomials), coefficients {4 | 10 | 20, echo}; only voxels with a misfit phase < 0.1 rad
     (rms of the projected phase over the remaining degrees of freedom); evaluated on all mask voxels. No FF regressors, no objects (fields are continuous);
  3. data × `Exp[-I field]`, fit continues from the short-fit maps with `DixonIterations`.
  - Skipped (checked before the fit, output = option off plus info) with fewer than fitted terms + 2 echoes (`::pcor`,
    6 with all phases) or too little lean muscle (field 0): the voxels that fit the model are < 240 or
    < 5% of the body (`BodyFraction`, body = `DixonSignalMask`; low so that knee and ankle stacks are corrected). Phase terms that are not fitted end up in the field.
  - **Why one global weighted quadratic**: per-object (5.5.0, linear, then refit; removed in 5.6.0, not reproducible)
    left a lateral R−L FF excess in the thigh; quadratic per object only shifted the level; unweighted global was worse.
    The weighted global field removed the excess (12/12 stacks) and brought thigh R−L 0.26 → ~0.15 pp, lower leg ≈ EPG.
    Without the fat shift the field is estimated once; with it three times (§5c). Still useful from 5.5.0: subtracting the water-fat
    signal is needed; without fixed bonds the free db absorbs leftover phase, so use both options together for
    "CallDB"/"FitDB"; the full refit after correction matters.
  - Order 3: the residual after the quadratic field in the author's data has a small reproducible x³ (left-right) part; the y/z cubic
    terms trade with the quadratic ones over the short AP/FH extent. The field is fitted on muscle and applied to the
    whole mask, so a cubic extrapolates further into the subcutaneous fat edge. Opt-in, not validated against EPG.
  - 6 echoes: BIDS uses "Fixed" (no free db, `DixonFixBonds` off), the correction runs; not validated against EPG.
  - 4 echoes with all phases: some voxels diverge (`Infinity::indet`; in parallel `DixonFitC` falls back to slow
    uncompiled code, > 300 s for 2 slices). Without θ1t or with R2/B0 only it runs; 5 echoes run with all phases.
- **`DixonGeometry`** (`None`, voxel size `{z, y, x}`, or the 4×4 affine of `ImportNii` "geometry"/`BidsAffine`):
  field coordinates in units of 100. `None`: voxels from the image centre; voxel size: mm from the centre; affine:
  scanner mm, LR and AP from the isocentre, feet-head from the stack centre (table moves the stack to the isocentre; same
  assumption as the DTI `"Offset"`). The polynomial basis of each order is closed under affine changes, so field and FF are identical
  for all three (checked to 6e-12); only the coefficients differ, and only the affine makes them comparable between
  stacks.
- **`DixonFixBonds`** (`True` = `{0.85, {0.2, 0.4}}`; only for "CallDB"/"FitDB", else `::bond`). `DixonFixBond`:
  reference db = median free db where FF > 0.85 and signal high (fallback 2.62 with < 100 voxels); amplitudes refitted
  with db fixed below FF 0.2, free above 0.4, linear blend between. Runs last.
- 7th output element `<|"PhaseCorrection" -> {z, echo, y, x} rad, "PhaseCorrectionInfo", "BondFit", "BondFitInfo"|>`.
  `PhaseCorrectionInfo` always present with the option on: `Corrected`, `Reason`/`Voxels`/`BodyFraction` when skipped, else `Voxels`, `BodyFraction`,
  `Weights`, `Coordinates` (`Scanner`/`Millimeter`/`Voxel`), `Basis`, `Coefficients` (rad), `Units`. BIDS exports
  `phcal`, `dbond`, `dbondw`, json `DixonCorrection`.
- Shared helpers: `DixonAmpComplex`, `DixonAmpMatrix`, `DixonComplexSignal`, `DixonSignalPD`, `DixonFatFraction`,
  `DixonSignalMask` (also `FindComplexFlips`), `DixonGeometryType`, `ObjectMasks` (`AlignBipolar`, `SelectAlias`). `FitGradientMap`
  (GeneralTools) solves with `LeastSquares` on a monomial basis.

## 5c. Fat frequency shift (`DixonFatShift`)

Off by default. The susceptibility of fat shifts its frequency relative to water, depending on the fibre angle to B0
(Baudin, 10.1002/mrm.70565; about −0.1 to +0.2 ppm). The shift Δ sits on the fat columns of A only:
`S = Exp[ψ] (W a_w + F a_f Exp[2πi Δ t])`. Without it Δ ends up in the free db, the fat-water start phase and FF.

1. Short `DixonFit` (3 iterations, no shift), shared with the echo phase correction. Gives the start maps, the first FF and B0
   and, when the model fits only db, the reference db (`DixonReferenceBond`). All later fits start from these maps.
2. With `DixonPhaseCorrection`: the field from the uncorrected data (`DixonPhaseMap`, with the last FF, B0 and Δ in its
   water-fat signal), then removed from the data.
3. `DixonFit` with Δ fitted per voxel (mode 2, limit ±0.5 ppm) and db fixed to the reference; other fat models are used as they
   are. Gives the FF and B0 for the next pass.
4. `DixonSmoothShift`, in-plane: weighted least squares over all mask voxels of a slice, Σ w (Δs − Δ)² + 0.01 Σ (difference
   between neighbours)², with w = (FF (1−FF))² · signal², 0 at the fit limit. Voxels that measure Δ well keep it, the rest is
   filled in from the surroundings. A small constant (1e-5) pulls Δ to 0 where nothing in the slice measures it.
5. With `DixonPhaseCorrection` steps 2-4 run three times (`nPass`), without it once. If the field cannot be estimated (§5b) the
   loop stops after that pass; the result is then that of the option off.
6. Full `DixonFit` from the maps of step 1, with Δ fixed (mode 1). `DixonFitFC` and `DixonFixBond` use the same Δ.

- Output `"FatShift"` in ppm in the 7th element, positive towards water; BIDS key `DixonFatShift`, map `fatsh`. In lean muscle and pure fat it is filled in, not
  measured: the noise per voxel is ~0.2 ppm at 5% FF, 0.05 at 20%, 0.02 at 50% (10 echoes, SNR 40).
- `DixonFitC` has one body with a switch (`mode` 0 off, 1 fixed, 2 fitted); mode 0 costs nothing measurable. With Δ the
  matrix differs per voxel, so ρ comes from `CholeskySolve` instead of `matAi`. The last output is always Δ in Hz.
- **Why three passes, field first**: a field estimated without Δ takes up part of it, and Δ fitted without the field takes
  up part of the field. Phantom, mostly with fields measured in vivo, muscle FF 2.5–25%, largest muscle FF error (pp) /
  water error (%): no Δ 1.9 / 2.1; one pass 1.2 / 1.4 (90 cases, Δ −0.08 to 0.12 ppm); three passes 0.08 / 0.25 (60 cases, Δ 0 or
  0.12/0.08 ppm per leg, true db 2.62 and 3.0; the water error is ≤ 0.07 up to 10% FF, 0.25 at 20%). At 20–40% FF three passes
  are not fully converged (up to 30% FF within ~0.15 pp and water ~−0.4%; at 40% −0.35 pp and −2% in one leg). Starting with Δ is worse: after one pass it gives a left-right difference in Δ that is not there. Δ first looks
  better with only a smooth t² eddy field, so test the order with a measured field.
- **Why FF and B0 come from the shift fit**: simpler, no extra short fit with free db per pass, and as good in the phantom. The
  left-right FF difference in vivo is not an argument, the true difference is unknown.
- **Limit**: Δ needs fat. In 2.5% FF muscle without fattier voxels about 75–80% of Δ is found with the
  loop at normal noise (0.7% of the signal) and 60% at double noise, muscle FF error up to −0.06 and −0.15 pp.
- **Why no Gaussian kernel for the smoothing**: a weighted Gaussian (radius 2 going over to 4) left blobs of the kernel size and false
  spots in marrow, and found less of Δ in lean muscle (65% and 20% in the case above). Hidden voxels in vivo are predicted 5–7% better
  with the penalty; a weight of 0.005–0.01 predicts best, higher smooths too much. Connecting the slices does not help (6–8 mm slices).
  Bright bands in marrow near a joint are measured, not filled in. Mean muscle FF in vivo changes < 0.03 pp.
- **Why step 6 does not start from step 3**: in nearly pure fat the shift is not determined, so B0 drifts with it and the
  final fit swaps. Only the shift, FF and B0 of step 3 are used, FF and B0 only for the field (Q35).
- **Why db is fixed in step 3**: free db and Δ trade off, the shift gets noisier and lower. **Why separate start
  phases**: one shared phase is less noisy in theory, but swaps in pure fat pulled the smoothed shift down in vivo.
- Fewer than 6 echoes: skipped (`::shift`). 6 echoes with 1 ms spacing are poor (noise ~3x that of 10), 1.5 ms is better.
- Reconstruction takes ~2.4x as long as without corrections, ~6x together with `DixonPhaseCorrection` (~3x the time of only that
  correction).
- Fatty muscle (one patient, hip and thigh, 1.5 T, 6 echoes, 1.6 ms spacing): residual 11-31% lower at 20-75% FF,
  13-45% higher above 85% FF, median FF change below 0.5 pp, fat-water start phase 0.2-0.3 -> 0.07-0.12 rad. Median
  shift +0.07 ppm in the hip, +0.16 ppm in the thigh. It does not repair swaps: there the shift is meaningless and the
  residual goes up. Reconstruction took ~3x as long. Not validated against EPG.

## 6. Other functions

- **`DixonToPercent`**: magnitude discrimination (Liu 2007) in both modes, minor = 1 − major/|W+F| (can be slightly
  negative). `clip` only sets the range. For ROI means use `DixonClipFraction -> False`.
- **`FixDixonFlips`**: Philips sometimes reconstructs single echoes with the phase 180° off: the whole volume or one
  leg only, all tissues, normal magnitude, also the first echo or two echoes. The fit cannot describe it and FF is wrong there.
  `FixDixonFlips` first corrects the whole volume, then checks every separate part of the mask (`ObjectMasks`, at least 5% of the
  mask) on the corrected data. Echoes: one list, or one list per part when the parts differ.
  `FindComplexFlips` uses the mean unit triplet T_n = `S_n² / (S_{n−1} S_{n+1})` (B0 cancels, a flip of echo n
  changes the sign of T_{n−1} and T_{n+1}) and T_n T_{n+1}, in which the bipolar phase cancels too. The products give the
  sign pattern, the triplets the overall sign. Nothing is changed when all products are positive or one is unclear
  (|Re| < 0.2). Needs ≥ 4 equally spaced echoes. Flipping all odd or all even echoes is the θ0 alias, so it is not a flip.
  Between body parts that alias does matter: {2, 5} instead of {4, 5, 6} in one leg is a B0 jump of 1/(2 ΔTE) between the legs, and
  `SelectAlias`, which takes one alias class for all objects, then swaps the good leg. So a part with flips also gets its even
  echoes flipped when its mean phase step between echoes is opposite to that of the parts without flips.
- **`SimulateDixonSignal`**: `fr` is the **water** fraction, TE and T2 in s (Q18).
- **`FindInPhaseEchos`**: ranks pairs by in-phase-ness, phase difference, distance, first echo; fallback `{1, n}`.
- **`OptimizeDixonEcho`**: Manipulate with the condition number of A only.
- **Unwrapping**: `UnwrapDCT`/`UnwrapDCTi` (least squares, PCG with DCT preconditioner, zero mean) in `DixonPhase`;
  `Unwrap`/`UnwrapSplit` (quality-guided) only in BIDS `Dixon-B`.

## 7. Why water-fat swaps happen

- IDEAL is a local Gauss-Newton fit; capture range ≈ half the fat shift (±200 Hz at 3 T). Everything depends on the
  start B0.
- **With ΔTE = 1 ms a 500 Hz B0 error is a sign flip on every other echo**, which the bipolar phase models exactly. With
  bipolar terms fitted, IDEAL cannot fix a wrong alias; only `DixonPhase` can.
- Whole-leg swaps came from the lost DC (Q4) and alias selection (Q5, Q25, Q27, Q28, Q34). Phantom: offsets to 300 Hz,
  −434 Hz (locked on fat) and a 300 Hz jump between legs all give the correct B0.
- Remaining: isolated voxels (0.2–0.4%) at fat/muscle edges (Q16) and sub-block striping where two minima are equally
  deep (Q15).

## 8. Recipes

**Synthetic phantom.** Two discs (legs), subcutaneous fat ring (FF 0.92), muscle (0.03), marrow (0.95); smooth B0 plus
a global offset; φ0 0.15 cycles; θ0 left-right gradient; R2 40 s⁻¹; noise 1%; echoes `(1.24 + Range[0, 9])/1000.`.
Signal `msk Exp[-40 t + 2πi(φ0 + B0 t + (−1)^e θ0)] ((1 − FF) + FF fatBasis[t])`, `fatBasis` from
`GenerateAmps["Fixed"]` normalised, layout `{z, echo, y, x}`. Score: median B0 error and voxels with |FF − true| > 0.4.

**Light tests** (limits: CodeStyle.md §12):

- One kernel, `Parallelize -> False`, 2–4 slices.
- Anything through `ParallelMap`/`DistributeDefinitions`: also once with `LaunchKernels[2]` (Q9 crashed only there).
- Old vs new in one kernel: run, `Unprotect["QMRITools`DixonTools`*"]`, `Get` the HEAD file (`git show HEAD:...`), run
  again. Without `Unprotect` the reload silently fails.
- `CompilePrint`: no `MainEvaluate`, no `CompiledFunctionCall`.

## 9. Function index

| Functions | Role |
| --- | --- |
| `DixonPhase`, `ApplyPhase`, `DotAc` | start maps; compiled helpers |
| `RestoreDC`, `AlignBipolar`, `BipolarPlane`, `SelectAlias`, `AliasResidual`, `ObjectMasks` | DC restore, θ0 per object, B0 alias (§4) |
| `GraphCutField`, `BlockSum`, `EdgeParts`, `GraphCutCandidatesC` | graph cut start B0 |
| `FixDixonFlips`, `FindComplexFlips` | 180° echo flips (§6) |
| `DixonReconstruct`, `DixonFit`, `TotalPhase`, `InOutPhase`, `DixonFitC`, `DixonFitFC` | IDEAL fit |
| `DixonPhaseMap`, `DixonGeometryType`, `DixonSpatialBasis`, `DixonFixBond`, `DixonReferenceBond` | §5b |
| `DixonShiftMatrix`, `DixonShiftFat`, `DixonSmoothShift` | §5c |
| `DixonAmpComplex`, `DixonAmpMatrix`, `DixonComplexSignal`, `DixonSignalPD`, `DixonFatFraction`, `DixonSignalMask` | shared helpers |
| `GenerateAmps`, `DixonToPercent`, `DixonPrecessionCheck`, `SimulateDixonSignal`, `FindInPhaseEchos`, `OptimizeDixonEcho` | §6 |
| `Wrap`, `UnwrapList`, `Unwrap`, `UnwrapSplit` / `UnwrapDCT`, `UnwrapDCTi`, `MakeWeights`, `MaskWeights`, `SolvePoisson` | quality-guided / least-squares unwrapping |

## 10. Quirks: open and intentional

✔ = confirmed with wolframscript. Ask the user before fixing an open one.

| # | Where | Status |
| --- | --- | --- |
| Q13 | output median filter | **Intentional** (only with `DixonFilterOutput`). Pulls B0 to 0 at the mask edge. `FillBackground` was tried and **removed on request**. Do not re-add. |
| Q15 ◐ | local swaps | **Partly fixed** by `GraphCutField` (user judged it an improvement). Sub-block striping remains where both minima are equally deep. Option if swaps remain: a post-fit check per object (T2* or FF far from the other objects). |
| Q16 | B0 in fat | **Open.** Echoes {2, 4} not exactly in phase for fat: start ≈ 70 Hz off. |
| Q17 | input shapes | **Open.** `DixonReconstruct` needs 2D/3D images (mask uses `Closing`); `DixonPhase` hangs on one 2D image. Guards: all-zero data → `::empty` + zero maps; < 3 echoes → `DixonPhase::echo`, `$Failed`; non-ascending echoes skip the graph cut (`::order`); `DixonSignalMask` quantile over numeric values only. |
| Q18 | `SimulateDixonSignal` | **Kept.** `fr` = water fraction, for existing notebooks. |
| Q19 | "CallDB" coefficients | **Intentional.** Newer than the paper. |
| Q20 ◐ | BIDS settings | **T2 part done.** BIDS Dixon-A uses `DixonFixT2 -> True` (R2' fitted, intrinsic T2 fixed to `DixonRelaxivity`); exports `t2prime`/`r2prime` and effective `r2star` = R2' + (1−FF)·R2w + FF·R2f. T1 correction still off. A bipolar **amplitude** term was tested and rejected. |
| Q21 | `DixonPrecessions` | **Checked, not auto-set.** `DixonPrecessionCheck`: current vs opposite sense on 20000 random voxels above the 0.9 FF quantile; ratio < 0.9 ok, > 1.1 warning, else undecided. High-FF voxels separate best (water voxels carry nothing). Conjugated data = wrong sense, a free test case. |
| Q22 ◐ | left-right FF gradient | **Option added** (`DixonPhaseCorrection` + `DixonFixBonds`, §5b), off by default. Cause: unmodelled bipolar eddy-current echo phase absorbed by free db. The thigh is still to be checked against EPG on the author's data. |
| Q30 | odd/even echo amplitude | **Open, maybe later.** The signal model has no term for an odd/even amplitude difference of the bipolar readout (A_n ~ 1 + ε (−1)ⁿ; leg-mirrored, ~1–2 % right − left on a Philips 3T). In the complex fit little reaches FF: about −0.03 pp per 1 % at 3–5 % fat (removing a measured smooth ε map in vivo changed thigh R−L by −0.03 pp), but it grows with FF (+0.37 pp at 50 % fat for 2 %) and is large in a magnitude fit. Candidate fix: a (−1)ⁿ log-amplitude term fitted next to the field in `DixonPhaseMap`, on the same low-fat voxels and spatial basis, with an FF regressor for the fat's own alternation; one coefficient per basis function, not per echo, so it cannot take up decay. Needs the single-voxel and synthetic-slab checks before use. |
| Q31 | output filter with `DixonFatShift` | **Intentional** (only with `DixonFilterOutput`). In nearly pure fat only B0 + Δ is determined. The median filter smooths B0 but not Δ, so the residual there rises (~10–25% at FF > 0.85); FF there hardly changes. Filtering B0 + FF·Δ and subtracting it again was tested and **rejected**: it repaired pure fat, but at FF 0.05–0.4 the residual rose and FF moved further from the unfiltered fit, and B0 got rougher. Median filtering Δ before the full fit was also **rejected**: fat was repaired, but FF at 20–40% moved 0.3–0.4 pp and the residual at 10–70% FF rose. Smoothing Δ through the slices hardly helps. The filter itself: see Q37. |
| Q37 | `DixonFilterOutput` off by default | **Intentional**, decided by the user on simulations; do not turn it on again. Phantom with known FF, 10 echoes: with smooth field maps the median lowers the FF error (RMS 0.8–0.9 → 0.6–0.7 pp). With field maps as rough as in vivo it raises it at 10–55% FF (0.8–0.9 → 2.0–3.1 pp per voxel, mean per muscle up to 0.4 pp off) and in fat (0.6 → 1.0–1.2), and lowers it only in lean muscle (0.9 → 0.8); without the median, only the R2' clip, the error does not depend on the map structure. Same with 6 echoes ("Fixed" fat) and with noise 2.5% of the signal; not tested with fewer. No map can be filtered for free: R2' least harmful, θ0 worst. Smooth or low-order θ maps were rejected earlier. The phantom takes all in vivo roughness as real and has no outlier voxels. |

## 11. Log: fixed quirks and validation

Kept so they are not fixed again.

| # | Where | Status |
| --- | --- | --- |
| Q1 ✔ | `DixonToPercent` | **Fixed.** `clip=True` used \|F\|/\|W+F\| in water voxels (noise biased). |
| Q2 ✔ | BIDS `Dixon-B` start B0 | **Fixed.** Divided by n·ΔTE instead of the first-to-last span. |
| Q3 ✔ | usage strings | **Fixed.** Units, defaults, output structure. |
| Q4 ✔ | `DixonPhase` unwrap | **Fixed.** Zero-mean DCT lost the global phase → `RestoreDC`. |
| Q5 ✔ | B0 alias | **Fixed**, superseded by Q25/Q27 (§4). |
| Q6 ✔ | φ0 sign step | **Fixed.** Added Arg to the 2φ0 variable. |
| Q7 ✔ | φ0 with complex amplitudes | **Fixed.** Singular; not fitted, output Arg(W+F). |
| Q8 ✔ | constrained mode | **Fixed.** Diverged in fat; starts from the complex fit. |
| Q9 ✔ | `DixonFitC` speed | **Fixed.** `PseudoInverse` via `MainEvaluate` → inlined `CholeskySolve` (plain `Function`: a compiled call crashed subkernels). |
| Q10 ✔ | `DixonFitPhase -> True` | **Fixed.** Loop over `Length[sel]` instead of 5 maps. |
| Q11 ✔ | `DixonFitC` output | **Fixed.** ρ/rms belonged to the previous φ. |
| Q12 ✔ | `res` | **Fixed.** Scaled only with the output filter. |
| Q14 ✔ | BIDS `Dixon-B` | **Fixed.** No `DixonFieldStrength` (always 3 T). |
| Q23 ✔ | `Unwrap` family | **Fixed.** Unused locals removed; a union-find variant gave no real speedup, not kept. |
| Q24 ✔ | BIDS `Dixon-A` | **Fixed.** No field strength to `DixonPhase` (1.5 T data swapped globally). |
| Q25 ✔ | `SelectAlias` (5.3.0) | **Fixed.** Global alias with mean alignment swapped whole calves (θ0 quarter-cycle alias in one leg, or residual at the fat-biased start field). |
| Q26 ✔ | BIDS `Dixon-B` single limb | **Fixed.** `UnwrapSplit` assumed two legs; `DixonUnwrapSplit` key added. |
| Q27 ✔ | θ0 per leg, graph cut bias | **Fixed.** θ0 aligned across the gap left one leg off → absolute per object; graph cut block minimum biased in lean muscle → blend (§4). |
| Q28 ✔ | θ0 plane on the hip | **Fixed.** Signal⁸-weighted triplet slopes made one plane over the joined pelvis too steep → unit-weight `Sign[trip]`. |
| Q29 ✔ | unequal echo spacing | **Guarded.** Steps differing > 1 % skip `AlignBipolar` with `DixonPhase::spacing`. |
| Q32 ✔ | `DixonPhaseCorrection` in very fatty muscle | **Fixed.** The field was fitted on swapped fat, skin, bone edges and bladder (~350 mrad instead of ≤ 50, FF 8–24 pp too low) → only voxels that fit the model, skipped below 5% of the body. |
| Q33 ✔ | `FixDixonFlips` | **Fixed.** Compared magnitudes of echo differences: missed a flipped first echo and one of two flipped echoes, and was off in BIDS → echo triplets (§6), on in `Dixon` and `Dixon-A`. |
| Q34 ✔ | `SelectAlias` with echoes 3 steps apart | **Fixed.** Only the even and odd alias were tested, so aliases +1 and −1 counted as the same: one leg swapped after the graph cut → one residual per echo step (§4). |
| Q35 ✔ | `DixonFatShift` in nearly pure fat | **Fixed.** The final fit started from the B0 and phases of the fit with a free shift, which drift without water: 2–6% of the fat voxels swapped → starts from the short fit, 57–76% fewer swaps, other voxels nearly the same. |
| Q36 ✔ | flips in one leg | **Fixed.** `FixDixonFlips` averaged over the whole volume, so a flip in one leg made the products unclear and nothing was corrected → also checked per body part (§6). |

### Validation record

Regression sets for the alias fixes (author's data, BIDS settings; the stack lists are with the author): Q25 on 42
stacks (37 identical, 4 swapped calves fixed); Q27 on 31 stacks, all symmetric and clean, θ0 within 0.01–0.03 of the raw
triplet θ0; Q28 on 11 hip stacks. Rerun the relevant set after changing `DixonPhase`.
Q33 on 84 stacks (6 and 10 echoes, 1.5 and 3 T): flips found only in the two stacks that have them; one echo flipped by
hand was found in 83, and one stack with unclear triplets was left alone.
Q34 on 54 whole stacks: 52 keep their alias, the swapped leg is repaired, one more stack gets a better alias with nearly the
same maps; output identical for echoes 2 steps apart. Test alias choices on whole stacks: 12 slices did not show the swap.
