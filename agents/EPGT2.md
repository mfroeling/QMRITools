# EPG T2: agent guide

This is a map of the extended phase graph (EPG) T2 code: the EPG section of
[QMRITools/Kernel/RelaxometryTools.wl](../QMRITools/Kernel/RelaxometryTools.wl) (`EPGSignal` to `EPGDictionary`) and the slice profile functions in [SimulationTools.wl](../QMRITools/Kernel/SimulationTools.wl)
(`GetPulseProfile`, `SimulateSliceEPG`). It fits water T2, B1 and the water and fat signal of multi-echo spin-echo
(MESE) data with a two-component EPG model. Read this before changing that code.

- Find functions with a grep for `^Name\[`.
- Index of all agent docs: [AGENTS.md](../AGENTS.md). House style: [CodeStyle.md](CodeStyle.md). Units:
  [DataConventions.md](DataConventions.md). The main consumer is the BIDS pipeline: [MuscleBidsTools.md](MuscleBidsTools.md)
  (`BidsProcessMese` in `MuscleBidsProcessI`, method `EPGT2`).
- Method background:
  - Weigel, JMRI 2015, 10.1002/jmri.24619 (EPG formalism, used by `EPGSignal`).
  - Marty et al., NMR Biomed 2016, 10.1002/nbm.3459 (dictionary fit of water T2, B1 and fat).
  - Keene et al., MRM 2020, 10.1002/mrm.28290 (slice profile with fat chemical shift, 90/10 adipose tissue model,
    calibration methods A, B, C). The current code follows this paper (§4, §7).
  - Lebel & Wilman, MRM 2010, 10.1002/mrm.22487 and Prasloski et al., MRM 2012, 10.1002/mrm.23157 (stimulated
    echo compensation with slice profiles, from brain relaxometry).
  - Azzabou et al., JMRI 2014, 10.1002/jmri.24613 (tri-exponential fit, `TriExponentialT2Fit`).

---

## 1. Rules

- Times in ms, angles in degrees, B1 as a factor (§3).
- Always fit with slice profiles; with scalar angles B1 is ill-posed, which is physics and not a bug (Q14).
- The adipose water fraction stays fixed at 10% (§7). The reported fat fraction is the **lipid** fraction (§4).
- `"2comp"`/`"2compF"` go with `DictT2IncludeWater -> True`, `"1comp"` without (§7).
- Do not round the calibrated T2fat: in the phantom a 5 ms error moved muscle T2 at 78% lipid from 31.8 to 37 ms (§7).
- Keep B1 pooled (§6); voxelwise B1 above 1 is noise (§3).
- Fit EPG on its own data (user decision). Dixon is for comparison only, never a constraint or calibration.
- Check a change of the signal model against an independent EPG first (§8).

## 2. The pipeline (BIDS method `EPGT2`)

```
mese data {z, echo, y, x}, json (EchoTime s, SliceThickness, MagneticFieldStrength)
  → background mask, PCADeNoise (Method "Patch", kernel 5, PCARicianCorrect) → NormalizeData   (sig/snr exported, json "Denoise";
        unbiased at SNR ≥ 50, Exact correction over-corrects near FF 0 below SNR ≈ 30)
  → GetPulseProfile[ex, ref, SliceRange -> 3 thk, SliceRangeSamples -> 6 thk, FatFieldStrength -> B0]
        half slice profiles of excitation and refocusing angles (0.25 mm steps) + fat shift in samples   (§4)
  → EPGT2Fit[data, 1000 echos, angle, DictT2IncludeWater -> True, EPGFitFat -> False, EPGCalibrate -> True, EPGFitPoints -> 100,
             EPGFatShift -> shift, DictB1Range -> {0.3, 1.4, 0.02}, DictT2Range -> {10, 60, 0.2}, ...]
        CalibrateEPGT2Fit ("2compF" = Keene method C) on subcutaneous fat → T2fat (dictionary search) (§7)
        CreateT2Dictionaryi (water part cached) → brute force dictionary fit → B1 median smoothing → refit (§5, §6)
  → t2w, t2f, b1, wat, fat, fatfr (lipid fraction), res, sig, snr; json gets EPGSettings and EPGCalibration {T2fat, B1}
```

`Settings` may also be two plain numbers (`[90, 180]`). Then no profile and no shift are used, and B1 is ill-posed
(§3, Q14). The BIDS settings are hard-coded in the `EPGT2` branch, only `Settings` and `Shift` come from the config.

## 3. Signal model and conventions

- **Units.** T1, T2 and echo spacing in ms, angles in degrees, B1 as a factor (1 = nominal). B1 scales both the
  excitation and the refocusing angle. `EPGT2Fit` takes `{nEcho, echoSpacing}` or the list of echo times; it then
  assumes the first TE equals the spacing (true for CPMG MESE).
- **State vector.** `{F+0, F-0, Z0, F+1, F-1, Z1, ...}`, real. `MixMatrix` shifts the states, `RotMatrixT` is the RF
  rotation, `MakeDiagMat` repeats a 3×3 block per state. One echo is relax(τ) → shift → RF → relax(τ) → shift
  (`MoveStates`), τ = spacing/2, with T1 recovery to 1 of Z0.
- **CPMG.** The real path is exact CPMG: it matches an independent complex Weigel EPG (excitation phase 90°,
  refocusing 0°) to ~1e-9 for refocusing angles 120–180° and B1 0.7–1. `EPGRefocussingPhase -> 90` gives CP. A
  non-zero phase or off-resonance switches to the complex path (`RotMatrixTI`, `MoveStatesI`).
- **Off-resonance** (`fp` frequency) has no effect on the magnitude. That is correct for a crushed CPMG with equal
  echo spacing.
- **Assumptions of the model.** None is checked in the code; the protocol must meet them.
  - Perfect crushing: the EPG states are fully dephased. Only then is the magnitude independent of off-resonance; a
    single spin without crushers changes 13% at 50 Hz.
  - Slice rewinder: the excitation leaves a linear phase across the slice (about −50°/mm for the BIDS example pulses),
    which the profile ignores. With a rewinder the remaining phase is below 10°; without one the slice sum would drop
    about 10×.
  - Refocusing: each profile sample uses only the flip angle of the Bloch rotation, not its full axis. This is within
    0.14% of full rotations for B1 0.7–1, untested above 1.
- **One peak per EPG.** Each component is a single resonance with one T2 and one profile shift. J-coupling cannot be
  represented, so multi-peak fat is approximated by the lipid + water stand-in (§4, Q24).
- **State truncation.** `states = nEcho` below 20 echoes, else `Max[nEcho/2, 20]`. The error is <1e-4 for muscle T2 and
  0.008 for T2 = 200 ms with 50 echoes.
- **Slice profile.** `EPGSignali` with angle lists simulates each profile sample and averages
  `Join[sig, sig[[2;;]]]`, so it expects a **half** profile (centre first), as `GetPulseProfile` returns.
  `ShiftPulseProfile` returns **full** (mirrored) profiles; these are then re-mirrored, which gives the edge sample
  half weight (Q16, negligible).
- **B1 symmetry.** With scalar angles, B1 = b and B1 = 2 − b give identical signals (refocusing 180·b and 360 − 180·b
  are the same rotation in opposite directions). A slice profile breaks this: the difference is 0.06 at B1 0.9 and 0.17
  at 0.7, smaller close to 1. Always fit with slice profiles (Q14).
- **B1 above 1 is weakly determined, even with a profile.** Folding angles above 180° (α → 360 − α), B1 > 1 moves the
  ring where the refocusing angle passes 180° outward but keeps a similar spread of angles; below 1 no part of the slice
  reaches 180°. The signal shape changes 0.03 per 0.1 B1 at 1.0 but 0.005 at 1.3. At typical SNR, voxelwise B1 between
  about 1.05 and 1.4 is noise (simulation: true 1.16 gives 11% at the 1.4 bound). T2 is hardly affected. Hence the
  pooled B1 (§6).
- **B1 below 0.5 is real at 3 T** in the centre of the thighs (dielectric shading): echo2/echo1 of 1.7–1.8, above the
  model maximum at 0.5. The BIDS range starts at 0.3.
- **Output order.** `EPGT2Fit` returns `{{T2map, T2fatMap, B1Map}, {wat, fat, fatMap}, residual}`, plus the calibration
  when `OutputCalibration -> True` and `EPGCalibrate -> True`. `residual` is the RMS over echoes in signal units.

## 4. Fat model and chemical shift

- **Adipose tissue** is 90% lipid and 10% water (Keene §2.2, method C). The constants and the mix live in one place:
  `fatWatFr = 0.1`, `fatWatT2 = 20.` and `MixFatWater[fat, wat]`. The water-in-fat component uses the muscle T1
  and the **unshifted** (water) profile; the lipid uses `T1fat` and the shifted profile. The dictionary uses this model
  when `DictT2IncludeWater -> True`, the calibration methods `"2comp"` and `"2compF"` always use it.
- **Lipid fraction.** With `DictT2IncludeWater -> True`, `EPGT2Fit` splits the fitted fat (adipose) amplitude:
  `wat = wat + 0.1 fat`, `fat = 0.9 fat`. So `fatMap` is the lipid fraction, the quantity Dixon reports, and
  subcutaneous fat reads about 0.9.
- **Chemical shift in the slice direction.** Fat sees each pulse's slice shifted by ΔL = Δf·B0/(γ·G)
  (Keene §2.1). With different gradients for excitation and refocusing, the fat profiles are shifted relative to each
  other by ΔL_ex − ΔL_ref. `GetPulseProfile` computes it with `FatFieldStrength -> B0`:
  `3.4 B0 42.5775 (thk_ex/BW_ex − thk_ref/BW_ref)` in mm (thk = slice thickness of the pulse, BW in Hz), divided by the
  profile step `SliceRange/SliceRangeSamples/2` (0.25 mm with the BIDS settings), absolute value. It is then the third
  output: `{ex, ref, shift, plots}`.
- **Example.** The BIDS example pulses (`sg_150_100_167` G 1.5991 mT/m, BW 538 Hz; `sinc_centre` G 1.3326 mT/m, BW 340 Hz)
  give 1.276 mm = 5.10 samples at 3 T.
- **Applying it.** `EPGFatShift -> shift` (samples, fractional allowed, sign irrelevant because the profiles are
  symmetric). `ShiftPulseProfile` mirrors both profiles and shifts the refocusing profile of fat by interpolation.
  Leaving the shift out biased muscle T2 at 78% lipid by +6 ms in the phantom (§11).

## 5. Dictionary (`CreateT2Dictionaryi`, `EPGDictionary`)

- Water signals: `T2Range` × `B1Range` (BIDS 251 × 56, T2 10–60 ms as in Keene, B1 down to 0.3 because thigh centres
  at 3 T reach B1 ≈ 0.35–0.5), each with the full profile. This is the expensive part, cached by `EPGDictionary` (EPG
  signals for any T1 and profile, also the calibration lipid signals) on `{echo, T1, profile, t2 values, b1 values,
  phase}`, so it is built once per kernel session.
- Fat signals are rebuilt each call (about 1 s for one T2fat, a few s for a T2fat range). A new calibrated T2fat per
  subject therefore costs nothing extra.
- Dimensions: fixed T2fat → `dict {t2m, b1, echo, 2}`, `vals {t2m, b1, {t2m, b1}}`; T2fat range →
  `dict {t2m, t2f, b1, echo, 2}`, `vals {t2m, t2f, b1, {t2m, t2f, b1}}`.

## 6. `EPGT2Fit`

1. Optional calibration (§7) sets the fixed T2fat (`t2fval`, the calibration median, not rounded).
2. `EPGFitFat -> False` (BIDS): 2D dictionary with the fixed T2fat. `EPGFitFat -> True` (default): 3D dictionary; the
   first pass uses the T2fat slice nearest to `DictT2fValue`.
3. Fit per voxel, `EPGMethod`:
   - `"dictionary"` (default): brute force over all entries, linear least squares for the water and fat amplitudes
     (`DictionaryMinSearchi` with the precomputed pseudo-inverses).
   - `"dictionaryM"`: integer `NMinimize` over the dictionary. Broken (Q10).
   - `"NLLS"`: `FindMinimum` on T2 and B1 (`NonLinearEPGFiti`), fixed T2fat only (Q9).
4. `EPGSmoothB1` (default True = radius 2, or a radius; volumes and dictionary methods only): instead of the voxelwise
   fit, `DictionaryB1Cost` gives each voxel's cost per B1 (minimum over T2), `BoxSum` (separable 1D sums, 40× faster than `MeanFilter`, same minimum) pools it over the 3D
   neighbourhood (B1 is smooth in-plane and through-slice), and the B1 with the lowest pooled cost is used. Then a refit
   at that fixed B1: water T2 only (fixed T2fat) or water T2 and T2fat (`EPGFitFat -> True`). Background voxels have zero
   cost and do not affect the minimum. Equal noise in all voxels makes the summed cost the joint likelihood.
   - Two grids: the B1 cost uses a coarse T2 grid (same range, step `Max[1, step]` ms), the refit the fine
     `DictT2Range` grid at the chosen B1 only. The minimum over T2 barely depends on the T2 step, so the expensive pass
     shrinks about 5× and a finer B1 or T2 grid stays affordable. Both water dictionaries are cached.
   - Fit quality weighting: each voxel's cost curve is divided by 1 + (r/r_median)², r its own best residual, so voxels
     the model fits badly (vessels, marrow edges, partial volume) count less in the pooling.
   - Why not a median of voxelwise B1 (the old method): voxelwise B1 > 1 is mostly noise (§3), and a median of noise
     does not help. Pooling cut neighbour |ΔB1| about 5× and voxels at a bound from 6% to 0.4% on real data (Q15).
5. Lipid split (§4), then with `EPGRepetitionTime -> TR` (ms, BIDS passes the json TR) the water and fat amplitudes
   are divided by 1 − exp(−(TR − nEcho·ΔTE)/T1) with T1 from `EPGRelaxPars` (assumes Mz ≈ 0 after the echo train).
   Without it the fat fraction is biased up: at TR 2.5 s muscle recovers to about 0.82, fat fully. Then the fat fraction
   is clipped to {−0.1, 1.1}, the amplitudes to {−0.1, 1.5}·max.

## 7. Calibration (`CalibrateEPGT2Fit`)

- **Fat mask.** 4D: last echo > 50 after `NormalizeData` (median first echo = 100), times the outside of the eroded
  first-echo mask, the two largest components. Then at most `EPGFitPoints` (default 50, BIDS 100) voxels, every
  step-th one (the median moves 1.3–2 ms with 100 voxels). Stacks of one session differ by up to 15 ms, more than this
  noise, so the calibration stays per stack.
- **Threshold depends on the protocol.** It relies on fat being bright at the last echo. A synthetic phantom with
  full T1 recovery finds no fat; real data with a finite TR (muscle saturated) does. Keene uses the mean of the last
  echo instead (Q13).
- **Methods** (Keene §2.6.3). Each fits B1 too:

| `EPGMethodCal` | Keene | Model of the fat voxels | Fitted |
| --- | --- | --- | --- |
| `"1comp"` | A | pure lipid, free amplitude | T2fat, B1, S0 |
| `"2comp"` | B | 90% lipid + 10% water, one free amplitude | T2water-in-fat, T2fat, B1 |
| `"2compF"` (default, BIDS) | C | 90% lipid + 10% water with T2 20 ms, one free amplitude | T2fat, B1 |

- **Fit by dictionary search** (replaced `FindMinimum`): lipid signals from `EPGDictionary` (cached per
  protocol, T2fat 100–300 ms or 20–300 for `"1comp"`, 1 ms step), mixed with the water-in-fat signal at the water signal
  fraction, one free amplitude per entry, best entry per fat voxel, median over voxels. Global, so no start-value
  dependence; under a second once cached.
- **B1 limited to 0.5–1.1 in the calibration.** In subcutaneous fat the summed cost has a second, lower minimum at the
  upper B1 bound (residual about 20% lower at B1 ≈ 1.45 on one stack). Most likely the model mimics something it lacks,
  such as fat J-coupling, with an unrealistic B1; the neighbouring muscle shows B1 ≈ 1. T2fat barely depends on it (142
  vs 143.5 ms), but the limited range keeps the logged calibration B1 physical (1.02 ± 0.07).
- The water fraction is fixed on purpose (user decision, and Keene): a fitted fraction is too variable.
- Output `{median, sd}` per parameter. With fewer than 5 fat voxels: message `CalibrateEPGT2Fit::data`, no fit, and the
  defaults (`{150, 1}` for `"2compF"`). BIDS logs the calibrated values and writes them as `EPGCalibration` to the json,
  so a fallback shows as exactly `{150, 1}`.
- Only use `"2comp"`/`"2compF"` together with `DictT2IncludeWater -> True` (and `"1comp"` without), otherwise the
  calibration and the dictionary use different fat models.
- **T2fat precision matters.** Muscle T2 in fatty muscle is sensitive to T2fat: in the phantom a 5 ms error (160 instead
  of 155) moved muscle T2 at 78% lipid from 31.8 to 37 ms. The old `Ceiling[t2fval, 5]` did exactly that (Q7); the value is no longer rounded.

## 8. Recipes

- **Phantom test.** Build signals with `EPGSignal` on the profiles from `ShiftPulseProfile[GetPulseProfile[...][[1;;2]],
  shift]`: muscle `0.6 EPGSignal[..., {1400, 30}, ang, b1]`, adipose
  `0.9 EPGSignal[..., {365, t2f}, angS, b1] + 0.1 EPGSignal[..., {1400, 20}, ang, b1]`. Use a muscle disk with a thin
  adipose ring (for example radius 18 and 21 in a 48 × 48 image) so the fat mask finds the ring. Expected lipid
  fraction for adipose amplitude a: `0.9 a/(0.6 (1 − a) + a)`.
- **Distribute private functions by full name in test scripts** (`` QMRITools`RelaxometryTools`Private`DictionaryB1Cost ``,
  plus `ErrorC`, `LeastSquares2C`). Distributing an alias (`f = ToExpression[...]`) does not send the definitions: the
  subkernels then return the unevaluated call with the whole dictionary inside, and the main kernel runs out of memory
  (30 GB for one slice) and does the work itself.
- **Profiling.** `` QMRITools`$Debug = {"EPG"} `` prints a timestamped line (with memory) at each `EPGT2Fit` step, when
  a water dictionary is built, and in the calibration. A full stack (16 × 160 × 160, 13 echoes, 16 kernels) takes
  ~110 s for the first stack (dictionaries) and ~70 s after.
- **Keep tests small.** Each slice-profile fit takes minutes; launch 4 kernels, one case per run. The water dictionary
  cache only lives within one kernel session.
- **Check a fit model change** against an independent EPG first (complex Weigel implementation, full states): the real
  path must match it to ~1e-9.

## 9. Function index

| Function | File | Role |
| --- | --- | --- |
| `EPGSignal`, `EPGSignali` | Relaxometry | EPG echo train, single angles or profile |
| `MixMatrix`, `RotMatrixT(I)`, `MoveStates(I)`, `MakeDiagMat` | Relaxometry | EPG building blocks (compiled) |
| `ShiftPulseProfile` | Relaxometry | mirror profiles, shift the fat refocusing profile |
| `ErrorFunc2M`, `NonLinearEPGFit(i)` | Relaxometry | NLLS fit of T2 and B1 |
| `fatWatFr`, `fatWatT2`, `MixFatWater` | Relaxometry | adipose tissue model |
| `LeastSquaresC`, `PseudoInverseC`, `LeastSquaresErrorC`, ... | Relaxometry | compiled linear amplitude fits |
| `DictionaryMinSearch(i)`, `DictionaryB1Cost` | Relaxometry | dictionary search; per-voxel cost per B1 for pooling |
| `EPGT2Fit`, `CalibrateEPGT2Fit` | Relaxometry | main fit, T2fat calibration |
| `CreateT2Dictionary(i)`, `EPGDictionary` | Relaxometry | dictionary (fat part uncached); cached signal table, distributes its own definitions |
| `GetPulseProfile`, `Pulses`, `SimulateSliceEPG` | Simulation | Bloch slice profiles and fat shift; profile and EPG plot |

## 10. Quirks: open and intentional

| # | Where | Status |
| --- | --- | --- |
| Q9 | `EPGMethod -> "NLLS"` with `EPGFitFat -> True` | **Open.** `met` becomes `"dictionaryM"` but the dictionary is only built when the *option* is not `"NLLS"` (`OptionValue[EPGMethod]` instead of `met`, also in the smoothing check). Crashes. |
| Q10 | `"dictionaryM"` | **Open.** `NMinimize` over `Integers` returns unevaluated (`Set::shape`), every call. |
| Q11 | single voxel, `EPGFitFat -> True` | **Open.** The refit step (`dataf = RotateDimensionsLeft[{datal, B1Int}]`) assumes a volume. |
| Q12 | `CalibrateEPGT2Fit` 3D data | **Open.** `fitData = ... echo - 10^-10` multiplies by the `{nEcho, spacing}` list, and the `GetMaskData` call gets wrong dimensions. Only 4D works. |
| Q13 | calibration fat mask | **Open.** Absolute threshold 50 after normalisation, protocol dependent (§7). |
| Q14 | scalar angles | **Intentional.** B1 mirror b ↔ 2 − b is physics; always use slice profiles. Not a bug. |
| Q16 | shifted profiles | **Open, negligible.** `EPGSignali` re-mirrors the full profiles from `ShiftPulseProfile`: edge sample half weight. |
| Q17 | dead code, usage text | **Open.** `wMat`/`dictMatW` computed and unused; `WaterFatShift`, `WaterFatShiftDirection` do nothing; usage of `EPGRelaxPars` (says `{1400,365,137}`), `EPGFitPoints` (says 200), `NonLinearEPGFit` (argument order) and `EPGSignal` ("b1 between 0 and 1") are stale. |
| Q18 | water T2 in fatty voxels | **Open, proposal.** Water T2 is reliable per voxel up to about 30% lipid, with care up to 50%, not above 60%. Muscle medians mix two errors that happen to cancel: mixed voxels (50–70%) read low, pure fat inside the leg reads at the 60 ms bound. Proposed: leave out voxels above 50% lipid (60% as fallback) before the muscle median, report the fraction kept, flag a muscle below 20% kept. In synthetic muscles this keeps the median within 0.6 ms up to 80% muscle fat (−2 ms at 60–70% without). Open: 50 or 60%, in the BIDS analysis or after it, also mask the T2 maps. |
| Q19 | calibration on subcutaneous fat only | **Open, proposal.** Fat inside the leg (between muscles, marrow) has a 5–8 ms longer T2 than subcutaneous fat. With the subcutaneous T2fat, pure deep fat fits water T2 at the 60 ms bound, and voxels with 50–70% lipid move 2–3 ms per 10 ms T2fat; low-fat muscle is unaffected. Proposed: calibrate on fat inside the leg as well, or a T2fat per region. Open: check first whether intramuscular fat has the longer T2. Best done together with Q20. |
| Q20 | adipose stand-in (§4) | **Open, proposal, the user's priority.** The 90% lipid + 10% water model stands in for J-coupled multi-peak fat: a J-coupled fat simulation without water needs a fast component of about 15%, and a free two-component fit of real fat finds 15–20%, twice the water content of adipose tissue. Proposed: a J-coupled fat signal in the dictionary (spin systems from `GetSpinSystem`, slice shift per peak, real pulse profiles, crushed refocusing), with the T2 scale of the fat as the calibrated parameter. A prototype took about 3 min per B1 value on one core, so the B1 grid and speed need work. Verify `EPGSignal` and `JcouplingTools.wl` first. Check the calibration B1 limit (§7) at the same time. |
| Q21 | mean of water T2 maps | **Open, proposal, analysis only.** Fits at the 60 ms bound give a false rise in the mean. The BIDS analysis already uses the median; downstream scripts must too. |
| Q22 | fat model test set | **Open, proposal.** Mixing of real low-fat muscle with B1-matched subcutaneous fat, synthetic muscles rebuilt from real per-voxel fat fractions, and the deep fat check give a ground truth for any fat model change. Proposed: keep them as the check before and after Q19 and Q20 (outside the repo). |
| Q23 | validation data | **Open, needs data.** The analysis behind Q18–Q20 used blocks, not muscles, and no Dixon. A dataset with Dixon and segmentations is needed to repeat it per muscle and to explain the low-fat T2 shift between toolbox 4.3 and 5.3. |
| Q24 | one peak per EPG (§3) | **Intentional, may change.** The fat is one shifted lipid resonance plus water in fat, without J-coupling: simple and fast. A J-coupled fat model (Q20) needs a density matrix per coherence state instead. |

Ask the user before fixing an open one.

## 11. Log: fixed quirks and validation

Kept so they are not fixed again.

| # | Where | Status |
| --- | --- | --- |
| Q1 ✔ | `GetPulseProfile` `FatFieldStrength` | **Fixed.** Divided both slice thicknesses by the excitation bandwidth (1.53 mm instead of 1.28 mm for the example pulses). |
| Q2 ✔ | BIDS `EPGT2` shift | **Fixed.** Own formula with hard-coded 3 T, rounded to whole samples, negative shifts dropped. Now uses `GetPulseProfile` with the json field strength (3 T if missing). |
| Q3 ✔ | `shift > 0` guards | **Fixed.** `CalibrateEPGT2Fit` and `CreateT2Dictionaryi` now apply any non-zero shift. |
| Q4 ✔ | water in adipose tissue | **Fixed.** Used `T1fat`; now `T1m`, through `MixFatWater`. |
| Q5 ✔ | `"2comp"`, `"2compF"` | **Fixed.** Free water amplitude, so not Keene B/C and a different fat model than the dictionary. Now fixed 10% water. |
| Q6 ✔ | fat fraction | **Fixed.** Was the adipose tissue fraction; now the lipid fraction (`DictT2IncludeWater -> True`). Changes BIDS results by about −10% relative. |
| Q7 ✔ | `t2fval` rounding | **Fixed.** `Ceiling[t2fval, 5]` (to reuse dictionaries) turned 155.00000006 into 160 and always biased T2fat upward. Now not rounded at all: only the water dictionary is cached, the fat part is rebuilt each call. |
| Q8 ✔ | empty fat mask | **Fixed.** `step = 0` broke the subsampling and the fits ran on nothing. Now no fit, defaults returned. |
| Q15 ✔ | B1 smoothing | **Fixed.** The median filter of voxelwise B1 set the background to 1 and could not remove noise on the B1 > 1 plateau. Replaced by pooled cost (§6). The plateau itself is physics: pooled patches can still sit at the upper bound. |

### Validation (synthetic phantom)

Pulses from the BIDS example, thk 8 mm, 17 echoes × 10 ms, B1 0.85, muscle T2 30, T2fat 155, adipose 90/10, shift
applied in the data, muscle scaled 0.6 (TR saturation, §7). 4 slices with lipid fractions 0 / 0.265 / 0.562 / 0.783.

| Run | Calibration | Muscle T2 per slice | Lipid fraction per slice | Subcutaneous |
| --- | --- | --- | --- | --- |
| BIDS settings | 155.0 ms, B1 0.850 | 30.4, 30.4, 30.8, 31.8 | −0.001, 0.266, 0.566, 0.787 | 0.908 |
| T2fat 160 (old rounding) | – | 30.4, 30.8, 32.0, 37.0 | −0.001, 0.258, 0.550, 0.765 | 0.869 |
| no shift (T2fat 160) | – | 30.4, 31.0, 33.2, 43.2 | −0.001, 0.253, 0.548, 0.767 | 0.883 |

- The muscle T2 offset (0.4–1.8 ms) comes from the B1 grid: 0.85 is not on the 0.02 grid, the fit lands on 0.86.
- `"2comp"` recovers T2water-in-fat 20.0, T2fat 155.0, B1 0.850.
- A negative shift gives results identical to the positive one.
- Real data (one stack): coarse (1 ms) vs fine (0.2 ms) T2 grid for the B1 pass gave identical B1 in 99%
  of voxels at a fifth of the cost.
