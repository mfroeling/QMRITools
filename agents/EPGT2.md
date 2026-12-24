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
- The adipose water fraction stays fixed: 15% for the single peak, 10% for the J-coupled model (§4, §7). The reported fat fraction is the **lipid** fraction (§4).
- `"2comp"`/`"2compF"` go with `DictT2IncludeWater -> True`, `"1comp"` without (§7).
- B1 is applied in the pulse simulation, not by scaling the angle profile (§3). Pass the profiles of `GetPulseProfile`
  on as they are.
- `EPGFatModel` sets the fat model of the calibration and the dictionary together (§4). Never mix them.
- Coupled fat spins need their own excitation and refocusing slice shift, not only the difference (§4).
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
        half slice profiles of excitation and refocusing angles per B1 (0.25 mm steps) + fat shift of both pulses in samples   (§3, §4)
  → EPGT2Fit[data, 1000 echos, angle, DictT2IncludeWater -> True, EPGFitFat -> False, EPGCalibrate -> True, EPGFitPoints -> 100,
             EPGFatShift -> shift, DictB1Range -> {0.3, 1.0, 0.02}, DictT2Range -> {10, 60, 0.2}, ...]
        CalibrateEPGT2Fit ("2compF" = Keene method C) on subcutaneous fat → T2fat (dictionary search) (§7)
        CreateT2Dictionaryi (water part cached) → brute force dictionary fit → B1 median smoothing → refit (§5, §6)
  → t2w, t2f, b1, wat, fat, fatfr (lipid fraction), res, sig, snr; json gets EPGSettings and EPGCalibration {T2fat, B1}
```

`Settings` may also be two plain numbers (`[90, 180]`). Then no profile and no shift are used, and B1 is ill-posed
(§3, Q14). The other BIDS settings are hard-coded in the `EPGT2` branch; `Settings`, `Shift`,
`EPGFatModel`, `EPGCalibrate` and `EPGFatT2` come from the config.

## 3. Signal model and conventions

- **Units.** T1, T2 and echo spacing in ms, angles in degrees, B1 as a factor (1 = nominal). B1 scales the
  RF amplitude of both pulses. `EPGT2Fit` takes `{nEcho, echoSpacing}` or the list of echo times; it then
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
- **One peak per EPG.** Each EPG component is a single resonance with one T2 and one profile shift. J-coupled fat comes
  from `EPGFatModel -> "Jcoupling"` (§4); water is always EPG.
- **B1 and the slice profile.** Scaling the angle profile with B1 is only right in the slice centre. Off centre the
  gradient tilts the rotation axis and the profile changes shape: with the example pulses, 3 mm off centre at B1 0.8, 99°
  and not 82°. So `GetPulseProfile` simulates the profile for B1 0 to 2 in steps of 0.05 (output `{b1, position}`), and
  `ProfileAtB1` interpolates it at the B1 of the signal. Angles above 180° come out folded. A plain vector or number is
  still scaled with B1.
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
- **Every B1 range ends at 1.0** (BIDS, function defaults, calibration, J-coupled library): B1 above and below 1 look
  alike, and a higher limit gives jumps in the map (Q27). A real B1 above 1 reads as a value below 1, the same for water
  and fat although their slices are shifted: 1.1 reads as 0.85–0.9, 1.2 as 0.75–0.78, 1.3 as 0.68. Noise-free, water T2 then reads
  1–2 ms too long up to 50% fat, 3 ms at B1 1.3; at 80% fat 2 ms at B1 1.1, 4–5 ms at 1.2 and 8 ms at 1.3.
- **Output order.** `EPGT2Fit` returns `{{T2map, T2fatMap, B1Map}, {wat, fat, fatMap}, residual}`, plus the calibration
  when `OutputCalibration -> True` and `EPGCalibrate -> True`. `residual` is the RMS over echoes in signal units.

## 4. Fat model and chemical shift

- **Adipose tissue** is lipid plus a fixed amount of water with T2 20 ms (Keene §2.2, method C, uses 10%). The constants
  and the mix live in one place: `fatWatFr` (`"EPG"` 0.15, `"Jcoupling"` 0.1), `fatWatT2 = 20` and
  `MixFatWater[fat, wat, g]`. The 15% of the single peak is more than the 7–10% that Dixon measures: the extra 5% stands
  in for J-coupling and was chosen with the mixing test on two protocols (user decision, Q28). The water-in-fat component uses the muscle T1
  and the **unshifted** (water) profile; the lipid uses `T1fat` and the shifted profile. The dictionary uses this model
  when `DictT2IncludeWater -> True`, the calibration methods `"2comp"` and `"2compF"` always use it.
- **Lipid fraction.** With `DictT2IncludeWater -> True`, `EPGT2Fit` splits the fitted fat (adipose) amplitude:
  `wat = wat + g fat`, `fat = (1 - g) fat`, g the water signal fraction (`fatWatFr` corrected for T1). So `fatMap` is the
  lipid fraction, the quantity Dixon reports. Subcutaneous fat reads at most about 0.85 with the single peak and 0.9 with
  the J-coupled model.
- **Chemical shift in the slice direction.** Fat sees each pulse's slice shifted by ΔL = Δf·B0/(γ·G)
  (Keene §2.1). With different gradients for excitation and refocusing, the fat profiles are shifted relative to each
  other by ΔL_ex − ΔL_ref. `GetPulseProfile` computes it with `FatFieldStrength -> B0`:
  `3.4 B0 42.5775 {thk_ex/BW_ex, thk_ref/BW_ref}` in mm (thk = slice thickness of the pulse, BW in Hz), divided by the
  profile step `SliceRange/SliceRangeSamples/2` (0.25 mm with the BIDS settings). It is then the third
  output: `{ex, ref, {shiftEx, shiftRef}, plots}`. The EPG uses the difference.
- **Example.** The BIDS example pulses (`sg_150_100_167` G 1.5991 mT/m, BW 538 Hz; `sinc_centre` G 1.3326 mT/m, BW 340 Hz)
  give 1.276 mm = 5.10 samples at 3 T.
- **Applying it.** `EPGFatShift -> {shiftEx, shiftRef}` or only the difference as a number (samples, fractional allowed,
  sign irrelevant because the profiles are symmetric). `ShiftPulseProfile` mirrors both profiles and shifts the refocusing profile of fat by interpolation.
  Leaving the shift out biased muscle T2 at 78% lipid by +6 ms in the phantom (§11).

### J-coupled fat (`EPGFatModel -> "Jcoupling"`)

- Only the lipid signal and the water fraction of adipose tissue change; the calibration and the fit are the same. In BIDS it is
  the config key `EPGFatModel`, default `"EPG"`.
- Six spin systems (`fatSystems`, [JcouplingTools.md](JcouplingTools.md) §5), each a `SequenceCPMG` train with hard
  pulses. `JcouplingFatLibrary` simulates them on a coarse grid (B1 0.3–1.0 step 0.1, four T2 values, every second slice
  sample), `JcouplingDictionary` interpolates over B1 and 1/T2 with the decay taken out and sums them. Both are cached
  per kernel session. The library is the expensive part, once per protocol. Equal protons are simulated as one group
  (`SimHamiltonianGroup`, [JcouplingTools.md](JcouplingTools.md) §2), and `JcouplingSliceState` skips slice positions
  without excitation; both leave the signal unchanged.
- **Coupling along the chain.** `JcouplingFatSystems` takes the six systems of `GetSpinSystem` and couples one more 1.3 ppm
  CH2 (`fatChainJ`, 7 Hz) to the CH2 of `fatEnd` and `fatDouble`. Without it the J loss of the late echoes comes back,
  which the measured signal does not do (Breitkreutz et al., NMR Biomed 2015, 10.1002/nbm.3387). The added protons come
  out of `fatMet`, so the total stays 101.4. More CH2 groups, or one at `fatStart`, give the same signal.
  `GetSpinSystem` itself is not changed, because the spectral basis functions use it.
- **Slice shift per spin.** Each spin has its own excitation and refocusing displacement,
  `{shiftEx, shiftRef} (4.7 − ppm)/3.4`. Coupled partners can lie several mm apart (5.3 against 1.3 and 2.0 ppm), so
  often only one of them is refocused and most of the J evolution cancels. With only the difference between the pulses
  the J decay of the first echoes is much too strong. The duration of the pulses hardly matters.
- **T2.** One T2fat, that of the 1.3 ppm resonance, with fixed ratios between the systems (`fatT2Ratio`). It reads
  200–230 ms where the single peak model reads 150–170 ms, so do not compare them, and set `DictT2fValue` to match
  without calibration.
- **J values are scaled.** `fatJScale = 0.71` multiplies the J matrix of the fat systems when the library is built, so 7 Hz
  acts as 5 Hz (user decision). A tuned value: with it one setting fits both tested protocols (Q28). `GetSpinSystem` keeps
  the published values, because spectral basis functions show J as peak splitting. The library is cached: use a fresh
  kernel after changing the constant.
- **Water in fat** is 10% with T2 20 ms. It belongs to this J scale: with unscaled J values 30 ms
  fitted better on one protocol and failed on the other. The amount and its T2 trade off in pure fat.
- **T2fat stays fixed per stack.** Fitted per voxel (`EPGFitFat -> True`) it reads too short in voxels with little fat
  (at the lower limit in more than half of them below 20% fat). Water T2 becomes 1–4 ms too low and scatters 2–10 times
  more: at 50% fat 3.5–5 ms instead of 0.5–1 ms.
- **Amplitude** is scaled to the slice average of `EPGSignal` and to one proton, so fat fractions stay comparable.
- Needs slice profiles, both shifts and `FatFieldStrength`; not for `"NLLS"` (`EPGT2Fit::jcoup`).
  `EPGRefocussingPhase` has no effect on this fat signal.

## 5. Dictionary (`CreateT2Dictionaryi`, `EPGDictionary`)

- Water signals: `T2Range` × `B1Range` (BIDS 251 × 36, T2 10–60 ms as in Keene, B1 down to 0.3 because thigh centres
  at 3 T reach B1 ≈ 0.35–0.5), each with the full profile. This is the expensive part, cached by `EPGDictionary` (EPG
  signals for any T1 and profile, also the calibration lipid signals) on `{echo, T1, profile, t2 values, b1 values,
  phase}`, so it is built once per kernel session.
- Fat signals come from `FatDictionary` (EPG or J-coupled), cached per T2fat. A new calibrated T2fat per subject takes
  about 1 s.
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
| `"2comp"` | B | lipid + water (`fatWatFr`), one free amplitude | T2water-in-fat, T2fat, B1 |
| `"2compF"` (default, BIDS) | C | lipid + water (`fatWatFr`) with T2 20 ms, one free amplitude | T2fat, B1 |

- **Fit by dictionary search** (replaced `FindMinimum`): lipid signals from `EPGDictionary` (cached per
  protocol, T2fat 100–300 ms or 20–300 for `"1comp"`, 1 ms step), mixed with the water-in-fat signal at the water signal
  fraction, one free amplitude per entry, best entry per fat voxel, median over voxels. Global, so no start-value
  dependence; under a second once cached.
- **B1 limited to 0.5–1.0 in the calibration.** In subcutaneous fat the summed cost has a second, lower minimum at the
  upper B1 bound (residual about 20% lower at B1 ≈ 1.45 on one stack). Most likely the model mimics something it lacks,
  such as fat J-coupling, with an unrealistic B1; the neighbouring muscle shows B1 ≈ 1. T2fat barely depends on it (142
  vs 143.5 ms; a limit of 1.0 or 1.1 differs at most 1 ms on five stacks, with both fat models), but the limited range
  keeps the logged calibration B1 physical.
- The water fraction is fixed on purpose (user decision, and Keene): a fitted fraction is too variable.
- Output `{median, sd}` per parameter. With fewer than 5 fat voxels: message `CalibrateEPGT2Fit::data`, no fit, and the
  defaults (`{160, 1}` for `"2compF"`, `{220, 1}` with the J-coupled model; `fatLipT2`). BIDS logs the calibrated values and writes them as `EPGCalibration` to the json,
  so a fallback shows as exactly these numbers.
- Only use `"2comp"`/`"2compF"` together with `DictT2IncludeWater -> True` (and `"1comp"` without), otherwise the
  calibration and the dictionary use different fat models.
- **T2fat precision matters.** Muscle T2 in fatty muscle is sensitive to T2fat: in the phantom a 5 ms error (160 instead
  of 155) moved muscle T2 at 78% lipid from 31.8 to 37 ms. The old `Ceiling[t2fval, 5]` did exactly that (Q7); the value is no longer rounded.

## 8. Recipes

- **Phantom test.** Build signals with `EPGSignal` on the profiles from `ShiftPulseProfile[GetPulseProfile[...][[1;;2]],
  shift]`: muscle `0.6 EPGSignal[..., {1400, 30}, ang, b1]`, adipose
  `0.85 EPGSignal[..., {365, t2f}, angS, b1] + 0.15 EPGSignal[..., {1400, 20}, ang, b1]`. Use a muscle disk with a thin
  adipose ring (for example radius 18 and 21 in a 48 × 48 image) so the fat mask finds the ring. Expected lipid
  fraction for adipose amplitude a: `0.85 a/(0.6 (1 − a) + a)`.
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
| `ProfileAtB1` | Relaxometry | angle profile at one B1, also used by `SimulateSliceEPG` with its full context |
| `FatDictionary` | Relaxometry | fat signals of the chosen `EPGFatModel` |
| `JcouplingDictionary`, `JcouplingFatLibrary`, `JcouplingSliceState` | Relaxometry | J-coupled fat signals: interpolated, coarse grid, one slice average; uses private functions of JcouplingTools |
| `JcouplingFatSystems`, `JcouplingAddChain` | Relaxometry | fat spin systems with one extra coupled CH2 and scaled J values |
| `ShiftPulseProfile` | Relaxometry | mirror profiles, shift the fat refocusing profile |
| `ErrorFunc2M`, `NonLinearEPGFit(i)` | Relaxometry | NLLS fit of T2 and B1 |
| `fatWatFr`, `fatWatT2`, `fatLipT2`, `MixFatWater` | Relaxometry | adipose tissue model, water fraction and fallback fat T2 per fat model |
| `fatSystems`, `fatT2Ratio`, `fatJScale`, `fatChainJ` | Relaxometry | constants of the J-coupled fat |
| `LeastSquaresC`, `PseudoInverseC`, `LeastSquaresErrorC`, ... | Relaxometry | compiled linear amplitude fits |
| `DictionaryMinSearch(i)`, `DictionaryB1Cost` | Relaxometry | dictionary search; per-voxel cost per B1 for pooling |
| `EPGT2Fit`, `CalibrateEPGT2Fit` | Relaxometry | main fit, T2fat calibration |
| `CreateT2Dictionary(i)`, `EPGDictionary` | Relaxometry | dictionary; cached signal table, distributes its own definitions |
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
| Q21 | mean of water T2 maps | **Open, proposal, analysis only.** Fits at the 60 ms bound give a false rise in the mean. The BIDS analysis already uses the median; downstream scripts must too. |
| Q22 | fat model test set | **Open, proposal.** Mixing of real low-fat muscle with B1-matched subcutaneous fat, synthetic muscles rebuilt from real per-voxel fat fractions, and the deep fat check give a ground truth for any fat model change. Proposed: keep them as the check before and after Q19 and Q20 (outside the repo). |
| Q23 | validation data | **Open, needs data.** The analysis behind Q18–Q20 used blocks, not muscles, and no Dixon. A dataset with Dixon and segmentations is needed to repeat it per muscle and to explain the low-fat T2 shift between toolbox 4.3 and 5.3. |
| Q24 | one peak per EPG (§3) | **Intentional.** The default fat is one shifted lipid resonance plus water in fat: simple and fast. The J-coupled model is the option (§4). |
| Q25 | EPG against Dixon fat fraction | **Open.** Highly correlated (muscle r 0.99) but the EPG reads higher, most at 30–50% fat (up to 17 points), with both fat models. Added fat in the mixing test is recovered, so the difference is probably in the signals; magnetization transfer from the other slices is a possible cause, not tested. |
| Q28 | fat model per protocol | **Open.** With the published J values the J-coupled model over-corrects water T2 on the 13 × 10 ms protocol, even without water in fat (+3 ms at 70% fat; +9 ms with 10% at 30 ms). The single peak with 15% water at 20 ms stays within 3 ms up to 80% fat on both tested protocols (10%: down to −7 ms). BIDS keeps `"EPG"`, now with 15% (user decision). Real subcutaneous fat wants about half of the simulated J loss on both protocols (0.4–0.9 at 7.6 ms, 0.3–0.5 at 10 ms with 8% water in fat). At 7.6 ms the loss is small (4% of echo 1 at echo 4) and the error hardly shows, at 10 ms it is 10%. Ruled out: the CPMG code (equal to an independent density matrix simulation), instant against shaped pulses, the pulses of the protocol, an error shared with muscle water, and the fat composition (the 10 ms data want 0.5–1 double bonds, Dixon measures 2.9 in the same fat), the T2 ratios of the fat groups, and a wrong ratio between the slice gradients (no value improves both protocols and the muscle fit). A fat shift 1.25–1.5 times larger at the same slab thickness fits both protocols better, but needs pulses with a 20–33% lower bandwidth, while the simulated excitation agrees with the protocol within 3%: a tuning factor, do not build it in. No missing scale factor: J, ppm, slice shift, proton weights and crusher phases all match a known answer. J values × 0.71 fit pure fat of both protocols best (the effect goes with J²), × 0.5 or frequencies × 0.5 or 2 do not. In the mixing test J × 0.71 with 10% water at 20 ms stays within 2.5 ms up to 80% fat on both protocols. The lowest published J values (chain end 7.5, allylic 6.5, glycerol 4.4 and 5.6 Hz) explain only a part: 6.5 ms error at 70% fat on the 10 ms protocol instead of 9. So × 0.71 is tuning, chosen on the same stacks, and is built in as `fatJScale`; check it on new data or an oil phantom before making `"Jcoupling"` the default. Reason unknown. One more coupled CH2 (§4) removes part of the difference: J × 0.71 with 10% water at 20 ms then stays within 1 ms up to 80% fat on both protocols (four stacks at 7.6 ms, one at 10 ms). Published J values with that CH2 still fail on the 10 ms protocol (6.5 ms error with 5% water, 15.5 ms with 10%). |
| Q29 | residual of the B1 simulated profile | **Open.** In real low-fat muscle the residual is 7–19% higher than with the scaled profile, in all tested stacks, although the profile matches a full pulse simulation. The pulses of the scanner may differ from their description. |

Ask the user before fixing an open one.

## 11. Log: fixed quirks and validation

Kept so they are not fixed again.

| # | Where | Status |
| --- | --- | --- |
| Q1 ✔ | `GetPulseProfile` `FatFieldStrength` | **Fixed.** Divided both slice thicknesses by the excitation bandwidth (1.53 mm instead of 1.28 mm for the example pulses). |
| Q2 ✔ | BIDS `EPGT2` shift | **Fixed.** Own formula with hard-coded 3 T, rounded to whole samples, negative shifts dropped. Now uses `GetPulseProfile` with the json field strength (3 T if missing). |
| Q3 ✔ | `shift > 0` guards | **Fixed.** `CalibrateEPGT2Fit` and `CreateT2Dictionaryi` now apply any non-zero shift. |
| Q4 ✔ | water in adipose tissue | **Fixed.** Used `T1fat`; now `T1m`, through `MixFatWater`. |
| Q5 ✔ | `"2comp"`, `"2compF"` | **Fixed.** Free water amplitude, so not Keene B/C and a different fat model than the dictionary. Now a fixed water fraction. |
| Q6 ✔ | fat fraction | **Fixed.** Was the adipose tissue fraction; now the lipid fraction (`DictT2IncludeWater -> True`). Changes BIDS results by about −10% relative. |
| Q7 ✔ | `t2fval` rounding | **Fixed.** `Ceiling[t2fval, 5]` (to reuse dictionaries) turned 155.00000006 into 160 and always biased T2fat upward. Now not rounded at all: only the water dictionary is cached, the fat part is rebuilt each call. |
| Q8 ✔ | empty fat mask | **Fixed.** `step = 0` broke the subsampling and the fits ran on nothing. Now no fit, defaults returned. |
| Q15 ✔ | B1 smoothing | **Fixed.** The median filter of voxelwise B1 set the background to 1 and could not remove noise on the B1 > 1 plateau. Replaced by pooled cost (§6). The plateau itself is physics: pooled patches can still sit at the upper bound. |
| Q20 ✔ | adipose stand-in (§4) | **Fixed.** Fat was only one lipid peak with 10% water, which stands in for J-coupling. Now `EPGFatModel -> "Jcoupling"` as an option. |
| Q26 ✔ | B1 and the slice profile | **Fixed.** The angle profile was multiplied by B1, up to 30% error in an echo at B1 0.4. Now simulated per B1 (§3). Changes B1 maps, hardly the T2 of low-fat muscle. |
| Q27 ✔ | B1 on both sides of 1 | **Fixed.** With the B1 simulated profile, signals at B1 = 1 − x and about 1 + x are nearly equal (0.8 and 1.15 differ 0.9%), so the fit could pick the wrong side: B1 rose to 1.3 around a dark spot and then jumped to 0.5. All ranges now end at 1.0 (up to 1.1 still left a rim). |

### Validation (synthetic phantom)

Pulses from the BIDS example, thk 8 mm, 17 echoes × 10 ms, B1 0.85, muscle T2 30, T2fat 155, adipose 90/10 (also in the fit), shift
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

### Validation (B1 profile and J-coupled fat)

- Echo trains against a simulation with the shaped pulses and gradients: within 2% of echo 1 for B1 0.4–1.3.
- A single angle profile as input gives exactly the maps of the code before Q26 (phantom, `EPGFitFat` True and False).
- J-coupled fat against a separate calculation with the same slice shifts: within 0.2% of echo 1.
- Real subcutaneous fat (five stacks), systematic misfit with 5 / 10% water: J-coupled 0.20 / 0.32% of echo 1, single peak
  0.83 / 0.43%.
