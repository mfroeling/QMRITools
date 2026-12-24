# JcouplingTools: density matrix simulation of J-coupled spins (for agents)

Code map of `QMRITools/Kernel/JcouplingTools.wl`: spin systems, the Hamiltonian, pulses, evolution, spoiling, the
sequences and the readout. It feeds the spectral basis functions of `GetSpectraBasisFunctions` (SpectroTools.wl), and
through them AMARES fitting, and the J-coupled fat model of the EPG T2 fit ([EPGT2.md](EPGT2.md) §4). Index of
all agent docs: [AGENTS.md](../AGENTS.md). House style: [CodeStyle.md](CodeStyle.md). Find functions with a grep for
`^Name\[`.

- Method: density matrix simulation as in Landheer et al., NMR Biomed 2019, 10.1002/nbm.4129, and Stokes et al., MRM 2013,
  10.1002/mrm.24340 (cited in the `SimHamiltonian` usage).
- Fat spin systems: Froeling & Heskamp, NMR Biomed 2024, 10.1002/nbm.5217 (Figure 1, six spin systems). The split into six small
  systems is a manual version of the fragmentation of Castillo et al., J Magn Reson 2011, 10.1016/j.jmr.2010.12.008, without
  its correction for the removed weak couplings.
- Fat composition: Hamilton et al., JMRI 2017, 10.1002/jmri.25453 (adipose tissue triglyceride composition at 3 T).
- J-coupling in CPMG: Allerhand, J Chem Phys 1966; Stables et al., J Magn Reson 1999; Hardy et al., JMRI 1992.
- Equal protons as one larger spin (composite particle model): Diehl, Jones & Bernstein, Can J Chem 1965, 10.1139/v65-011.
- Coherence pathways and spoiling: Bodenhausen, Kogler & Ernst, J Magn Reson 1984.

---

## 1. Rules

- Times in **seconds** (the EPG code uses ms), angles in degrees, shifts in ppm, J in Hz, B1 as a factor.
- The readout phase (−90 in `SimReadout`, −1 in `SimSignal`) keeps the basis sets of the old convention (§3, §8 Q1).
- `SimSpoil` keeps every element with total coherence order zero, also zero-quantum coherences (§4).
- Use `SequenceCPMG` for a crushed multi-echo spin echo. `SequenceTSE` and `SequenceSpinEcho` have no crushers: they
  simulate one isochromat (§4, Q2).
- The fat composition is fixed in one place in `GetSpinSystem` (§5). Proton totals must stay 6·cl − 2·db + 2 per
  triglyceride.

## 2. How it works

```
sys          = GetSpinSystem["lac"]  or  MakeSpinSystem[name, ppm, {{{i, j}, J}, ...}, scales]
{din, ham}   = SimHamiltonian[sys, FieldStrength -> 3, SimNucleus -> "1H"]     (din = thermal state Fz, ham = structure)
dout         = SequencePulseAcquire | SequenceSpinEcho | SequenceSteam | SequenceTSE | SequenceSpaceEcho [din, ham, ...]
douts        = SequenceCPMG[din, ham, {te, nEcho}, {t1, t2}, {ex, ref}, b1]     (one state per echo, SimSignal on each)
sig          = SimSignal[dout, ham]      or   {fids, d} = SimReadout[dout, ham, ...]   (fid and spectrum)
```

- **Spin system**: `{sysJ, sysS, scale, sysSi, names, it, name}`: J matrix (upper triangle, Hz), shifts relative to
  `CenterFrequency`, a weight per spin (protons it stands for), absolute shifts, labels, indices, name.
- **Basis**: product basis of 2^n states, built from `Permutations` of ±1/2. `Ix`, `Iy`, `Iz` per spin and the totals
  `Fx`, `Fy`, `Fz` are in the structure. The density matrix is 2^n × 2^n, so cost grows as 4^n to 8^n.
- **Hamiltonian**: chemical shift plus full I·I coupling (strong coupling included). The eigensystem is stored, and
  `SimEvolveM` builds exp(−iHt) from it as `Transpose[U] . D . Conjugate[U]` (`Eigensystem` returns rows).
- **Grouped spins** (`SimHamiltonianGroup`, private): protons with the same shift, scale and couplings act as one larger
  spin: a CH2 as spin 1 or 0, a CH3 as spin 3/2 (once) or 1/2 (twice). It returns `{din, ham}` for every combination,
  with the keys that `SequenceCPMGi` and `SimSignal` need; the total signal is the sum over the combinations, exact and
  with much smaller matrices (`fatStart` at most 27 instead of 64). `"shifts"` and the flip angles are then per group. The
  two protons of a glycerol CH2 have different couplings and stay separate. Used by the J-coupled fat of the EPG fit.
- **Pulses**: hard pulses. `SimRotate[din, ham, angle, phase]` rotates all spins about an axis at `phase` in the
  transverse plane, `angle` is one value or a list with one angle per spin (matrix from `SimRotateM`). `SimAddPhase` is a rotation about Fz: what a gradient does at one position.
- **Readout**: `SimSignal` gives −Tr(ρ·Σ scale·I−)/2^n (§3); `SimReadout` evolves in steps of 1/bandwidth and applies the line
  shape. `ReadoutOutput -> "each"` gives a signal per spin.

- **Matrix types** (`PackComplex`, `SimApply`): the density matrix and the rotation matrices are normal packed complex
  arrays, the evolution propagator stays sparse (mostly zeros, 10× faster to build for 10 spins). Do not `Chop` the
  density matrix: that unpacks it. Every propagator is applied with `SimApply`.
- **Parallel kernels**: public functions are `ReadProtected`, so `DistributeDefinitions` does not send them. Use the
  private `SequenceCPMGi`, distribute it together with its helpers by full name (`SimApply`, `SimRotateM`, `SimPhaseM`,
  `SimEvolveM`, `PackComplex`; missing ones give an unevaluated result without a message), and convert the sparse matrices of the structure with `Normal` first: sparse ones crash the
  subkernels.

## 3. Sign convention

- Standard rotating frame: H = 2π·ν·Iz + 2πJ·I·I per pair (ν the offset in Hz), propagator exp(−iHt), `SimRotate` a
  rotation by +α. The AX spin echo gives cos(πJ·TE) and −sin(πJ·TE) as in de Graaf (appendix A.4).
- The readout keeps the phase of the earlier, mirrored convention, so basis sets and spectral fits did not change:
  `ReadoutPhase` defaults to −90 in `SimReadout`, and `SimSignal` multiplies by −1 (commented in the code). Do not remove
  either without checking `GetSpectraBasisFunctions` (§8 Q1).

## 4. Spoiling and crushers

- A spoiler or crusher gradient adds a phase proportional to the total coherence order; averaging over the voxel removes
  every element whose row and column differ in total Fz. `SimSpoil` keeps exactly the elements with equal total Fz,
  which includes zero-quantum coherences between coupled spins (as in real STEAM, where they survive the mixing-time
  spoiler).
- `SequenceSteam` replaces the dephasing gradients by averaging four `SimAddPhase` steps (0, 90, 180, 270).
- `SequenceCPMG` simulates the whole train for a set of crusher phases and averages the states. Spoiling after each echo
  instead would remove the stimulated echoes. Evolution, crusher and pulse are the same for every echo, so they are one
  matrix per phase.
  - Number of phases: the first odd number above nEcho. Without longitudinal magnetization after the excitation only even
    dephasing orders reach an echo, so an odd number averages like twice as many. Exact for one spin; for the fat
    systems the error is below 3e-4 of the first echo (2e-3 for `fatGly`) at 17 echoes and 104° refocusing.
  - Longitudinal magnetization left by the excitation is removed: with perfect crushers it never forms an echo. T1
    recovery is left out for the same reason, so do not use the longitudinal part of the output.
  - Relaxation: one T1 and T2 per spin system; T2 for every element with nonzero total order, T1 for zero order, which
    includes zero quantum (simplification).
  - One slice position per call. A slice profile is a loop over positions, with one refocusing angle per spin for the
    chemical shift displacement. Give each spin its own excitation angle too: coupled partners in different slices lose
    most of their J modulation.

## 5. Spin systems (`GetSpinSystem`)

- Metabolites: `glu`, `lac`, `lac2`, `gaba`; ³¹P: `ATP`, `PCr`, `Piin`, `Piex`, `PE`, `PC`, `GPE`, `GPC`, `PtdC`, `NAD`,
  `UDPG`, `PPA`; singlets `water`, `H2`/`HDO`, `GlcD`, `GlxD`, `LacD`, `Na`.
- **Fat** (Froeling & Heskamp 2024, Figure 1D). Fixed composition `{cl, db, idb} = {17.5, 2.8, 0.75}`, adipose values
  of Hamilton 2017, close to the subcutaneous estimate of the paper.

| System | Paper group | Spins (ppm) | J (Hz) | Scale per spin |
| --- | --- | --- | --- | --- |
| `fatEnd` | 1 end | A×3 0.89, B×2 1.30 | AB 8 | 3 |
| `fatMet` | 2 chain | B 1.30 | – | 6(cl−6) − 12db + 6idb |
| `fatDouble` | 3 double bond | B×2 1.30, C×2 2.03, D 5.32 | BC 7, CD 6.2 | 2(db − idb) |
| `fatDouble2` | 4 interrupted double bond | E×2 2.76, D×2 5.32 | DE 1 | idb |
| `fatStart` | 5 start | B×2 1.30, F×2 1.58, G×2 2.25 | BF 7, FG 7.1 | 3 |
| `fatGly` | 6 glycerol | I×2 4.30, J×2 4.07, H 5.22 | HI 7, HJ 7, IJ −12 (geminal) | 1 |
| `fatAll` | all ten peaks | A–J, one spin each | the nine couplings above | the peak counts |

- **Source of the J values** (DOI as a comment in each system): `glu` and `lac` Govindaraju 2000, `gaba` Near 2013
  (10.1002/mrm.24572, all values equal), `ATP` Jung 1996, fat Stokes 2013 (10.1002/mrm.24340, Table 1: estimates from
  literature, spectra and ChemDraw, rounded here). Unknown for `lac2`, `NAD` and `UDPG`. Fairgrieve-Park 2019
  (10.1002/nbm.4021) gives lower glycerol values: 4.4 (4.30 ppm), 5.6 (4.07 ppm) and 11.91 Hz geminal. The EPG fat
  model scales these J values (`fatJScale`, [EPGT2.md](EPGT2.md) §4); do not change them here for that.
- The six systems are the fast model (at most 6 spins). `fatAll` puts one spin per peak in one 10-spin system: 1024 ×
  1024 matrices, about 12 s for the Hamiltonian and 16 s per spin echo. Use the six systems for dictionaries.
- Sum of scale × spins over the six systems, and of `fatAll`, is 6·cl − 2·db + 2 = 101.4.

## 6. Function index

| Function | Role |
| --- | --- |
| `GetSpinSystem`, `MakeSpinSystem`, `SysToMat`, `SysTable` | spin systems, J matrix, table view |
| `SimHamiltonian` | operators, Hamiltonian and its eigensystem |
| `SimHamiltonianGroup`, `SimSpinMatrix` | the same for grouped equal protons, several small systems; matrices of any spin |
| `SimEvolve`, `SimEvolveM` | free evolution (propagator from the eigensystem) |
| `SimRotate`, `SimRotateM`, `SimAddPhase`, `SimPhaseM`, `SimSpoil` | hard pulse, z rotation, spoiling |
| `PackComplex`, `SimApply` | packed matrix, apply a propagator to the density matrix |
| `SequencePulseAcquire`, `SequenceSpinEcho`, `SequenceSteam`, `SequenceTSE`, `SequenceCPMG`, `SequenceSpaceEcho` | sequences |
| `SimSignal`, `SimReadout` | signal and fid/spectrum readout |

Callers: `GetSpectraBasisFunctions` (SpectroTools.wl), `AmaresTools.wl` (ATP labels from `GetSpinSystem`).

## 7. Quirks: open and intentional

| # | Where | Status |
| --- | --- | --- |
| Q2 | `SequenceTSE`, `SequenceSpinEcho` | **Intentional.** No crushers: one isochromat, differs from `EPGSignal` below 180° refocusing. Use `SequenceCPMG` for a crushed train. |
| Q4 | `SimHamiltonian` structure | **Open, harmless.** Key `"sates"` (typo), `"shifts_rad"` holds the J matrix, `"weight"` and `"weightI"` are never set, and `MatrixForm@Table[...]` is used only for its side effect. |

Ask the user before fixing an open one.

## 8. Log: fixed quirks and validation

| # | Where | Status |
| --- | --- | --- |
| Q6 ✔ | `SimEvolveM` | **Fixed.** `Transpose[U] . D . U` was only right for real eigenvectors; now `Transpose[U] . D . Conjugate[U]`, exact (2e-15) for a complex Hermitian H. |
| Q7 ✔ | `SimSpoil` | **Fixed.** Kept only the diagonal and so also removed zero-quantum coherences. Now keeps all elements with equal total Fz. Changes STEAM basis functions of coupled spins. |
| Q1 ✔ | sign convention | **Fixed.** H was the negative of the standard rotating-frame H and `SimRotate` rotated by −α (a consistent mirror image). Now standard; `ReadoutPhase` −90 and −1 in `SimSignal` keep the basis functions identical (1H pulse-acquire and STEAM, 31P: relative difference below 2e-10). |
| Q8 ✔ | fat spin systems | **Fixed.** `fatGly` had a 4.45 ppm pair; `fatAll` lacked 2.76, 5.22, 4.30 and 4.07 ppm; J values and scales were rounded. Now the shifts and J values of the paper and scales from the fixed composition. |
| Q3 ✔ | `SimRotate` | **Fixed.** Only one flip angle for all spins; now also a list with one angle per spin. |
| Q5 ✔ | `SequenceSpaceEcho` | **Fixed.** `SyntaxInformation` had `"ArgumentPattern"` (missing s). |
| Q9 ✔ | usages | **Fixed.** The sequences and `ReadoutMethod` said ms, the code needs seconds. |
| Q10 ✔ | `SequenceTSE` | **Fixed.** The loop started at 0 and returned nEcho + 1 echoes. |
| Q11 ✔ | `glu` | **Fixed.** J between 3.74 and 2.12 ppm was 5.84 Hz (the glutamine value); now 4.651 as in Govindaraju 2000. Changes the glutamate basis functions slightly. |

### Validation

- `SimHamiltonianGroup`: the echo train of all six fat systems, with an angle per group, equals `SimHamiltonian` to 2e-14.
- Hahn echo of an AX system equals an independent Kronecker-product calculation to 1e-8; AB transitions match the
  analytic lines.
- CPMG of an uncoupled spin with 180° refocusing equals `EPGSignal` up to a constant factor.
- `SimSpoil`: the Fz order equals the diagonal of `Fz` for 4–6 spins; zero quantum kept, double quantum removed, Iz kept.
- `SequenceCPMG`: one spin equals `EPGSignal` (constant factor 1/4) to 1e-15 at 8 echoes, refocusing 60–180°, B1 0.7 and
  1, T2 30 and 150 ms. At 17 echoes and very low angles the difference (5e-3 at 42°) comes with the state truncation of
  `EPGSignal`. AX, strongly coupled AB and A2BC with an angle per spin equal an independent Kronecker-product simulation
  with 200 phases to 3e-4 or better. AX at 180° equals `SequenceTSE`.
