# HarmonicDenoiseTensor (DenoiseTools.wl)

Denoises the fibre directions of a muscle by fitting a vector field without rotation inside the muscle mask
(Levin et al., 10.1016/j.media.2011.01.005). Used by the tractography step of Muscle-BIDS
([MuscleBidsTools.md](MuscleBidsTools.md) §7.6).

## 1. Rules

- Only the directions change. The eigenvalues, so MD and FA, stay as measured (§2).
- One fit function `FitLoop` for both phases. Do not split it again.
- `MaxIterations` is a list of two numbers, `{harmonic, sources}`. The number of steps is part of the method: more steps
  fit more noise (§2).
- Keep the three background fields and the 12 mm kernel, also when one field looks better in a simple shape (§4, Q2).
- Everything runs per muscle in subkernels: a new helper must be added to the `DistributeDefinitions` list.

## 2. How it works

`HarmonicDenoiseTensor` crops each muscle, selects the voxels with FA and MD in range as trusted, and calls
`HarmonicDenoiseTensorI` per muscle, largest muscles first over the kernels.

1. `MakeGradientLaplacian`: sparse gradient G and Laplacian L on a staggered grid, scaled for the voxel size. There is one
   potential per axis, so **three background fields**, as in the paper.
2. `MakeRBF`: the radial basis functions (sources and sinks) as 1D Gaussian kernels in mm per axis. `RBFToVectors` and its
   transpose `VectorsToRBF` smooth the box around the muscle axis by axis, so no large matrix is stored.
3. `HarmonicStart`: least squares fit to the main eigenvectors, aligned with the main direction of the muscle, with
   conjugate gradients inside the harmonic constraint.
4. Harmonic phase: `FitLoop` maximizes the diffusion along the vectors, `NullSpaceProjection` keeps each step harmonic.
5. Source phase: `FitLoop` again, with the harmonic field as fixed base and the amplitudes of the basis functions as
   unknowns.
6. The tensors are rebuilt from the new directions and the measured eigenvalues.

`FitLoop` uses momentum (10.1137/080716542). The step size follows from the gain of the matrices (power iteration from a
fixed random vector) and the largest eigenvalue spread of the tensors, so there is no step size to set.

The number of steps works as regularization: the smooth field is found first, the noise later. That is why there is no
tolerance and no stop rule.

Outputs: the denoised tensor, the three background potentials (`con`) and the amplitudes (`amp`). `amp` holds the source
phase only. It is scaled per muscle, extends outside the muscle by the kernel, and is summed where muscles overlap, so it is
not a measure of the sources inside a muscle.

## 3. Function index

| Function | Does |
| --- | --- |
| `HarmonicDenoiseTensor` | public, loops over the muscles, puts the results back in the volume |
| `HarmonicDenoiseTensorI` | one muscle |
| `MakeGradientLaplacian`, `MakeRBF` | operators |
| `RBFToVectors`, `VectorsToRBF`, `SmoothRBF` | basis functions to vectors and back |
| `FitHarmonicBasis`, `HarmonicStart`, `FitLoop` | the fit |
| `MakeSolver`, `NullSpaceProjection` | harmonic constraint |
| `GetDiffusionValues`, `GetObjectiveGradient` | objective, diffusion along the vectors, and its gradient |

## 4. Quirks

- Q1 (intentional): very small muscles have few trusted voxels and are less reliable. No separate treatment.
- Q2 (intentional): in simulated V and W shapes one background field follows the internal aponeurosis better, in measured
  muscles three fields are better. The real muscles decided.
- Q3 (intentional): large artifacts, such as a fat shift through a muscle, are not recognised. The field follows them.
- Q4 (intentional): no cost on the amplitudes and no wide-to-narrow kernels: neither lowered the error. A kernel of 6 mm
  fits noise, 24 mm hardly adds anything to the harmonic field.
