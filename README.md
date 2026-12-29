# EnKF_analysis

Fortran ensemble Kalman analysis routines for stochastic and deterministic
(square-root) updates, with observation-space and projected subspace inversion,
mean-preserving rotations, inflation, iterative ensemble smoothing (IES),
ES-MDA, and an example of global/local analysis.

## Build and test

Requirements: a Fortran compiler, BLAS and LAPACK. The original 1D example also
requires FFTW3 and the companion [EnKF_sampling](https://github.com/geirev/EnKF_sampling)
repository in a sibling directory.

On Ubuntu with GNU Fortran:

```sh
sudo apt install gfortran libblas-dev liblapack-dev libfftw3-dev
git clone https://github.com/geirev/EnKF_sampling.git
git clone https://github.com/geirev/EnKF_analysis.git
cd EnKF_analysis
make -C lib -j
make -C test -j BINDIR="$HOME/bin"
"$HOME/bin/testEnKF"
```

Only the second make invocation requires the sampling library. The test makefile
builds both libraries if necessary. BUILD can be specified to use a different
build directory; for example `make -C lib BUILD=/path/to/application/build`.
Use a clean/separate build directory when changing compiler or precision flags.
`DEBUG=1` enables array checks and floating-point traps with GNU Fortran.
`CF90`, `FFLAGS`, `LINKFLAGS`, `LIBS`, and `SAMPLING_DIR` can be overridden.

### Compilation options

Both Makefiles compile the original uppercase `.F90` files directly in
the selected build directory. Compiler-managed preprocessing replaces the
old `MODEL.CPP` files and generated intermediate `.f90` sources. Pass any
preprocessor definitions using `CPPFLAGS="-DNAME"` (no definitions are
required by the current EnKF analysis sources).

Plain `make` still builds the library (or builds and installs the test
example), and now displays the available options and selected flags.
`make help` displays options without compiling.

```sh
make -C lib help
make -C lib -j8 DEBUG=1
make -C lib -j8 COMPILER=gnu SHOW_OPTIONS=0
make -C lib -j8 COMPILER=nvhpc
make -C test -j8 BINDIR="$HOME/bin"
```

GNU Fortran is the default. The optional LBM-style `GFORTRAN=1` or
`GFORTRAN=0` selects GNU or NVIDIA Fortran, respectively (use either this
switch or `COMPILER`, not both). All configurations require double-precision
default REAL for the analysis BLAS/LAPACK interface. The default GNU flags
retain `-fdefault-real-8`; NVIDIA uses `-r8`. Custom `FFLAGS` must retain
the appropriate precision option. The test Makefile calls the updated
EnKF_sampling library build with `PRECISION=double`.

The Makefiles track compiler flags to rebuild when settings change.
`make new` regenerates source and local module dependencies without
preprocessing with a separate external command. Dependencies from the two
libraries are ordered before the test sources for parallel compilation.
Use a separate BUILD for concurrent builds with different settings.

The deterministic regression suite requires only BLAS and LAPACK:

```sh
make -C lib check
# or
bash test/regression/run.sh
```

It uses an isolated temporary build and exits with a nonzero status on failure.

## Calling the library

The analysis subroutine is provided by module `m_analysis` in
`lib/m_analysis.F90`. The argument list and the numerical algorithms are
unchanged. Import the module in every calling procedure:

```fortran
use m_analysis, only: analysis
! Declare arrays and other arguments as usual.
call analysis(A, R, E, S, D, innov, ndim, nrens, nrobs, verbose, &
              truncation, mode, lrandrot, lupdate_randrot, lsymsqrt, &
              inflate, infmult, ne)
```

The library uses real arrays with double-precision BLAS/LAPACK. Compile the
caller and the library consistently (GNU Fortran: `-fdefault-real-8`). Make
the generated `m_analysis.mod` available to the compiler, for example
with `-I/path/to/EnKF_analysis/build`; link with `libenkfanalysis.a`
and BLAS/LAPACK.

**Migration from the external routine:** remove any old `external analysis`
or manually declared interface for `analysis`, import `m_analysis` instead,
and recompile the application. The old external symbol is no longer provided.
Remove `lib/analysis.F90` when upgrading by copying files. Use a clean build
directory to avoid stale objects or module files.

### Common ensemble interface: A, D, Y

The new module `m_assimilation` provides a model-independent interface.
The existing `m_analysis::analysis` routine and its argument list are
unchanged. New applications can supply the three physical ensembles directly:

| Argument | Dimensions | Meaning |
|---|---|---|
| `A` | ndim by N | Model ensemble, with member index last; updated in place |
| `D` | m by N | Perturbed observations, **not innovations** |
| `Y` | m by N | Measurements predicted from the current model ensemble |

Here N = nrens and m = nrobs. No centering or whitening is required at the
call site. Internally, with the mean taken over ensemble members,

- `d = mean(D)`;
- `E = D - d` (centered error perturbations);
- `R = E*transpose(E)/(N-1)` (sample observation-error covariance);
- `S = Y - mean(Y)` (unnormalized observation anomalies);
- `innov = d - mean(Y)` and `H = D - Y`.

Supply centered perturbations around the actual observation vector if its
mean must equal that vector exactly. D and Y are not modified by
`assimilation`, `ies_step` or `esmda_step`.

#### Single EnKF or ES analysis

```fortran
use m_assimilation, only: assimilation
! A(ndim,nrens), D(nrobs,nrens), Y(nrobs,nrens)
call assimilation(A,D,Y,ndim,nrens,nrobs,mode=13,truncation=0.99)
```

The new routine supports all seven analysis modes (10, 11, 12, 13, 21,
22, 23) and delegates to the existing analysis implementation. Optional
keywords `verbose`, `lrandrot`, `lupdate_randrot`, `lsymsqrt`, `inflate`,
and `infmult` correspond to the legacy arguments. By default, there is
no inflation or rotation, and the symmetric square root is used.

A known covariance can optionally be passed with `R_known=R` (full symmetric
matrix), or `sigma=obs_std` (diagonal covariance, with standard deviations
rather than variances). Supply at most one. By default, covariance-based modes
use the sample R. The exact mode 10 performs Cholesky whitening internally.

**High-dimensional observations:** sample R has rank at most N-1. Exact
mode 10 therefore requires a known positive-definite covariance or diagonal
standard deviations when m >= N, or if the sample R is otherwise singular.
Modes 13 and 23 instead operate directly on the centered error ensemble E;
they do not allocate a dense m-by-m R. If supplied with `R_known` or `sigma`,
they use it for whitening/preconditioning, not to replace E in the inversion.
Without those options they operate in the supplied observation coordinates.
For truncated inversions the choice of scaling can affect the approximation.

#### ES-MDA

The routine `esmda_step` is an alternative stochastic analysis based on
one call to the IES kernel. Modes 10 (exact) and 13 (sampled) are supported.
Each step starts from the current ensemble (a new prior) with W=0 and unit
step length. For inflation alpha, the library uses

```text
D_alpha = d + sqrt(alpha) * E
R_alpha = alpha * R
```

The supplied D must contain **uninflated** perturbations; the routine
inflates these internally. Use the same measurement vector d at all steps,
generate fresh centered perturbations for each step, and choose alpha values
such that sum(1/alpha)=1. A single step with alpha=1 is ES.

For example, in a caller-managed experiment:

```fortran
use m_assimilation, only: esmda_step
! nmda >= 1. Before each call, run the model to obtain Y and
! generate a fresh uninflated perturbed observation ensemble D.
do iter=1,nmda
   call predict(A,Y,ndim,nrens,nrobs)
   call generate_perturbed_observations(D)
   call esmda_step(A,D,Y,ndim,nrens,nrobs,alpha=real(nmda), &
                   mode=13,truncation=0.99,sigma=obs_std)
enddo
```

The model and sampling operations in this example are supplied by the
application. EnKF_analysis itself has no dependency on EnKF_sampling or on a
specific model.

For an in-process model, `esmda_solve` is an optional driver:

```fortran
use m_assimilation, only: esmda_solve
! Dseq(nrobs,nrens,nmda) contains the independently perturbed ensembles.
! Y contains the initial predicted measurements from A.
call esmda_solve(A,Dseq,Y,ndim,nrens,nrobs,nmda,predict, &
                 mode=13,truncation=0.99,sigma=obs_std)
```

The driver defaults to alpha=nmda and accepts an optional `alpha(:)`
sequence satisfying the reciprocal-sum condition. It evaluates the
forward-model callback after each step, including the final step, so A and
Y are consistent on return. The callback must have the interface

```fortran
subroutine predict(A,Y,ndim,nrens,nrobs)
   integer, intent(in) :: ndim,nrens,nrobs
   real, intent(in) :: A(ndim,nrens)
   real, intent(out) :: Y(nrobs,nrens)
   ! Run model and evaluate the observation operator for every member.
end subroutine
```

Use the step interface rather than allocating Dseq if the perturbation
ensembles are generated on demand or the forward models run externally.

#### Iterative ensemble smoother (IES)

The IES iterations use one fixed original prior ensemble A0 and the
transformation X = I + W/sqrt(N-1). The coefficient matrix W(N,N) is
initialized to zero and retained between accepted iterations. D remains
fixed during an IES sequence.

For external forward simulations, `ies_step` proposes a trial update and
`ies_cost` evaluates its cost after a new model simulation:

```fortran
use m_assimilation, only: ies_step, ies_cost
! At begins from A0; Y corresponds to the current accepted W and model ensemble.
! D does not change between trials.
Wtrial=W
call ies_step(At,D,Y,Wtrial,ndim,nrens,nrobs,steplength, &
              mode=13,truncation=0.99,sigma=obs_std,A0=A0)
call predict(At,Ytrial,ndim,nrens,nrobs)
call ies_cost(D,Ytrial,Wtrial,nrens,nrobs,trial_cost,sigma=obs_std)
! Accept (At,Ytrial,Wtrial) together, or reject and retain (A,Y,W).
```

If A0 is not passed, the first argument At must already contain the
original prior ensemble (not its current updated value).
The cost is the sum of squared coefficients and whitened residuals over
all members (twice the quadratic objective). Use the same covariance
metric for all trials. The reusable `m_ies_steplength::accept_trial`
routine accepts a nonincreasing finite cost, and halves the step length
on rejection.

An optional driver performs the accept/reject loop when the forward
simulation is available as a callback:

```fortran
use m_assimilation, only: ies_solve
! A starts from the original prior; Y contains the initial predictions.
! W(nrens,nrens) is an output; costs(max_trials) is optional.
call ies_solve(A,D,Y,W,ndim,nrens,nrobs,predict,max_trials, &
               steplength=0.4,mode=13,truncation=0.99,sigma=obs_std, &
               cost_history=costs,ntrials=ntrials)
```

The driver fixes the initial observation-error whitening, starts W at zero
and uses the original prior for every trial. Rejected trials do not modify
the accepted A, Y or W. It stops after `max_trials` (including rejected
trials) or when the step length drops below `min_steplength` (default 0.01).
The cost history records the accepted cost after each trial, with unused
entries filled by the last accepted cost. Success means the requested
procedure completed, not necessarily convergence.

The driver and `ies_cost` require a positive-definite covariance for the
cost even with mode 13. For high-dimensional observations, provide
`R_known` or `sigma` explicitly. The basic `ies_step` can instead use
mode 13 without a dense covariance or cost evaluation. To use the same
metric as the driver in a manually managed loop, supply the same covariance
to both `ies_step` and `ies_cost`.

The low-level `m_ies::ies(Y,D,W,nrens,nrobs,steplength,mode_analysis,truncation)`
signature is retained from EnKF_MS. It assumes that the input observation
ensembles already use the intended common scaling (whitened for mode 10).
It updates W only, using the original ensemble-space formulation. It skips
the dense Omega solve when W is zero. The module also exports
`ensemble_transform` and `apply_coefficients` for applying W to a state or
trajectory ensemble.

#### Errors and library dependencies

All high-level routines support an optional integer `info` result:
0 = success, 1 = invalid inputs, 2 = covariance cannot be used,
3 = numerical/forward-model failure. If absent, detected errors terminate
with an error message. The legacy LAPACK/SVD helpers retain their established
fatal-error behavior for failures inside those helpers. Forward-model callbacks
are responsible for handling their own simulator failures (a nonfinite
prediction is rejected by the IES driver).

Only BLAS and LAPACK are needed for the library, including the new
smoothers. The new drivers do not implement spatial localization, adaptive
inflation, square-root IES or Levenberg–Marquardt damping. Those options
are separate from the existing analysis routine.

Regression tests compare the A,D,Y interface with an independent observation-space
reference, including the stochastic and square-root modes, exact/sample
inversions, IES fixed points and rejected trials, ES-MDA with a nonuniform
inflation sequence, and rank-deficient observation ensembles.

### Multidimensional state ensembles

The state argument retains its explicit-shape declaration:

```fortran
real, intent(inout) :: A(ndim,nrens)
```

For a contiguous Fortran array with the member index last, sequence
association permits a direct call with a different array rank:

```fortran
use m_analysis, only: analysis
! nx, ny, nz and nrens must be defined before allocation.
real, allocatable :: A(:,:,:,:)

! Allocate/initialize A and all other analysis inputs.
allocate(A(nx,ny,nz,nrens))
ndim = nx*ny*nz
call analysis(A, R, E, S, D, innov, ndim, nrens, nrobs, verbose, &
              truncation, mode, lrandrot, lupdate_randrot, lsymsqrt, &
              inflate, infmult, ne)
```

No explicit reshape or copy of the ensemble is required. All state dimensions
must precede the member dimension, the actual array must contain enough
elements, and every caller must use the same real kind as the library.
Noncontiguous sections can cause temporary copies. Keeping the dummy
argument explicit-shape (rather than assumed-shape `A(:,:)`) is essential
to accepting arrays of differing rank directly. The regression suite tests
rank-two, rank-three and rank-four actual arrays, including a contiguous
assumed-shape caller.

Let N = nrens, m = nrobs, and M = N*ne:

| Argument | Dimensions | Meaning |
|---|---|---|
| A | ndim by N | Forecast ensemble; updated in place |
| S | m by N | Predicted observations minus their ensemble mean, **not divided by sqrt(N-1)** |
| D | m by N | Perturbed innovations: observation + perturbation - predicted observation |
| innov | m | Unperturbed innovation: observation - mean(predicted observation) |
| R | m by m | Observation-error covariance, not modified |
| E | m by M | Centered observation-error perturbations; sample covariance is E E^T/(M-1) |

For modes 10, 13, and 23, `R` is unused; `R(m,1)` is sufficient. Only modes
13 and 23 read `E` in the core analysis (the stochastic innovations are already
in D), so other modes can pass `E(m,1)`. Both dummy arguments have an
assumed-size last dimension to support these compact placeholders without
changing the rank or the argument order.

### Analysis modes

| Mode | Update | Inversion |
|---|---|---|
| 10 | Stochastic | Exact ensemble-space Cholesky solve; S and D must already be whitened |
| 11 | Stochastic | Full eigendecomposition of S S^T + (N-1) R |
| 12 | Stochastic | Projected subspace inversion using R |
| 13 | Stochastic | Projected subspace inversion using E |
| 21 | SQRT | Full observation-space eigendecomposition using R |
| 22 | SQRT | Projected subspace inversion using R |
| 23 | SQRT | Projected subspace inversion using E |
| 00 | Stochastic | Example wrapper only: SVD whitening of sampled R followed by mode 10 |

Mode 10 does not truncate eigenvalues. The existing derivation in doc/exact_inversion.tex
uses an equivalent eigendecomposition; the implementation now solves the SPD system
with Cholesky. The internal helper exact_diag_inversion now returns the complete X5
transformation, including identity and all normalization factors. If R is diagonal, whiten each row of S
and D with the inverse observation-error standard deviation. For SPD correlated
R, whitening with a suitable covariance factor also makes mode 10 exact.
Mode 00 uses all numerically significant singular values of E; if E is rank
deficient this is a projected whitening, not an exact inversion of a full-rank R.

Projected subspace inversion is not generally identical to full inversion when
the observation-error covariance couples the retained and discarded subspaces.
When R is the sample covariance of the same centered E, pairs 12/13 and 22/23
use consistent covariance normalization. Truncation is a retained variance
fraction in (0,1]; 1 retains the numerical rank.

`lsymsqrt` is retained for source compatibility, but the symmetric square root
is always used. The one-sided option did not generally preserve the mean.
For a serial local analysis, set `lupdate_randrot=.true.` on the first active
local update and false for the others. The cached rotation is checked for
initialization and ensemble size, but is **not safe for independent concurrent
random-rotation analysis instances**. Parallel applications should pass/manage
an explicit shared rotation in a future interface or use separate processes.

### Inflation

- 0: off.
- 1: multiplicative standard-deviation scale `infmult`.
- 2: original stochastic reference-ensemble adaptive standard-deviation method.
- 3: optional deterministic reference-ensemble **mean variance** method. It uses
  the inverse square root of the squared Frobenius norm of the double-centered
  transformation divided by N-1. This is a different objective from mode 2,
  not an algebraically identical replacement.

For modes 2 and 3 the computed scale is adjusted by
`1 + (inffac-1)*infmult`.

### Example wrapper

`test/m_enkf.F90` contains both global and selective local analysis. It does
not mutate the input E or the requested mode. The wrapper centers the full
error ensemble for covariance estimation, then separately centers the first
N perturbations used in stochastic innovations. It retains the original
grid-point units for the distance cutoff.

For diagonal covariance, modes 10, 11 and 21 use the prescribed obsvar;
modes 12/13/22/23/00 use the common sampled covariance. For Gaussian
covariance, the wrapper now uses the same supplied E across schemes to estimate
R (rather than independently sampling 10,000 perturbations for modes 11/21).
Thus differences between full and projected solvers can be compared with a
common sampled covariance. Mode 10 with Gaussian errors uses only the diagonal;
mode 00 whitens the sampled correlated covariance.

The wrapper never builds dense R in modes 10, 13, 23 and 00. Local analysis
constructs only the required covariance submatrix, when needed. The
`EnKF_sampling` routine `fixsample1D` currently uses population variance; the
example compensates in main.F90 to obtain the intended sample variance without
changing the shared sampling API.

## Repository layout

- lib: core analysis and static-library build.
- test: 1D stochastic example, localization wrapper and deterministic regression suite.
- doc: mathematical and illustrative documentation.
