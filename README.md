**Quasi-1D Nozzle Flow Solver in Fortran**

This repository contains cleaned Fortran implementations of a quasi-one-dimensional compressible nozzle-flow problem. The project compares three numerical schemes for the same variable-area nozzle:

* MacCormack predictor-corrector scheme
* First-order upwind scheme
* QUICK-type scheme

The original academic work compared pressure, density, temperature, and velocity distributions for these schemes and also included a shock-containing upwind case. This GitHub-ready version keeps the three solvers separate to preserve their original numerical behaviour while organizing the project into a reproducible structure with source code, result files, plotting scripts, methodology notes, and a technical report.

**Problem Solved**

The nozzle area distribution is:

```text
A(x) = 1 + 2.2 (x - 1.5)^2
```

The flow variables are non-dimensionalized and include:

```text
rho  density
V    velocity
T    temperature
p    pressure, p = rho T
A    nozzle area
```

The governing equations are the quasi-one-dimensional inviscid compressible-flow equations written in primitive-variable form. The area variation enters through the logarithmic area-gradient term.

Numerical Schemes

Three separate Fortran solvers are provided:

```text
src/nozzle\_maccormack.f90   MacCormack predictor-corrector scheme
src/nozzle\_upwind.f90       First-order upwind scheme
src/nozzle\_quick.f90        QUICK-type scheme
```

The solvers are kept separate intentionally. This avoids forcing different discretizations into one artificial code path and helps preserve the behaviour of the original scheme-specific implementations.

Repository Structure

```text
src/       Cleaned Fortran source codes
scripts/   Python plotting and post-processing script
results/   Generated Tecplot-style data files and CSV copies
figures/   Generated comparison and shock-case figures
report/    Final technical report
docs/      Methodology notes
```

**Requirements**

* gfortran
* make or mingw32-make
* Python 3
* NumPy
* Pandas
* Matplotlib

Build

Using make:

```bash
make
```

Manual compilation:

```bash
gfortran -std=legacy -O3 src/nozzle\_maccormack.f90 -o nozzle\_maccormack
gfortran -std=legacy -O3 src/nozzle\_upwind.f90 -o nozzle\_upwind
gfortran -std=legacy -O3 src/nozzle\_quick.f90 -o nozzle\_quick
```

**Run**

Run all standard cases:

```bash
make run
```

Manual run:

```bash
./nozzle\_maccormack
./nozzle\_upwind
./nozzle\_quick
./nozzle\_upwind shock
```

The final command runs the shock-containing upwind case.

Plot Results

```bash
make plots
```

This generates:

```text
figures/area\_distribution.png
figures/pressure\_comparison.png
figures/density\_comparison.png
figures/temperature\_comparison.png
figures/velocity\_comparison.png
figures/shock\_pressure\_upwind.png
figures/shock\_density\_upwind.png
figures/shock\_temperature\_upwind.png
figures/shock\_velocity\_upwind.png
```

**Validation Check**

The MacCormack solver reproduces the throat-value check at `x = 1.5`:

```text
x           = 1.500000
area        = 1.000000
rho         = 0.638691
velocity    = 0.914008
temperature = 0.836461
pressure    = 0.534240
```

These values are close to the reference values reported in the original assignment table.

Notes

This is an educational numerical-methods project. It is intended to demonstrate quasi-one-dimensional compressible-flow modelling and scheme comparison in Fortran. It is not a production CFD solver.

Author

Mohammad Shahid

