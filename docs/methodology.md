# Methodology: Quasi-1D Compressible Nozzle Flow

## Governing Problem

The project solves inviscid quasi-one-dimensional compressible flow through a converging-diverging nozzle. The nozzle area is prescribed as:

```text
A(x) = 1 + 2.2 (x - 1.5)^2
```

The minimum area occurs at the throat:

```text
x = 1.5, A = 1.0
```

The variables solved are:

```text
rho  density
V    velocity
T    temperature
p    pressure
```

The pressure is evaluated using the non-dimensional ideal-gas relation:

```text
p = rho T
```

## Numerical Formulation

The governing equations are written in primitive-variable form. The area variation appears through terms involving the derivative of `ln(A)`. This allows the one-dimensional equations to represent the effect of nozzle area change.

## MacCormack Scheme

The MacCormack solver uses a predictor-corrector procedure:

```text
1. Predictor step using forward spatial differences
2. Corrector step using backward spatial differences
3. Average of predictor and corrector derivatives
4. Update density, velocity, and temperature
```

This scheme is second-order accurate for smooth regions of the flow but can require care near shocks.

## First-Order Upwind Scheme

The upwind solver uses flow-direction-based differencing for convective terms. It is more dissipative than MacCormack, but this numerical dissipation makes it more robust for shock-containing cases.

The upwind solver can be run in two modes:

```text
smooth nozzle case
shock-containing case
```

## QUICK-Type Scheme

The QUICK-type solver uses weighted upstream interpolation for convective terms. In the cleaned project, it is used for the smooth nozzle-flow comparison case. The code is kept separate from the other schemes to preserve its scheme-specific implementation.

## Boundary Conditions

The inlet is treated as a subsonic inlet with prescribed density and temperature:

```text
rho = 1.0
T   = 1.0
```

The inlet velocity is extrapolated from the interior. For the smooth supersonic-exit case, outlet variables are extrapolated. For the shock-containing upwind case, a downstream constraint is applied to trigger the shock-containing solution.

## Time Step

The time step is adjusted using a CFL-type condition:

```text
dt = CFL dx / (sqrt(T) + V)
```

The minimum value over the grid is used.

## Validation and Comparison

The MacCormack solver is checked at the throat location `x = 1.5`. The cleaned project gives:

```text
rho         = 0.638691
velocity    = 0.914008
temperature = 0.836461
pressure    = 0.534240
```

This agrees closely with the throat values reported in the original assignment. The plotted smooth-case profiles also reproduce the expected pressure, density, and temperature decrease through the nozzle, with velocity increasing downstream.

## Project Design Choice

The three schemes are intentionally kept as separate solver programs. This is preferable for this project because the original implementations use scheme-specific discretizations, CFL limits, and shock-handling behaviour. Keeping the solvers separate avoids introducing errors from an artificial unified implementation.
