# 2D heat equation: explicit, Crank–Nicolson and ADI schemes

Solves

uₜ = uₓₓ + u_yy on [0, 2]², u = 0 on the boundary, u(x, y, 0) = e^{−10((x − 0.5)² + (y − 0.5)²)}

with finite differences on a uniform grid, with r = Δt/h².

## Methods

- **Explicit scheme:** uⁿ⁺¹ = uⁿ + r(δ²ₓuⁿ + δ²_yuⁿ), written with the 1D second-difference matrix acting on the rows and columns of the solution matrix.
- **Crank–Nicolson:** the 2D operator is assembled with Kronecker products, A ⊗ I and I ⊗ A, and a linear system for the vectorised solution is solved at every step.
- **ADI (alternating direction implicit):** each time step is split into two half-steps, each implicit in one direction only, so that only small tridiagonal systems are solved.

The methods are packaged as a small Julia library, `DiferenciasFinitas`, as the assignment required.

## Results

- **Stability:** the explicit scheme becomes unstable for r > 1/4, the stability limit for the 2D heat equation. Crank–Nicolson and ADI stayed stable for every value tested, up to r = 2 and r = 2.5.
- **Run time:** with h = 0.1 (a 19 × 19 interior grid) and 100 time steps, measured with `@time`:

| Method | Time |
| --- | --- |
| Explicit | 0.0009 s |
| ADI | 0.0018 s |
| Crank–Nicolson | 0.26 s |

Crank–Nicolson is much slower because each step solves a system of size N² × N² instead of systems of size N × N.

## Using the library

```julia
using Pkg; Pkg.develop(path = "DiferenciasFinitas")
using DiferenciasFinitas

u0(x, y) = exp(-10 * ((x - 0.5)^2 + (y - 0.5)^2))
h, r, steps = 0.1, 0.2, 100   # grid size, r = Δt/h², number of time steps

U_explicit = metodo_explicito(r, h, steps, u0)
U_cn       = metodo_CrankNicholson(r, h, steps, u0)
U_adi      = metodo_Adi(r, h, steps, u0)
```

Each function returns the solution on the interior grid after the given number of time steps.

## Files

- `heat_equation_2d.ipynb`: notebook with the experiments and the plots of the solution at the final time.
- `DiferenciasFinitas/`: the Julia package with the three methods.
