# Numerical methods for PDEs in Julia

Three projects from the **Numerical Analysis** course of the Licenciatura in Mathematical Sciences at the University of Buenos Aires (second semester 2025). They cover finite differences for 1D and 2D problems and the finite element method in 2D. Each project compares methods numerically, by error, order of convergence, stability or run time.

| Project | Problem | Methods |
| --- | --- | --- |
| [01 · Boundary layer](01-boundary-layer) | Steady convection–diffusion εu″ − u′ = f in 1D, with a boundary layer as ε → 0 | Finite differences: centred vs forward first derivative |
| [02 · 2D heat equation](02-heat-equation-2d) | uₜ = Δu on [0, 2]², Gaussian initial condition | Explicit, Crank–Nicolson and ADI schemes, packaged as a Julia library |
| [03 · 2D finite elements](03-fem-reaction-diffusion) | Singularly perturbed reaction–diffusion −ε²Δu + u = f on [0, 1]² | P1 finite elements on a triangular mesh, L² and H¹ convergence orders |

## How to run

The projects are Jupyter notebooks with a Julia kernel (Julia 1.11), saved with their outputs, so the figures can be seen directly on GitHub. To run them, install [IJulia](https://github.com/JuliaLang/IJulia.jl) and the packages imported in the first cell of each notebook.

## Notes

- The notebooks are written in Spanish. Each folder has a README in English with a summary of the problem, the methods and the results.
- The problem statements were provided by the course instructors. The implementations are my own.

## Author

Octavio Palacio · octavio.palacio99@gmail.com
