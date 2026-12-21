# 2D finite elements for a singularly perturbed reaction–diffusion problem

Solves

−ε²Δu + u = f on [0, 1]², u = 0 on the boundary,

where f is chosen so that the exact solution is

u(x, y) = (1 − e^{−(1−x)/ε})(1 − e^{−(1−y)/ε})(1 − e^{−x/ε})(1 − e^{−y/ε}).

For small ε, u is close to 1 in the interior and drops to 0 in thin **boundary layers** along the four edges.

## Methods

- **Mesh:** uniform triangulation of the unit square with `DelaunayTriangulation.jl`, returning the nodes, the elements and the boundary nodes.
- **Finite elements:** piecewise linear (P1) elements. The element stiffness and mass matrices are computed through the map to the reference triangle, and the load vector with an edge-midpoint quadrature rule. Assembly uses sparse matrices and Dirichlet conditions are imposed on the boundary nodes.
- **Errors:** ‖u − uₕ‖ in L² and in H¹, with midpoint quadrature. The gradient of uₕ is reconstructed at each node from directional derivatives along the edges of a triangle.
- **Order of convergence:** linear fit of log(error) against log(h) for N = 8, 16, 32 and 64.

## Results

For ε = 1, the observed orders of convergence are

| Norm | Observed order | Theoretical order for P1 |
| --- | --- | --- |
| L² | 2.10 | 2 |
| H¹ | 1.04 | 1 |

For ε = 0.1, 0.01 and 0.001 the finite element solution reproduces the boundary layers of the exact solution: the smaller ε, the steeper the layer and the closer it is to the boundary.

## Files

- `fem_reaction_diffusion.ipynb`: the notebook, with its outputs and the surface plots.
