# Boundary layer in a convection–diffusion problem

The steady state of the convection–diffusion equation uₜ + a uₓ = κ uₓₓ, with ε = κ/a, satisfies

εu″ − u′ = f on (0, 1), u(0) = α, u(1) = β.

For f = −1, α = 1 and β = 3 the exact solution is u(x) = α + x + (β − α − 1)(e^{x/ε} − 1)/(e^{1/ε} − 1). As ε → 0, the solution grows almost linearly and then jumps to β in a thin **boundary layer** near x = 1.

## Methods

1. Plot of the exact solution for ε from 1 down to 0.002, showing how the boundary layer forms.
2. **Centred finite differences** for u′ and u″ on a uniform mesh of size h. The error in the maximum norm is computed for a grid of values of h and ε.
3. **Forward differences** for u′, with centred differences for u″, compared against the centred scheme.

## Results

- With centred differences the error decreases quickly as h decreases, for example from 3.5 × 10⁻² to 1.2 × 10⁻⁵ for ε = 0.1 as h goes from 0.1 to 0.002.
- When h ≫ 2ε the centred scheme becomes unstable and produces oscillations, so the mesh has to resolve the boundary layer.
- The scheme with forward differences had a larger error than the centred scheme in almost every case. The exceptions are ε = 0.005 and 0.002 with h = 0.1, where both schemes are unstable.

## Files

- `boundary_layer.ipynb`: the notebook, with its outputs.
