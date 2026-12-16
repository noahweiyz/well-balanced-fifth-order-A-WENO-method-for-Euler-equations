# Well-balanced A-WENO

Julia implementation of a fifth-order well-balanced A-WENO method for the 2D Euler equations with gravity, accompanying the paper "A well-balanced conservative high-order alternative finite difference WENO
(A-WENO) method for Euler equations with gravity".

Run these commands from the repository root.

```sh
julia --project=utils -e 'using Pkg; Pkg.instantiate()'
julia --project=utils "Well-Balanced 2D Euler example 3.4/test_example_3.4.jl"
```

The default run tests steady-state preservation at Mach 2.5 on a 32 × 32 grid up to `t = 1`. The pressure perturbation is disabled.
