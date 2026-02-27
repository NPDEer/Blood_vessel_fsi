# Blood Flow-Vessel Wall FSI Coupling: Design Document

## Overview

MATLAB implementation of a 3D fluid-structure interaction (FSI) solver for blood flow coupled with elastic vessel wall deformation. Uses finite element method with ALE moving mesh.

## Problem Definition

- **Fluid domain (Ω_f)**: Incompressible Navier-Stokes, Newtonian viscosity (extensible to Carreau)
- **Structure domain (Ω_s)**: Linear elastic solid (extensible to viscoelastic/hyperelastic)
- **Coupling**: Velocity continuity + stress equilibrium at interface
- **Moving mesh**: ALE formulation with Laplacian smoothing

## Geometry

- Cylindrical blood vessel, L = 20mm
- Fluid: cylinder, R_inner = 1mm
- Structure: hollow cylinder, R_inner = 1mm, R_outer = 1.2mm (wall thickness 0.2mm)

## Discretization

### Spatial: FEM with Q2-Q1 Taylor-Hood elements

- **Velocity**: Q2 hexahedral (27-node), satisfies inf-sup with Q1 pressure
- **Pressure**: Q1 hexahedral (8-node)
- **Displacement**: Q2 hexahedral (27-node), same order as velocity
- **Mesh**: Structured hexahedral grid generated in MATLAB using (θ, r, z) parametrization
- **Interface**: Conforming mesh — fluid outer surface shares nodes with structure inner surface

### Temporal: Backward Euler (1st order implicit)

- Unconditionally stable, allows larger time steps
- N-S nonlinear convection handled by Picard iteration within each time step

## Governing Equations

### Fluid (ALE frame)

```
ρ_f (∂u/∂t + (u - w)·∇u) = -∇p + μ∇²u + f    in Ω_f(t)
∇·u = 0                                          in Ω_f(t)
```

- w: ALE mesh velocity = (d_mesh^{n+1} - d_mesh^n) / Δt
- Backward Euler time discretization
- Picard linearization for convection term

### Structure

```
ρ_s ∂²d/∂t² = ∇·σ_s + b    in Ω_s
σ_s = C : ε(d)
ε(d) = ½(∇d + ∇dᵀ)
```

- C: isotropic elasticity tensor (E, ν)
- Time discretization yields: (ρ_s/Δt²)M d^{n+1} + K d^{n+1} = F^{n+1} + (ρ_s/Δt²)M(2d^n - d^{n-1})

### Interface Conditions (at r = R_inner)

```
u = ∂d/∂t         (velocity continuity)
σ_f · n = σ_s · n  (stress equilibrium)
```

## Coupling Algorithm: Dirichlet-Neumann Partitioned Iteration

At each time step t^n → t^{n+1}:

```
Initialize: d_Γ^{(0)} = d_Γ^n

For k = 0, 1, 2, ... :
    1. ALE mesh update:
       - Solve ∇²d_mesh = 0 with d_mesh|_Γ = d_Γ^{(k)}
       - Update fluid mesh: x = X + d_mesh
       - Compute mesh velocity: w = (d_mesh^{(k)} - d_mesh^n) / Δt

    2. Fluid solve (Dirichlet on Γ):
       - Interface velocity: u|_Γ = (d_Γ^{(k)} - d_Γ^n) / Δt
       - Solve N-S → u^{(k+1)}, p^{(k+1)}

    3. Compute interface stress:
       - λ^{(k+1)} = σ_f^{(k+1)} · n

    4. Structure solve (Neumann on Γ):
       - Apply λ^{(k+1)} as load on inner surface
       - Solve elasticity → d_s^{(k+1)}

    5. Extract interface displacement:
       - d̃_Γ^{(k+1)} = d_s^{(k+1)}|_Γ

    6. Aitken dynamic relaxation:
       - r^{(k+1)} = d̃_Γ^{(k+1)} - d_Γ^{(k)}
       - ω^{(k+1)} = -ω^{(k)} · (r^{(k)})ᵀ(r^{(k+1)} - r^{(k)}) / |r^{(k+1)} - r^{(k)}|²
       - d_Γ^{(k+1)} = d_Γ^{(k)} + ω^{(k+1)} · r^{(k+1)}

    7. Convergence check:
       - If |r^{(k+1)}| / |d_Γ^{(k+1)}| < tol → CONVERGED
```

**Parameters**: ω₀ = 0.5, tol = 1e-6, max_iter = 50

## Boundary Conditions

### Fluid
- Inlet (z=0): Parabolic profile u_z = U_max(1 - r²/R²), optionally pulsatile
- Outlet (z=L): Stress-free σ_f·n = 0
- Interface (r=R_inner): Dirichlet from coupling iteration

### Structure
- Interface (r=R_inner): Neumann load from fluid stress
- Outer wall (r=R_outer): Traction-free
- Ends (z=0, z=L): Fixed (d = 0)

## Physical Parameters (Default)

| Parameter | Value | Description |
|-----------|-------|-------------|
| ρ_f | 1060 kg/m³ | Blood density |
| μ | 0.0035 Pa·s | Blood viscosity |
| ρ_s | 1100 kg/m³ | Vessel wall density |
| E | 0.3 MPa | Young's modulus |
| ν | 0.45 | Poisson's ratio |
| U_max | 0.3 m/s | Peak inlet velocity |
| Δt | 0.001 s | Time step |
| T | 0.5 s | Total simulation time |

## Code Architecture

```
superpowers/
├── main_fsi.m                 % Main: parameters, time loop, coupling
├── mesh/
│   ├── generate_fluid_mesh.m  % Fluid Q2/Q1 structured hex mesh
│   ├── generate_solid_mesh.m  % Structure Q2 structured hex mesh
│   └── update_ale_mesh.m      % ALE Laplacian smoothing
├── fluid/
│   ├── assemble_ns.m          % Assemble N-S matrices
│   ├── solve_fluid.m          % Solve one fluid step (Picard)
│   └── compute_interface_stress.m
├── solid/
│   ├── assemble_elasticity.m  % Assemble elasticity matrices
│   └── solve_solid.m          % Solve one structure step
├── coupling/
│   ├── fsi_coupling.m         % Partitioned iteration + Aitken
│   └── interface_transfer.m   % Interface data transfer
├── fem/
│   ├── shape_Q2_hex.m         % Q2 27-node hex shape functions
│   ├── shape_Q1_hex.m         % Q1 8-node hex shape functions
│   └── gauss_hex.m            % Gauss quadrature for hexahedra
├── utils/
│   ├── apply_bc.m             % Apply Dirichlet BCs
│   └── physical_params.m      % Physical parameters
└── postprocess/
    ├── plot_velocity.m        % Velocity field visualization
    ├── plot_pressure.m        % Pressure field visualization
    ├── plot_displacement.m    % Wall displacement visualization
    └── plot_mesh.m            % Mesh deformation visualization
```

## Validation Strategy

1. Fluid only: Steady Poiseuille flow in rigid cylinder → compare with analytical solution
2. Structure only: Pressurized cylinder → compare with analytical thick-wall solution
3. Coupled: Compare with COMSOL results from PDF at t = 0, 0.1, 0.2, ..., 0.5s

## Future Extensions

- Carreau non-Newtonian viscosity model
- Viscoelastic / hyperelastic vessel wall
- Pulsatile inlet (cardiac cycle waveform)
- Stenosis / aneurysm geometries
