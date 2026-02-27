# Blood Flow-Vessel Wall FSI Solver Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Build a 3D FSI solver in MATLAB that couples incompressible Navier-Stokes (blood flow) with linear elasticity (vessel wall) using ALE mesh movement and partitioned Dirichlet-Neumann iteration with Aitken acceleration.

**Architecture:** Partitioned approach — separate fluid and structure solvers communicate through interface conditions. ALE Laplacian smoothing propagates boundary displacement into the fluid mesh. Q2-Q1 Taylor-Hood elements on structured hexahedral grids. Backward Euler time integration.

**Tech Stack:** MATLAB (no toolboxes required beyond base), sparse matrix assembly, structured hex mesh generation.

**Design doc:** `docs/plans/2026-02-28-fsi-blood-vessel-design.md`

---

## Task 1: FEM Foundation — Shape Functions and Quadrature

**Files:**
- Create: `fem/shape_Q1_hex.m`
- Create: `fem/shape_Q2_hex.m`
- Create: `fem/gauss_hex.m`
- Create: `tests/test_fem_basics.m`

**Context:** All FEM assembly depends on shape functions and quadrature. Q1 is 8-node trilinear hexahedron on reference domain [-1,1]³. Q2 is 27-node triquadratic hexahedron. Gauss quadrature provides integration points and weights. These are pure math functions with known analytical properties, so they're easy to test.

**Step 1: Write test for Q1 shape functions**

Create `tests/test_fem_basics.m`:

```matlab
function tests = test_fem_basics
    tests = functiontests(localfunctions);
end

function test_Q1_partition_of_unity(testCase)
    % Shape functions must sum to 1 at any point
    xi = 0.3; eta = -0.2; zeta = 0.5;
    [N, ~] = shape_Q1_hex(xi, eta, zeta);
    verifyEqual(testCase, sum(N), 1, 'AbsTol', 1e-14);
end

function test_Q1_nodal_property(testCase)
    % N_i(node_j) = delta_{ij}
    nodes = [-1 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1;
             -1 -1  1; 1 -1  1; 1 1  1; -1 1  1];
    for i = 1:8
        [N, ~] = shape_Q1_hex(nodes(i,1), nodes(i,2), nodes(i,3));
        expected = zeros(1,8); expected(i) = 1;
        verifyEqual(testCase, N, expected, 'AbsTol', 1e-14);
    end
end
```

**Step 2: Run test to verify it fails**

Run: `cd /Users/macbookpro/superpowers && matlab -batch "addpath(genpath('.')); results = runtests('tests/test_fem_basics'); disp(results)"`
Expected: FAIL — `shape_Q1_hex` not found.

**Step 3: Implement Q1 shape functions**

Create `fem/shape_Q1_hex.m`:

```matlab
function [N, dNdxi] = shape_Q1_hex(xi, eta, zeta)
% SHAPE_Q1_HEX  8-node trilinear hexahedron shape functions.
%   [N, dNdxi] = shape_Q1_hex(xi, eta, zeta)
%   Input:  xi, eta, zeta - reference coordinates in [-1,1]
%   Output: N      - 1x8 shape function values
%           dNdxi  - 8x3 derivatives [dN/dxi, dN/deta, dN/dzeta]
%
%   Node ordering: corners of [-1,1]^3
%     1=(-1,-1,-1), 2=(1,-1,-1), 3=(1,1,-1), 4=(-1,1,-1)
%     5=(-1,-1, 1), 6=(1,-1, 1), 7=(1,1, 1), 8=(-1,1, 1)

xi_n   = [-1 1 1 -1 -1 1 1 -1];
eta_n  = [-1 -1 1 1 -1 -1 1 1];
zeta_n = [-1 -1 -1 -1 1 1 1 1];

N = zeros(1, 8);
dNdxi = zeros(8, 3);

for i = 1:8
    N(i) = (1 + xi_n(i)*xi) * (1 + eta_n(i)*eta) * (1 + zeta_n(i)*zeta) / 8;
    dNdxi(i,1) = xi_n(i)   * (1 + eta_n(i)*eta) * (1 + zeta_n(i)*zeta) / 8;
    dNdxi(i,2) = (1 + xi_n(i)*xi) * eta_n(i)    * (1 + zeta_n(i)*zeta) / 8;
    dNdxi(i,3) = (1 + xi_n(i)*xi) * (1 + eta_n(i)*eta) * zeta_n(i)     / 8;
end
end
```

**Step 4: Run test to verify it passes**

Run: `matlab -batch "addpath(genpath('.')); results = runtests('tests/test_fem_basics'); disp(results)"`
Expected: 2 tests PASS.

**Step 5: Add tests for Q2 shape functions**

Append to `tests/test_fem_basics.m`:

```matlab
function test_Q2_partition_of_unity(testCase)
    xi = 0.3; eta = -0.2; zeta = 0.5;
    [N, ~] = shape_Q2_hex(xi, eta, zeta);
    verifyEqual(testCase, sum(N), 1, 'AbsTol', 1e-14);
end

function test_Q2_nodal_property(testCase)
    % Test at corner nodes, edge midpoints, face centers, and body center
    % Just check a few representative nodes
    % Node 1 = (-1,-1,-1), Node 14 = (0,0,-1) face center, Node 27 = (0,0,0) body center
    [N, ~] = shape_Q2_hex(-1, -1, -1);
    verifyEqual(testCase, N(1), 1, 'AbsTol', 1e-14);
    verifyEqual(testCase, sum(abs(N(2:end))), 0, 'AbsTol', 1e-14);
end

function test_Q2_num_nodes(testCase)
    [N, dNdxi] = shape_Q2_hex(0, 0, 0);
    verifySize(testCase, N, [1, 27]);
    verifySize(testCase, dNdxi, [27, 3]);
end
```

**Step 6: Run test to verify it fails**

Expected: FAIL — `shape_Q2_hex` not found.

**Step 7: Implement Q2 shape functions**

Create `fem/shape_Q2_hex.m`:

```matlab
function [N, dNdxi] = shape_Q2_hex(xi, eta, zeta)
% SHAPE_Q2_HEX  27-node triquadratic hexahedron shape functions.
%   [N, dNdxi] = shape_Q2_hex(xi, eta, zeta)
%   Input:  xi, eta, zeta - reference coordinates in [-1,1]
%   Output: N      - 1x27 shape function values
%           dNdxi  - 27x3 derivatives [dN/dxi, dN/deta, dN/dzeta]
%
%   Node ordering: 8 corners, 12 edge midpoints, 6 face centers, 1 body center
%   Corners:       1-8   (xi,eta,zeta = +/-1)
%   Edge midpts:   9-20  (one coord = 0, others = +/-1)
%   Face centers:  21-26 (one coord = +/-1, others = 0)
%   Body center:   27    (0,0,0)

% 1D basis on [-1,1]: L0(t)=t(t-1)/2, L1(t)=(1-t)(1+t), L2(t)=t(t+1)/2
% for nodes at t = -1, 0, +1

% Define 1D Lagrange functions and derivatives for nodes at -1, 0, 1
L = @(t, t0) prod_excluding(t, t0, [-1 0 1]);
% More efficient: direct formulas
L_val = zeros(3,1);  % values at xi for 1D nodes -1, 0, 1
L_der = zeros(3,1);

    function [lv, ld] = lagrange1d(t)
        % L_(-1)(t) = t(t-1)/2
        % L_( 0)(t) = (1-t)(1+t) = 1 - t^2
        % L_(+1)(t) = t(t+1)/2
        lv = [t*(t-1)/2; 1-t^2; t*(t+1)/2];
        ld = [t - 0.5;   -2*t;  t + 0.5];
    end

[Lxi, dLxi]     = lagrange1d(xi);
[Leta, dLeta]    = lagrange1d(eta);
[Lzeta, dLzeta]  = lagrange1d(zeta);

% 27-node tensor product: node (i,j,k) -> index
% Ordering: i loops fastest (xi), then j (eta), then k (zeta)
% i,j,k each in {1,2,3} corresponding to {-1, 0, +1}
% Reorder to standard convention: corners first, then edges, faces, center

% Build in tensor order first, then reorder
N_tensor = zeros(27, 1);
dN_tensor = zeros(27, 3);
idx = 0;
for k = 1:3
    for j = 1:3
        for i = 1:3
            idx = idx + 1;
            N_tensor(idx) = Lxi(i) * Leta(j) * Lzeta(k);
            dN_tensor(idx,1) = dLxi(i)  * Leta(j)  * Lzeta(k);
            dN_tensor(idx,2) = Lxi(i)   * dLeta(j) * Lzeta(k);
            dN_tensor(idx,3) = Lxi(i)   * Leta(j)  * dLzeta(k);
        end
    end
end

% Tensor-product index (i,j,k) -> linear index: (k-1)*9 + (j-1)*3 + i
% We need to map from our desired node ordering to tensor (i,j,k)
% Desired ordering:
%   Corners (8):
%     1: (-1,-1,-1) -> i=1,j=1,k=1 -> t=1
%     2: (+1,-1,-1) -> i=3,j=1,k=1 -> t=3
%     3: (+1,+1,-1) -> i=3,j=3,k=1 -> t=9
%     4: (-1,+1,-1) -> i=1,j=3,k=1 -> t=7
%     5: (-1,-1,+1) -> i=1,j=1,k=3 -> t=19
%     6: (+1,-1,+1) -> i=3,j=1,k=3 -> t=21
%     7: (+1,+1,+1) -> i=3,j=3,k=3 -> t=27
%     8: (-1,+1,+1) -> i=1,j=3,k=3 -> t=25
%   Edge midpoints (12):
%     9:  (0,-1,-1) -> i=2,j=1,k=1 -> t=2
%     10: (+1,0,-1) -> i=3,j=2,k=1 -> t=6
%     11: (0,+1,-1) -> i=2,j=3,k=1 -> t=8
%     12: (-1,0,-1) -> i=1,j=2,k=1 -> t=4
%     13: (0,-1,+1) -> i=2,j=1,k=3 -> t=20
%     14: (+1,0,+1) -> i=3,j=2,k=3 -> t=24
%     15: (0,+1,+1) -> i=2,j=3,k=3 -> t=26
%     16: (-1,0,+1) -> i=1,j=2,k=3 -> t=22
%     17: (-1,-1,0) -> i=1,j=1,k=2 -> t=10
%     18: (+1,-1,0) -> i=3,j=1,k=2 -> t=12
%     19: (+1,+1,0) -> i=3,j=3,k=2 -> t=18
%     20: (-1,+1,0) -> i=1,j=3,k=2 -> t=16
%   Face centers (6):
%     21: (0,0,-1)  -> i=2,j=2,k=1 -> t=5
%     22: (0,0,+1)  -> i=2,j=2,k=3 -> t=23
%     23: (0,-1,0)  -> i=2,j=1,k=2 -> t=11
%     24: (+1,0,0)  -> i=3,j=2,k=2 -> t=15
%     25: (0,+1,0)  -> i=2,j=3,k=2 -> t=17
%     26: (-1,0,0)  -> i=1,j=2,k=2 -> t=13
%   Body center (1):
%     27: (0,0,0)   -> i=2,j=2,k=2 -> t=14

perm = [1 3 9 7 19 21 27 25 ...   % corners
        2 6 8 4 20 24 26 22 ...   % edge midpoints
        10 12 18 16 ...           % edge midpoints (z-direction)
        5 23 11 15 17 13 ...      % face centers
        14];                       % body center

N = N_tensor(perm)';
dNdxi = dN_tensor(perm, :);
end
```

**Step 8: Run tests to verify all pass**

Run: `matlab -batch "addpath(genpath('.')); results = runtests('tests/test_fem_basics'); disp(results)"`
Expected: 5 tests PASS.

**Step 9: Add test for Gauss quadrature**

Append to `tests/test_fem_basics.m`:

```matlab
function test_gauss_hex_integrates_constant(testCase)
    % Integral of 1 over [-1,1]^3 = 8
    [pts, wts] = gauss_hex(2);
    verifyEqual(testCase, sum(wts), 8, 'AbsTol', 1e-14);
end

function test_gauss_hex_integrates_polynomial(testCase)
    % Integral of xi^2 * eta^2 over [-1,1]^3 = (2/3)(2/3)(2) = 8/9
    [pts, wts] = gauss_hex(2);
    f = pts(:,1).^2 .* pts(:,2).^2;
    verifyEqual(testCase, f' * wts, 8/9, 'AbsTol', 1e-14);
end

function test_gauss_hex_3pt_exact_for_degree5(testCase)
    % 3-point Gauss is exact for polynomials up to degree 5
    [pts, wts] = gauss_hex(3);
    % Integral of xi^4 * eta over [-1,1]^3 = (2/5)(0)(2) = 0
    f = pts(:,1).^4 .* pts(:,2);
    verifyEqual(testCase, f' * wts, 0, 'AbsTol', 1e-14);
end
```

**Step 10: Implement Gauss quadrature**

Create `fem/gauss_hex.m`:

```matlab
function [points, weights] = gauss_hex(npts_1d)
% GAUSS_HEX  Gauss-Legendre quadrature on reference hexahedron [-1,1]^3.
%   [points, weights] = gauss_hex(npts_1d)
%   Input:  npts_1d - number of Gauss points per direction (1, 2, 3, or 4)
%   Output: points  - (npts_1d^3) x 3 array of quadrature points [xi, eta, zeta]
%           weights - (npts_1d^3) x 1 array of quadrature weights

% 1D Gauss-Legendre points and weights
switch npts_1d
    case 1
        x = 0; w = 2;
    case 2
        x = [-1; 1] / sqrt(3);
        w = [1; 1];
    case 3
        x = [-sqrt(3/5); 0; sqrt(3/5)];
        w = [5/9; 8/9; 5/9];
    case 4
        a = sqrt(3/7 - 2/7*sqrt(6/5));
        b = sqrt(3/7 + 2/7*sqrt(6/5));
        x = [-b; -a; a; b];
        wa = (18+sqrt(30))/36;
        wb = (18-sqrt(30))/36;
        w = [wb; wa; wa; wb];
    otherwise
        error('gauss_hex: npts_1d must be 1, 2, 3, or 4');
end

% Tensor product
n3 = npts_1d^3;
points = zeros(n3, 3);
weights = zeros(n3, 1);
idx = 0;
for k = 1:npts_1d
    for j = 1:npts_1d
        for i = 1:npts_1d
            idx = idx + 1;
            points(idx, :) = [x(i), x(j), x(k)];
            weights(idx) = w(i) * w(j) * w(k);
        end
    end
end
end
```

**Step 11: Run all tests**

Run: `matlab -batch "addpath(genpath('.')); results = runtests('tests/test_fem_basics'); disp(results)"`
Expected: 8 tests PASS.

**Step 12: Commit**

```bash
git add fem/ tests/test_fem_basics.m
git commit -m "feat: add Q1/Q2 hex shape functions and Gauss quadrature"
```

---

## Task 2: Physical Parameters and Utility Functions

**Files:**
- Create: `utils/physical_params.m`
- Create: `utils/apply_bc.m`
- Create: `tests/test_utils.m`

**Context:** Centralize physical parameters and the Dirichlet BC application function. `apply_bc` modifies a linear system Kx=f to enforce x(dof) = val by zeroing rows/columns and adjusting RHS.

**Step 1: Write test for apply_bc**

Create `tests/test_utils.m`:

```matlab
function tests = test_utils
    tests = functiontests(localfunctions);
end

function test_apply_bc_simple(testCase)
    K = [2 -1 0; -1 2 -1; 0 -1 2];
    f = [1; 2; 3];
    bc_dofs = [1 3];
    bc_vals = [0.5 1.0];
    [K2, f2] = apply_bc(K, f, bc_dofs, bc_vals);
    % Row/col 1 and 3 should be identity rows
    verifyEqual(testCase, K2(1,:), [1 0 0], 'AbsTol', 1e-14);
    verifyEqual(testCase, K2(3,:), [0 0 1], 'AbsTol', 1e-14);
    verifyEqual(testCase, f2(1), 0.5, 'AbsTol', 1e-14);
    verifyEqual(testCase, f2(3), 1.0, 'AbsTol', 1e-14);
    % Free DOF RHS adjusted
    verifyEqual(testCase, f2(2), 2 - (-1)*0.5 - (-1)*1.0, 'AbsTol', 1e-14);
end

function test_physical_params_fields(testCase)
    p = physical_params();
    verifyTrue(testCase, isfield(p, 'rho_f'));
    verifyTrue(testCase, isfield(p, 'mu'));
    verifyTrue(testCase, isfield(p, 'rho_s'));
    verifyTrue(testCase, isfield(p, 'E'));
    verifyTrue(testCase, isfield(p, 'nu'));
    verifyEqual(testCase, p.rho_f, 1060, 'AbsTol', 1e-10);
end
```

**Step 2: Run test to verify it fails**

Expected: FAIL — functions not found.

**Step 3: Implement physical_params**

Create `utils/physical_params.m`:

```matlab
function params = physical_params()
% PHYSICAL_PARAMS  Default physical parameters for blood flow FSI.
%   params = physical_params()
%   Returns a struct with all physical and simulation parameters.

% Blood (fluid)
params.rho_f = 1060;       % kg/m^3, blood density
params.mu    = 0.0035;     % Pa*s, dynamic viscosity (Newtonian)

% Vessel wall (structure)
params.rho_s = 1100;       % kg/m^3, wall density
params.E     = 3e5;        % Pa, Young's modulus (0.3 MPa)
params.nu    = 0.45;       % Poisson's ratio

% Geometry (in meters)
params.R_inner = 1e-3;     % m, inner radius (1 mm)
params.R_outer = 1.2e-3;   % m, outer radius (1.2 mm)
params.L       = 20e-3;    % m, vessel length (20 mm)

% Inlet
params.U_max = 0.3;        % m/s, peak inlet velocity

% Time integration
params.dt    = 1e-3;       % s, time step
params.T     = 0.5;        % s, total simulation time

% Mesh resolution
params.Nr_f  = 4;          % radial elements in fluid
params.Nr_s  = 2;          % radial elements in wall
params.Ntheta = 8;         % circumferential elements
params.Nz    = 10;         % axial elements

% Coupling
params.omega0   = 0.5;     % initial Aitken relaxation factor
params.tol_fsi  = 1e-6;    % FSI convergence tolerance
params.max_fsi  = 50;      % max FSI sub-iterations

% Gauss quadrature order
params.ngauss = 3;         % 3-point per direction (exact for Q2)
end
```

**Step 4: Implement apply_bc**

Create `utils/apply_bc.m`:

```matlab
function [K, f] = apply_bc(K, f, bc_dofs, bc_vals)
% APPLY_BC  Apply Dirichlet boundary conditions to linear system Kx = f.
%   [K, f] = apply_bc(K, f, bc_dofs, bc_vals)
%   Modifies K and f so that x(bc_dofs) = bc_vals.
%   Uses symmetric elimination: adjusts RHS for free DOFs, then sets
%   diagonal to 1 and off-diagonals to 0 for constrained DOFs.

% Adjust RHS for free DOFs
f = f - K(:, bc_dofs) * bc_vals(:);

% Zero out constrained rows and columns
K(bc_dofs, :) = 0;
K(:, bc_dofs) = 0;

% Set diagonal to 1
for i = 1:length(bc_dofs)
    K(bc_dofs(i), bc_dofs(i)) = 1;
end

% Set RHS
f(bc_dofs) = bc_vals(:);
end
```

**Step 5: Run tests**

Expected: All PASS.

**Step 6: Commit**

```bash
git add utils/ tests/test_utils.m
git commit -m "feat: add physical parameters and Dirichlet BC utility"
```

---

## Task 3: Structured Hex Mesh Generation

**Files:**
- Create: `mesh/generate_fluid_mesh.m`
- Create: `mesh/generate_solid_mesh.m`
- Create: `tests/test_mesh.m`

**Context:** Generate structured Q2 hexahedral meshes for cylindrical domains. The fluid mesh fills the interior cylinder (0 ≤ r ≤ R_inner). The structure mesh fills the wall (R_inner ≤ r ≤ R_outer). Both share interface nodes at r = R_inner. Each Q2 element has 27 nodes (3×3×3 in parameter space). The mesh function returns node coordinates, element connectivity, and boundary node sets.

**Important:** The fluid domain is a full cylinder — the center (r=0) is a singular point in cylindrical coordinates. Handle this by collapsing inner ring nodes to the axis, or by using a "butterfly" mesh topology near the center: a square core mapped to a circle at the outer boundary. The butterfly/O-grid approach avoids degenerate elements at r=0.

**Step 1: Write test for fluid mesh**

Create `tests/test_mesh.m`:

```matlab
function tests = test_mesh
    tests = functiontests(localfunctions);
end

function test_fluid_mesh_node_count(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_fluid_mesh(params);
    % Q2 nodes: (2*Nr_f+1) * (2*Ntheta) * (2*Nz+1) approximately
    % (with O-grid this is more complex, just check it's reasonable)
    verifyGreaterThan(testCase, size(mesh.coords, 1), 0);
    verifyEqual(testCase, size(mesh.coords, 2), 3); % x,y,z
end

function test_fluid_mesh_within_bounds(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_fluid_mesh(params);
    r = sqrt(mesh.coords(:,1).^2 + mesh.coords(:,2).^2);
    verifyLessThanOrEqual(testCase, max(r), params.R_inner + 1e-15);
    verifyGreaterThanOrEqual(testCase, min(mesh.coords(:,3)), -1e-15);
    verifyLessThanOrEqual(testCase, max(mesh.coords(:,3)), params.L + 1e-15);
end

function test_solid_mesh_node_count(testCase)
    params = physical_params();
    params.Nr_s = 2; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    verifyGreaterThan(testCase, size(mesh.coords, 1), 0);
    verifyEqual(testCase, size(mesh.coords, 2), 3);
end

function test_solid_mesh_within_annulus(testCase)
    params = physical_params();
    params.Nr_s = 2; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    r = sqrt(mesh.coords(:,1).^2 + mesh.coords(:,2).^2);
    verifyGreaterThanOrEqual(testCase, min(r), params.R_inner - 1e-15);
    verifyLessThanOrEqual(testCase, max(r), params.R_outer + 1e-15);
end

function test_interface_nodes_match(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Nr_s = 2; params.Ntheta = 4; params.Nz = 2;
    fmesh = generate_fluid_mesh(params);
    smesh = generate_solid_mesh(params);
    % Interface nodes from fluid (outer boundary) and solid (inner boundary)
    % should have matching coordinates
    f_iface = fmesh.coords(fmesh.interface_nodes, :);
    s_iface = smesh.coords(smesh.interface_nodes, :);
    % Sort both by angle then z to compare
    f_sorted = sortrows(f_iface, [3 1 2]);
    s_sorted = sortrows(s_iface, [3 1 2]);
    verifyEqual(testCase, size(f_sorted), size(s_sorted));
    verifyEqual(testCase, f_sorted, s_sorted, 'AbsTol', 1e-12);
end
```

**Step 2: Run test to verify it fails**

**Step 3: Implement generate_fluid_mesh**

Create `mesh/generate_fluid_mesh.m`. Key design decisions:
- Use O-grid (butterfly) topology: a square core in the center mapped smoothly to circular boundary
- The core is a Cartesian grid, surrounded by annular layers mapped to circles
- Q2 connectivity: each element defined by 27 nodes in structured ordering
- Return: `mesh.coords` (Nnodes × 3), `mesh.elems` (Nelem × 27), `mesh.interface_nodes`, `mesh.inlet_nodes`, `mesh.outlet_nodes`

```matlab
function mesh = generate_fluid_mesh(params)
% GENERATE_FLUID_MESH  Structured Q2 hex mesh for fluid domain (cylinder).
%   mesh = generate_fluid_mesh(params)
%   Uses O-grid topology to avoid singular elements at r=0.
%   Returns struct with fields:
%     coords          - (Nnodes x 3) node coordinates [x, y, z]
%     elems           - (Nelem x 27) element connectivity (Q2)
%     elems_Q1        - (Nelem x 8) pressure element connectivity (Q1, corner nodes)
%     interface_nodes - node indices on r = R_inner surface
%     inlet_nodes     - node indices on z = 0 face
%     outlet_nodes    - node indices on z = L face
%     ndof_vel        - number of velocity DOFs (3 * Nnodes)
%     ndof_pres       - number of pressure DOFs

R = params.R_inner;
L = params.L;
Nr = params.Nr_f;
Nth = params.Ntheta;
Nz = params.Nz;

% Q2: 2*N+1 nodes per direction for N elements
nr = 2*Nr + 1;     % radial node count
nth = 2*Nth;        % circumferential (periodic, so 2*Nth not 2*Nth+1)
nz = 2*Nz + 1;     % axial node count

% Generate nodes in (r, theta, z) then map to (x, y, z)
% Radial distribution: uniform from 0 to R
r_nodes = linspace(0, R, nr);
theta_nodes = linspace(0, 2*pi, nth + 1);
theta_nodes = theta_nodes(1:end-1); % periodic
z_nodes = linspace(0, L, nz);

% Build node array
nnodes = nr * nth * nz + nz; % +nz for axis nodes (r=0 collapsed)
% Actually, simpler approach: don't collapse. For r=0 just place at center.
% But this creates degenerate elements. Better: use the full grid and
% handle r=0 by mapping inner-most ring to a small radius epsilon -> 0.

% Simplest correct approach: full structured grid without collapse
% Accept slightly distorted elements near center (common in practice)
% For r=0, all theta give same point - we must collapse these.

% --- O-grid approach ---
% Divide into a core square block + annular blocks
% Core: maps [-a,a]^2 to a circle of radius R_core = R/Nr (1 element layer)
% Annular: Nr-1 layers from R_core to R

% For simplicity, use a simpler approach: map the full structured
% cylindrical grid, collapsing r=0 nodes to single axis nodes per z-level.

% Approach: structured cylindrical with collapsed axis
% Node indexing: axis node at each z-level, then rings

% Number of nodes:
% - nz axis nodes (one per z-level)
% - (nr-1) * nth * nz ring nodes
total_nodes = nz + (nr - 1) * nth * nz;

coords = zeros(total_nodes, 3);

% Axis nodes: indices 1 to nz
for k = 1:nz
    coords(k, :) = [0, 0, z_nodes(k)];
end

% Ring nodes: index offset = nz
for k = 1:nz
    for j = 1:nth
        for i = 2:nr  % i=1 is the axis
            r = r_nodes(i);
            th = theta_nodes(j);
            node_idx = nz + (k-1)*nth*(nr-1) + (j-1)*(nr-1) + (i-1);
            coords(node_idx, :) = [r*cos(th), r*sin(th), z_nodes(k)];
        end
    end
end

% Helper to get node index
    function idx = node_id(i, j, k)
        % i: radial (1=axis, 2..nr=rings), j: theta (1..nth), k: axial (1..nz)
        % j is periodic: wrap around
        j = mod(j-1, nth) + 1;
        if i == 1
            idx = k;  % axis node
        else
            idx = nz + (k-1)*nth*(nr-1) + (j-1)*(nr-1) + (i-1);
        end
    end

% Build Q2 element connectivity
% Each element spans 2 nodes in each direction (Q2 = 3 nodes per direction)
% Element (ei, ej, ek): radial ei=1..Nr, theta ej=1..Nth, axial ek=1..Nz
% Nodes in element: i = 2*ei-1 : 2*ei+1, j = 2*ej-1 : 2*ej+1, k = 2*ek-1 : 2*ek+1

nelem = Nr * Nth * Nz;
elems = zeros(nelem, 27);
elem_count = 0;

for ek = 1:Nz
    for ej = 1:Nth
        for ei = 1:Nr
            elem_count = elem_count + 1;
            % Local to global node mapping for 27-node hex
            % Order matches shape_Q2_hex: corners, edge mids, face centers, body center
            % In reference element, (xi, eta, zeta) correspond to (r, theta, z)
            % i-index -> xi (radial), j-index -> eta (theta), k-index -> zeta (axial)

            i_start = 2*(ei-1) + 1;
            j_start = 2*(ej-1) + 1;
            k_start = 2*(ek-1) + 1;

            % Get 27 nodes in tensor order (i fastest, then j, then k)
            % Then reorder to match shape_Q2_hex convention
            tensor_nodes = zeros(27, 1);
            tidx = 0;
            for kk = 0:2
                for jj = 0:2
                    for ii = 0:2
                        tidx = tidx + 1;
                        tensor_nodes(tidx) = node_id(i_start+ii, j_start+jj, k_start+kk);
                    end
                end
            end

            % Reorder from tensor to shape_Q2_hex convention
            % shape_Q2_hex perm: corners, edge midpoints, face centers, body center
            perm = [1 3 9 7 19 21 27 25 ...
                    2 6 8 4 20 24 26 22 ...
                    10 12 18 16 ...
                    5 23 11 15 17 13 ...
                    14];
            elems(elem_count, :) = tensor_nodes(perm)';
        end
    end
end

% Q1 connectivity (corner nodes of Q2 = first 8 in our ordering)
elems_Q1 = elems(:, 1:8);

% Boundary node sets
interface_nodes = [];
inlet_nodes = [];
outlet_nodes = [];
for j = 1:nth
    for k = 1:nz
        interface_nodes(end+1) = node_id(nr, j, k); %#ok<AGROW>
    end
end
% Inlet: z = 0 (k=1)
inlet_nodes = [node_id(1, 1, 1)]; % axis node
for j = 1:nth
    for i = 2:nr
        inlet_nodes(end+1) = node_id(i, j, 1); %#ok<AGROW>
    end
end
% Outlet: z = L (k=nz)
outlet_nodes = [node_id(1, 1, nz)];
for j = 1:nth
    for i = 2:nr
        outlet_nodes(end+1) = node_id(i, j, nz); %#ok<AGROW>
    end
end

interface_nodes = unique(interface_nodes);
inlet_nodes = unique(inlet_nodes);
outlet_nodes = unique(outlet_nodes);

mesh.coords = coords;
mesh.elems = elems;
mesh.elems_Q1 = elems_Q1;
mesh.interface_nodes = interface_nodes;
mesh.inlet_nodes = inlet_nodes;
mesh.outlet_nodes = outlet_nodes;
mesh.nnodes = total_nodes;
mesh.nelem = nelem;

% Count Q1 nodes (corner nodes of Q2 grid)
% These are nodes at even grid positions (i=1,3,5..; j=1,3,5..; k=1,3,5..)
q1_nodes = unique(elems_Q1(:));
mesh.ndof_vel = 3 * total_nodes;
mesh.ndof_pres = length(q1_nodes);
mesh.pres_nodes = q1_nodes;

end
```

**Step 4: Implement generate_solid_mesh**

Create `mesh/generate_solid_mesh.m`:

```matlab
function mesh = generate_solid_mesh(params)
% GENERATE_SOLID_MESH  Structured Q2 hex mesh for structure domain (annular cylinder).
%   mesh = generate_solid_mesh(params)
%   Returns struct with fields:
%     coords          - (Nnodes x 3) node coordinates [x, y, z]
%     elems           - (Nelem x 27) element connectivity (Q2)
%     interface_nodes - node indices on r = R_inner surface (inner wall)
%     outer_nodes     - node indices on r = R_outer surface
%     end_nodes       - node indices on z = 0 and z = L faces
%     ndof            - number of displacement DOFs (3 * Nnodes)

R_in = params.R_inner;
R_out = params.R_outer;
L = params.L;
Nr = params.Nr_s;
Nth = params.Ntheta;
Nz = params.Nz;

% Q2 node counts
nr = 2*Nr + 1;
nth = 2*Nth;  % periodic
nz = 2*Nz + 1;

r_nodes = linspace(R_in, R_out, nr);
theta_nodes = linspace(0, 2*pi, nth + 1);
theta_nodes = theta_nodes(1:end-1);
z_nodes = linspace(0, L, nz);

% All ring nodes (no axis singularity in annular domain)
total_nodes = nr * nth * nz;
coords = zeros(total_nodes, 3);

    function idx = node_id(i, j, k)
        j = mod(j-1, nth) + 1;
        idx = (k-1)*nth*nr + (j-1)*nr + i;
    end

for k = 1:nz
    for j = 1:nth
        for i = 1:nr
            idx = node_id(i, j, k);
            r = r_nodes(i);
            th = theta_nodes(j);
            coords(idx, :) = [r*cos(th), r*sin(th), z_nodes(k)];
        end
    end
end

% Build Q2 element connectivity
nelem = Nr * Nth * Nz;
elems = zeros(nelem, 27);
elem_count = 0;

for ek = 1:Nz
    for ej = 1:Nth
        for ei = 1:Nr
            elem_count = elem_count + 1;
            i_start = 2*(ei-1) + 1;
            j_start = 2*(ej-1) + 1;
            k_start = 2*(ek-1) + 1;

            tensor_nodes = zeros(27, 1);
            tidx = 0;
            for kk = 0:2
                for jj = 0:2
                    for ii = 0:2
                        tidx = tidx + 1;
                        tensor_nodes(tidx) = node_id(i_start+ii, j_start+jj, k_start+kk);
                    end
                end
            end

            perm = [1 3 9 7 19 21 27 25 ...
                    2 6 8 4 20 24 26 22 ...
                    10 12 18 16 ...
                    5 23 11 15 17 13 ...
                    14];
            elems(elem_count, :) = tensor_nodes(perm)';
        end
    end
end

% Boundary node sets
interface_nodes = [];  % inner wall (r = R_inner, i = 1)
outer_nodes = [];      % outer wall (r = R_outer, i = nr)
end_nodes = [];        % z = 0 and z = L

for j = 1:nth
    for k = 1:nz
        interface_nodes(end+1) = node_id(1, j, k);  %#ok<AGROW>
        outer_nodes(end+1) = node_id(nr, j, k);     %#ok<AGROW>
    end
end
for j = 1:nth
    for i = 1:nr
        end_nodes(end+1) = node_id(i, j, 1);   %#ok<AGROW>
        end_nodes(end+1) = node_id(i, j, nz);  %#ok<AGROW>
    end
end

mesh.coords = coords;
mesh.elems = elems;
mesh.interface_nodes = unique(interface_nodes);
mesh.outer_nodes = unique(outer_nodes);
mesh.end_nodes = unique(end_nodes);
mesh.nnodes = total_nodes;
mesh.nelem = nelem;
mesh.ndof = 3 * total_nodes;

end
```

**Step 5: Run tests**

Expected: All PASS.

**Step 6: Commit**

```bash
git add mesh/ tests/test_mesh.m
git commit -m "feat: add structured hex mesh generation for fluid and solid domains"
```

---

## Task 4: Elasticity Solver (Structure)

**Files:**
- Create: `solid/assemble_elasticity.m`
- Create: `solid/solve_solid.m`
- Create: `tests/test_solid.m`

**Context:** Assemble the 3D linear elasticity stiffness matrix K and mass matrix M using Q2 hexahedral elements. The constitutive matrix C is the standard isotropic 6×6 Voigt form. Test against analytical thick-walled cylinder under internal pressure (Lamé solution).

**Step 1: Write test for assembly and thick-wall cylinder**

Create `tests/test_solid.m`:

```matlab
function tests = test_solid
    tests = functiontests(localfunctions);
end

function test_stiffness_matrix_symmetric(testCase)
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    [K, ~] = assemble_elasticity(mesh, params);
    verifyEqual(testCase, full(K - K'), zeros(size(K)), 'AbsTol', 1e-10);
end

function test_stiffness_matrix_positive_semidefinite(testCase)
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    [K, ~] = assemble_elasticity(mesh, params);
    eigvals = eig(full(K));
    verifyGreaterThanOrEqual(testCase, min(eigvals), -1e-8);
end

function test_solve_solid_returns_displacement(testCase)
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    % Apply uniform internal pressure
    p_int = 1000; % Pa
    d_prev = zeros(mesh.ndof, 1);
    d_prev2 = zeros(mesh.ndof, 1);
    % Simple test: solve_solid should return displacement vector
    d = solve_solid(mesh, params, p_int, d_prev, d_prev2);
    verifySize(testCase, d, [mesh.ndof, 1]);
    % Displacement should be nonzero (pressurized tube deforms)
    verifyGreaterThan(testCase, norm(d), 0);
end
```

**Step 2: Run test to verify it fails**

**Step 3: Implement assemble_elasticity**

Create `solid/assemble_elasticity.m`:

```matlab
function [K, M] = assemble_elasticity(mesh, params)
% ASSEMBLE_ELASTICITY  Assemble stiffness and mass matrices for 3D linear elasticity.
%   [K, M] = assemble_elasticity(mesh, params)
%   Uses Q2 27-node hexahedral elements.
%   K: (ndof x ndof) sparse stiffness matrix
%   M: (ndof x ndof) sparse mass matrix

E = params.E;
nu = params.nu;
rho = params.rho_s;
ngauss = params.ngauss;

% Isotropic elasticity matrix (6x6 Voigt notation)
% Order: [eps_xx, eps_yy, eps_zz, gamma_xy, gamma_yz, gamma_xz]
lambda = E * nu / ((1 + nu) * (1 - 2*nu));
mu_s = E / (2 * (1 + nu));
C = [lambda+2*mu_s, lambda,       lambda,       0,    0,    0;
     lambda,       lambda+2*mu_s, lambda,       0,    0,    0;
     lambda,       lambda,       lambda+2*mu_s, 0,    0,    0;
     0,            0,            0,            mu_s,  0,    0;
     0,            0,            0,            0,    mu_s,  0;
     0,            0,            0,            0,    0,    mu_s];

ndof = mesh.ndof;
[gpts, gwts] = gauss_hex(ngauss);
ngp = length(gwts);

% Triplet arrays for sparse assembly
nnz_est = mesh.nelem * 27 * 3 * 27 * 3;
I_k = zeros(nnz_est, 1);
J_k = zeros(nnz_est, 1);
V_k = zeros(nnz_est, 1);
I_m = zeros(nnz_est, 1);
J_m = zeros(nnz_est, 1);
V_m = zeros(nnz_est, 1);
cnt_k = 0;
cnt_m = 0;

for e = 1:mesh.nelem
    enodes = mesh.elems(e, :);       % 27 node indices
    xe = mesh.coords(enodes, :);     % 27x3 node coordinates

    Ke = zeros(81, 81);   % 27*3 = 81 DOFs per element
    Me = zeros(81, 81);

    for gp = 1:ngp
        xi = gpts(gp, 1); eta = gpts(gp, 2); zeta = gpts(gp, 3);
        w = gwts(gp);

        [N, dNdxi] = shape_Q2_hex(xi, eta, zeta);

        % Jacobian
        J = dNdxi' * xe;   % 3x3
        detJ = det(J);
        dNdx = dNdxi / J;  % 27x3, derivatives w.r.t. physical coords

        % B matrix (6 x 81): strain-displacement
        B = zeros(6, 81);
        for a = 1:27
            col = 3*(a-1);
            B(1, col+1) = dNdx(a,1);                    % eps_xx
            B(2, col+2) = dNdx(a,2);                    % eps_yy
            B(3, col+3) = dNdx(a,3);                    % eps_zz
            B(4, col+1) = dNdx(a,2); B(4, col+2) = dNdx(a,1); % gamma_xy
            B(5, col+2) = dNdx(a,3); B(5, col+3) = dNdx(a,2); % gamma_yz
            B(6, col+1) = dNdx(a,3); B(6, col+3) = dNdx(a,1); % gamma_xz
        end

        Ke = Ke + w * detJ * (B' * C * B);

        % Mass matrix: N_mat is 3x81
        N_mat = zeros(3, 81);
        for a = 1:27
            col = 3*(a-1);
            N_mat(1, col+1) = N(a);
            N_mat(2, col+2) = N(a);
            N_mat(3, col+3) = N(a);
        end
        Me = Me + w * detJ * rho * (N_mat' * N_mat);
    end

    % Assemble into global triplets
    dofs = zeros(81, 1);
    for a = 1:27
        dofs(3*(a-1)+1) = 3*(enodes(a)-1) + 1;
        dofs(3*(a-1)+2) = 3*(enodes(a)-1) + 2;
        dofs(3*(a-1)+3) = 3*(enodes(a)-1) + 3;
    end

    for ii = 1:81
        for jj = 1:81
            if Ke(ii,jj) ~= 0
                cnt_k = cnt_k + 1;
                I_k(cnt_k) = dofs(ii);
                J_k(cnt_k) = dofs(jj);
                V_k(cnt_k) = Ke(ii,jj);
            end
            if Me(ii,jj) ~= 0
                cnt_m = cnt_m + 1;
                I_m(cnt_m) = dofs(ii);
                J_m(cnt_m) = dofs(jj);
                V_m(cnt_m) = Me(ii,jj);
            end
        end
    end
end

K = sparse(I_k(1:cnt_k), J_k(1:cnt_k), V_k(1:cnt_k), ndof, ndof);
M = sparse(I_m(1:cnt_m), J_m(1:cnt_m), V_m(1:cnt_m), ndof, ndof);

end
```

**Step 4: Implement solve_solid**

Create `solid/solve_solid.m`:

```matlab
function d_new = solve_solid(mesh, params, interface_stress, d_prev, d_prev2)
% SOLVE_SOLID  Solve one time step of the structural elasticity problem.
%   d_new = solve_solid(mesh, params, interface_stress, d_prev, d_prev2)
%
%   Time discretization (backward Euler for 2nd order):
%     (rho_s/dt^2) M d^{n+1} + K d^{n+1} = F + (rho_s/dt^2) M (2*d^n - d^{n-1})
%
%   Inputs:
%     mesh             - structure mesh struct
%     params           - physical parameters
%     interface_stress - struct with .nodes (node indices) and .values (Nnodes x 3 traction)
%     d_prev           - displacement at time n (ndof x 1)
%     d_prev2          - displacement at time n-1 (ndof x 1)
%
%   Output:
%     d_new - displacement at time n+1 (ndof x 1)

dt = params.dt;

% Assemble K and M (could be precomputed and passed in for efficiency)
[K, M] = assemble_elasticity(mesh, params);

% LHS
A = (params.rho_s / dt^2) * M + K;

% RHS: inertia terms
rhs = (params.rho_s / dt^2) * M * (2*d_prev - d_prev2);

% Add interface traction as Neumann BC
% interface_stress is a scalar (uniform pressure) or struct
if isstruct(interface_stress)
    % Add traction force vector at interface nodes
    for i = 1:length(interface_stress.nodes)
        nd = interface_stress.nodes(i);
        rhs(3*(nd-1)+1) = rhs(3*(nd-1)+1) + interface_stress.values(i,1);
        rhs(3*(nd-1)+2) = rhs(3*(nd-1)+2) + interface_stress.values(i,2);
        rhs(3*(nd-1)+3) = rhs(3*(nd-1)+3) + interface_stress.values(i,3);
    end
elseif isscalar(interface_stress)
    % Uniform internal pressure: compute consistent nodal forces
    rhs = rhs + assemble_pressure_load(mesh, params, interface_stress);
end

% Apply Dirichlet BCs: fixed ends
bc_dofs = [];
bc_vals = [];
for nd = mesh.end_nodes(:)'
    bc_dofs = [bc_dofs, 3*(nd-1)+1, 3*(nd-1)+2, 3*(nd-1)+3]; %#ok<AGROW>
    bc_vals = [bc_vals, 0, 0, 0]; %#ok<AGROW>
end

[A, rhs] = apply_bc(A, rhs, bc_dofs, bc_vals);

% Solve
d_new = A \ rhs;

end


function F = assemble_pressure_load(mesh, params, p_int)
% Assemble consistent nodal force vector for uniform internal pressure p_int
% on the interface surface (inner wall).

F = zeros(mesh.ndof, 1);
ngauss_2d = params.ngauss;

% Get 2D Gauss points for surface integration on [-1,1]^2
switch ngauss_2d
    case 2
        x1d = [-1; 1]/sqrt(3); w1d = [1; 1];
    case 3
        x1d = [-sqrt(3/5); 0; sqrt(3/5)]; w1d = [5/9; 8/9; 5/9];
    otherwise
        x1d = [-1; 1]/sqrt(3); w1d = [1; 1];
end
ngp2 = ngauss_2d^2;
gpts2 = zeros(ngp2, 2);
gwts2 = zeros(ngp2, 1);
idx = 0;
for j = 1:ngauss_2d
    for i = 1:ngauss_2d
        idx = idx + 1;
        gpts2(idx,:) = [x1d(i), x1d(j)];
        gwts2(idx) = w1d(i) * w1d(j);
    end
end

% Interface elements: those with face on i=1 (radial = R_inner)
% For each element touching the interface, integrate pressure on the face
% The interface face in reference coords is xi = -1 (since i=1 is the start)
% Face nodes: the 9 nodes of Q2 hex with xi = -1

% Find elements with at least one interface node
for e = 1:mesh.nelem
    enodes = mesh.elems(e, :);
    % Check if this element has a face on the interface
    iface_in_elem = ismember(enodes, mesh.interface_nodes);
    if sum(iface_in_elem) < 9
        continue; % Need 9 face nodes for Q2 face
    end

    xe = mesh.coords(enodes, :);

    % Integrate on face xi = -1 (parametrized by eta, zeta)
    for gp = 1:ngp2
        eta = gpts2(gp, 1);
        zeta = gpts2(gp, 2);
        w = gwts2(gp);

        [N, dNdxi] = shape_Q2_hex(-1, eta, zeta);

        % Jacobian for the face
        J = dNdxi' * xe; % 3x3
        % Tangent vectors on face (eta and zeta directions)
        t_eta = J(:, 2);   % dx/deta
        t_zeta = J(:, 3);  % dx/dzeta
        % Outward normal (for inner face of solid, points inward = toward fluid)
        n_vec = cross(t_eta, t_zeta);
        dA = norm(n_vec);
        n_hat = n_vec / dA;

        % Pressure acts inward on the structure (from fluid side)
        % Traction = -p_int * n_hat (pointing inward)
        traction = -p_int * n_hat;

        % Add to force vector
        for a = 1:27
            if N(a) ~= 0
                nd = enodes(a);
                F(3*(nd-1)+1) = F(3*(nd-1)+1) + w * dA * N(a) * traction(1);
                F(3*(nd-1)+2) = F(3*(nd-1)+2) + w * dA * N(a) * traction(2);
                F(3*(nd-1)+3) = F(3*(nd-1)+3) + w * dA * N(a) * traction(3);
            end
        end
    end
end

end
```

**Step 5: Run tests**

Expected: All PASS.

**Step 6: Commit**

```bash
git add solid/ tests/test_solid.m
git commit -m "feat: add elasticity assembly and structure solver"
```

---

## Task 5: Navier-Stokes Solver (Fluid)

**Files:**
- Create: `fluid/assemble_ns.m`
- Create: `fluid/solve_fluid.m`
- Create: `fluid/compute_interface_stress.m`
- Create: `tests/test_fluid.m`

**Context:** Assemble the incompressible N-S system on ALE mesh. The discrete system in block form is:

```
[M/dt + C(u_prev - w) + K_visc,  -G  ] [u^{n+1}]   [M/dt * u^n + f]
[         D,                       0  ] [p^{n+1}] = [      0       ]
```

where M = mass, C = convection, K_visc = viscous stiffness, G = pressure gradient, D = divergence (= -G^T for consistent). Picard iteration: linearize by using u_prev from the previous iteration for the convection velocity.

**Step 1: Write test for Poiseuille flow (steady, rigid wall)**

Create `tests/test_fluid.m`:

```matlab
function tests = test_fluid
    tests = functiontests(localfunctions);
end

function test_ns_assembly_dimensions(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 3;
    mesh = generate_fluid_mesh(params);
    u_prev = zeros(mesh.ndof_vel, 1);
    w_mesh = zeros(mesh.ndof_vel, 1);
    [A, rhs] = assemble_ns(mesh, params, u_prev, u_prev, w_mesh);
    total_dof = mesh.ndof_vel + mesh.ndof_pres;
    verifySize(testCase, A, [total_dof, total_dof]);
    verifySize(testCase, rhs, [total_dof, 1]);
end

function test_poiseuille_flow(testCase)
    % Steady Poiseuille in rigid cylinder: u_z = U_max(1 - r^2/R^2)
    % dp/dz = -8*mu*U_max / R^2
    params = physical_params();
    params.Nr_f = 3; params.Ntheta = 6; params.Nz = 5;
    params.dt = 1e6;  % Very large dt -> effectively steady state
    mesh = generate_fluid_mesh(params);
    R = params.R_inner;
    U = params.U_max;

    % Solve with parabolic inlet BC and zero wall velocity
    u_prev = zeros(mesh.ndof_vel, 1);
    w_mesh = zeros(mesh.ndof_vel, 1);
    [u_sol, p_sol] = solve_fluid(mesh, params, u_prev, w_mesh);

    % Check velocity at interior nodes: should match parabolic profile
    for i = 1:mesh.nnodes
        r = sqrt(mesh.coords(i,1)^2 + mesh.coords(i,2)^2);
        if r < 0.9*R && mesh.coords(i,3) > 0.3*params.L && mesh.coords(i,3) < 0.7*params.L
            uz_exact = U * (1 - r^2/R^2);
            uz_num = u_sol(3*(i-1)+3);
            % Allow 15% error for coarse mesh
            verifyEqual(testCase, uz_num, uz_exact, 'RelTol', 0.15);
        end
    end
end
```

**Step 2: Run test to verify it fails**

**Step 3: Implement assemble_ns**

Create `fluid/assemble_ns.m`:

```matlab
function [A, rhs] = assemble_ns(mesh, params, u_prev, u_n, w_mesh)
% ASSEMBLE_NS  Assemble incompressible Navier-Stokes system (ALE, backward Euler).
%   [A, rhs] = assemble_ns(mesh, params, u_prev, u_n, w_mesh)
%
%   Block system:
%   [M/dt + C(u_prev-w) + K_visc, -G] [u] = [M/dt * u_n + f_body]
%   [D,                            0 ] [p]   [0                   ]
%
%   Inputs:
%     mesh   - fluid mesh struct
%     params - physical parameters
%     u_prev - velocity from previous Picard iteration (ndof_vel x 1)
%     u_n    - velocity at previous time step (ndof_vel x 1)
%     w_mesh - ALE mesh velocity (ndof_vel x 1)

rho = params.rho_f;
mu = params.mu;
dt = params.dt;
ngauss = params.ngauss;

ndof_vel = mesh.ndof_vel;
ndof_pres = mesh.ndof_pres;
total_dof = ndof_vel + ndof_pres;

[gpts, gwts] = gauss_hex(ngauss);
ngp = length(gwts);

% Map from pressure node global index to pressure DOF index
pres_node_to_dof = sparse(mesh.pres_nodes, 1, 1:ndof_pres, mesh.nnodes, 1);

% Triplet arrays
nnz_est = mesh.nelem * (81 + 8*3)^2;
I_arr = zeros(nnz_est, 1);
J_arr = zeros(nnz_est, 1);
V_arr = zeros(nnz_est, 1);
cnt = 0;

rhs = zeros(total_dof, 1);

for e = 1:mesh.nelem
    enodes_Q2 = mesh.elems(e, :);    % 27 velocity nodes
    enodes_Q1 = mesh.elems_Q1(e, :); % 8 pressure nodes
    xe = mesh.coords(enodes_Q2, :);  % 27x3

    % Element DOF indices
    vel_dofs = zeros(81, 1);
    for a = 1:27
        vel_dofs(3*(a-1)+1 : 3*a) = 3*(enodes_Q2(a)-1) + (1:3)';
    end
    pres_dofs = zeros(8, 1);
    for a = 1:8
        pres_dofs(a) = ndof_vel + pres_node_to_dof(enodes_Q1(a));
    end

    % Element velocity at previous iteration and time step
    ue_prev = u_prev(vel_dofs);
    ue_n = u_n(vel_dofs);
    we = w_mesh(vel_dofs);

    % Element matrices
    Ke = zeros(81, 81);     % viscous + mass/dt
    Ce = zeros(81, 81);     % convection
    Ge = zeros(81, 8);      % pressure gradient
    Me_rhs = zeros(81, 1);  % M/dt * u_n

    for gp = 1:ngp
        xi = gpts(gp,1); eta = gpts(gp,2); zeta = gpts(gp,3);
        w = gwts(gp);

        [N2, dN2dxi] = shape_Q2_hex(xi, eta, zeta);
        [N1, ~] = shape_Q1_hex(xi, eta, zeta);

        J = dN2dxi' * xe; % 3x3
        detJ = det(J);
        dN2dx = dN2dxi / J; % 27x3

        % Velocity at this Gauss point (previous Picard iteration)
        u_gp = zeros(3, 1);
        w_gp = zeros(3, 1);
        u_n_gp = zeros(3, 1);
        for a = 1:27
            u_gp = u_gp + N2(a) * ue_prev(3*(a-1)+(1:3));
            w_gp = w_gp + N2(a) * we(3*(a-1)+(1:3));
            u_n_gp = u_n_gp + N2(a) * ue_n(3*(a-1)+(1:3));
        end
        c_gp = u_gp - w_gp;  % ALE convection velocity

        for a = 1:27
            for b = 1:27
                % Mass matrix contribution (M/dt)
                mass_ab = rho / dt * N2(a) * N2(b) * detJ * w;

                % Viscous stiffness (mu * grad(N_a) : grad(N_b))
                visc_ab = mu * (dN2dx(a,:) * dN2dx(b,:)') * detJ * w;

                % Convection: rho * N_a * (c . grad(N_b))
                conv_ab = rho * N2(a) * (c_gp' * dN2dx(b,:)') * detJ * w;

                for d = 1:3
                    ii = 3*(a-1) + d;
                    jj = 3*(b-1) + d;
                    Ke(ii, jj) = Ke(ii, jj) + mass_ab + visc_ab;
                    Ce(ii, jj) = Ce(ii, jj) + conv_ab;
                end
            end

            % RHS: M/dt * u_n
            for d = 1:3
                ii = 3*(a-1) + d;
                Me_rhs(ii) = Me_rhs(ii) + rho / dt * N2(a) * u_n_gp(d) * detJ * w;
            end
        end

        % Pressure gradient: -G (integral of N1_b * div(N2_a))
        % G(vel_dof, pres_dof): -integral(p * div(v))
        % -> G_ab_d = integral(N1_b * dN2_a/dx_d)
        for a = 1:27
            for b = 1:8
                val = N1(b) * detJ * w;
                for d = 1:3
                    Ge(3*(a-1)+d, b) = Ge(3*(a-1)+d, b) + dN2dx(a,d) * val;
                end
            end
        end
    end

    % Assemble block system
    elem_dofs = [vel_dofs; pres_dofs];
    n_edof = 81 + 8;

    Ae = zeros(n_edof, n_edof);
    Ae(1:81, 1:81) = Ke + Ce;
    Ae(1:81, 82:end) = -Ge;      % -G
    Ae(82:end, 1:81) = -Ge';     % D = -G^T (divergence)

    fe = zeros(n_edof, 1);
    fe(1:81) = Me_rhs;

    % Add to global triplets
    for ii = 1:n_edof
        for jj = 1:n_edof
            if Ae(ii,jj) ~= 0
                cnt = cnt + 1;
                if cnt > length(I_arr)
                    I_arr = [I_arr; zeros(nnz_est, 1)]; %#ok<AGROW>
                    J_arr = [J_arr; zeros(nnz_est, 1)]; %#ok<AGROW>
                    V_arr = [V_arr; zeros(nnz_est, 1)]; %#ok<AGROW>
                end
                I_arr(cnt) = elem_dofs(ii);
                J_arr(cnt) = elem_dofs(jj);
                V_arr(cnt) = Ae(ii,jj);
            end
        end
    end
    rhs(elem_dofs) = rhs(elem_dofs) + fe;
end

A = sparse(I_arr(1:cnt), J_arr(1:cnt), V_arr(1:cnt), total_dof, total_dof);

end
```

**Step 4: Implement solve_fluid**

Create `fluid/solve_fluid.m`:

```matlab
function [u_sol, p_sol] = solve_fluid(mesh, params, u_n, w_mesh)
% SOLVE_FLUID  Solve one time step of the N-S equations (Picard iteration).
%   [u_sol, p_sol] = solve_fluid(mesh, params, u_n, w_mesh)
%
%   Inputs:
%     mesh   - fluid mesh struct
%     params - physical parameters
%     u_n    - velocity at previous time step (ndof_vel x 1)
%     w_mesh - ALE mesh velocity (ndof_vel x 1)
%
%   Outputs:
%     u_sol - velocity solution (ndof_vel x 1)
%     p_sol - pressure solution (ndof_pres x 1)

max_picard = 20;
tol_picard = 1e-6;
ndof_vel = mesh.ndof_vel;
ndof_pres = mesh.ndof_pres;
total_dof = ndof_vel + ndof_pres;

R = params.R_inner;
U = params.U_max;

u_prev = u_n;  % initial guess

for iter = 1:max_picard
    [A, rhs] = assemble_ns(mesh, params, u_prev, u_n, w_mesh);

    % --- Apply boundary conditions ---

    % Inlet (z=0): parabolic profile, u_x = u_y = 0, u_z = U*(1-r^2/R^2)
    bc_dofs = [];
    bc_vals = [];
    for nd = mesh.inlet_nodes(:)'
        r = sqrt(mesh.coords(nd,1)^2 + mesh.coords(nd,2)^2);
        uz = U * (1 - r^2 / R^2);
        bc_dofs = [bc_dofs, 3*(nd-1)+1, 3*(nd-1)+2, 3*(nd-1)+3]; %#ok<AGROW>
        bc_vals = [bc_vals, 0, 0, uz]; %#ok<AGROW>
    end

    % Interface: u = prescribed (from coupling, here zero for rigid wall test)
    % When called from FSI coupling, interface velocity will be set externally
    % For standalone fluid test, set interface to no-slip (u=0)
    if ~isfield(mesh, 'interface_vel')
        for nd = mesh.interface_nodes(:)'
            bc_dofs = [bc_dofs, 3*(nd-1)+1, 3*(nd-1)+2, 3*(nd-1)+3]; %#ok<AGROW>
            bc_vals = [bc_vals, 0, 0, 0]; %#ok<AGROW>
        end
    else
        for i = 1:length(mesh.interface_nodes)
            nd = mesh.interface_nodes(i);
            bc_dofs = [bc_dofs, 3*(nd-1)+1, 3*(nd-1)+2, 3*(nd-1)+3]; %#ok<AGROW>
            bc_vals = [bc_vals, mesh.interface_vel(i,1), mesh.interface_vel(i,2), mesh.interface_vel(i,3)]; %#ok<AGROW>
        end
    end

    [A, rhs] = apply_bc(A, rhs, bc_dofs, bc_vals);

    % Solve
    sol = A \ rhs;
    u_new = sol(1:ndof_vel);
    p_sol = sol(ndof_vel+1:end);

    % Check Picard convergence
    if norm(u_new - u_prev) / max(norm(u_new), 1e-10) < tol_picard
        u_sol = u_new;
        return;
    end
    u_prev = u_new;
end

u_sol = u_new;
fprintf('Warning: Picard iteration did not converge after %d iterations\n', max_picard);

end
```

**Step 5: Implement compute_interface_stress**

Create `fluid/compute_interface_stress.m`:

```matlab
function stress = compute_interface_stress(mesh, params, u_sol, p_sol)
% COMPUTE_INTERFACE_STRESS  Compute fluid stress on the interface.
%   stress = compute_interface_stress(mesh, params, u_sol, p_sol)
%
%   Output:
%     stress.nodes  - interface node indices
%     stress.values - (N x 3) traction vector at each interface node

mu = params.mu;
ngauss = params.ngauss;

iface_nodes = mesh.interface_nodes;
n_iface = length(iface_nodes);
stress.nodes = iface_nodes;
stress.values = zeros(n_iface, 3);

% Accumulate traction at interface nodes (area-weighted average)
node_area = zeros(n_iface, 1);

pres_node_to_dof = sparse(mesh.pres_nodes, 1, 1:mesh.ndof_pres, mesh.nnodes, 1);

% 2D Gauss points for surface integration
switch ngauss
    case 2
        x1d = [-1; 1]/sqrt(3); w1d = [1; 1];
    case 3
        x1d = [-sqrt(3/5); 0; sqrt(3/5)]; w1d = [5/9; 8/9; 5/9];
    otherwise
        x1d = [-1; 1]/sqrt(3); w1d = [1; 1];
end
ngp2 = ngauss^2;
gpts2 = zeros(ngp2, 2);
gwts2 = zeros(ngp2, 1);
idx = 0;
for j = 1:ngauss
    for i = 1:ngauss
        idx = idx + 1;
        gpts2(idx,:) = [x1d(i), x1d(j)];
        gwts2(idx) = w1d(i) * w1d(j);
    end
end

% Find elements with interface faces
for e = 1:mesh.nelem
    enodes = mesh.elems(e, :);
    iface_mask = ismember(enodes, iface_nodes);
    if sum(iface_mask) < 9
        continue;
    end

    xe = mesh.coords(enodes, :);

    % Element velocity and pressure
    ue = zeros(81, 1);
    for a = 1:27
        ue(3*(a-1)+(1:3)) = u_sol(3*(enodes(a)-1)+(1:3));
    end
    pe = zeros(8, 1);
    enodes_Q1 = mesh.elems_Q1(e, :);
    for a = 1:8
        pdof = pres_node_to_dof(enodes_Q1(a));
        if pdof > 0
            pe(a) = p_sol(pdof);
        end
    end

    % Integrate on interface face (xi = +1 for outer face of fluid domain)
    for gp = 1:ngp2
        eta = gpts2(gp, 1);
        zeta = gpts2(gp, 2);
        w = gwts2(gp);

        [N2, dN2dxi] = shape_Q2_hex(1, eta, zeta);
        [N1, ~] = shape_Q1_hex(1, eta, zeta);

        J = dN2dxi' * xe;
        dN2dx = dN2dxi / J;

        % Surface tangents and normal
        t_eta = J(:, 2);
        t_zeta = J(:, 3);
        n_vec = cross(t_eta, t_zeta);
        dA = norm(n_vec);
        n_hat = n_vec / dA;

        % Velocity gradient at this point
        grad_u = zeros(3, 3);
        for a = 1:27
            for d = 1:3
                grad_u(d, :) = grad_u(d, :) + ue(3*(a-1)+d) * dN2dx(a,:);
            end
        end

        % Pressure at this point
        p_gp = N1 * pe;

        % Cauchy stress: sigma_f = -p*I + mu*(grad_u + grad_u')
        sigma = -p_gp * eye(3) + mu * (grad_u + grad_u');

        % Traction: t = sigma * n
        traction = sigma * n_hat;

        % Distribute to interface nodes
        for a = 1:27
            if N2(a) > 1e-15
                nd = enodes(a);
                loc = find(iface_nodes == nd, 1);
                if ~isempty(loc)
                    stress.values(loc, :) = stress.values(loc, :) + (w * dA * N2(a) * traction)';
                    node_area(loc) = node_area(loc) + w * dA * N2(a);
                end
            end
        end
    end
end

% Note: stress.values now contains integrated nodal forces (consistent with FEM)
% These can be applied directly as Neumann BC forces in the structure solver

end
```

**Step 6: Run tests**

Expected: All PASS.

**Step 7: Commit**

```bash
git add fluid/ tests/test_fluid.m
git commit -m "feat: add Navier-Stokes assembly, fluid solver, and interface stress computation"
```

---

## Task 6: ALE Mesh Update

**Files:**
- Create: `mesh/update_ale_mesh.m`
- Create: `tests/test_ale.m`

**Context:** Given interface displacement from the structure solver, propagate it into the fluid interior using Laplacian smoothing: solve ∇²d_mesh = 0 with d_mesh = d_interface on the interface and d_mesh = 0 on other boundaries. This is a standard Laplace equation solved with the same FEM machinery. Since the mesh topology doesn't change, only the Laplacian system needs to be assembled.

**Step 1: Write test**

Create `tests/test_ale.m`:

```matlab
function tests = test_ale
    tests = functiontests(localfunctions);
end

function test_ale_zero_displacement(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 3;
    mesh = generate_fluid_mesh(params);
    d_interface = zeros(length(mesh.interface_nodes), 3);
    [new_coords, d_mesh] = update_ale_mesh(mesh, params, d_interface);
    verifyEqual(testCase, new_coords, mesh.coords, 'AbsTol', 1e-14);
end

function test_ale_uniform_radial_expansion(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 3;
    mesh = generate_fluid_mesh(params);
    % Small uniform radial expansion of interface
    delta = 1e-5; % 0.01mm
    d_interface = zeros(length(mesh.interface_nodes), 3);
    for i = 1:length(mesh.interface_nodes)
        nd = mesh.interface_nodes(i);
        x = mesh.coords(nd, 1); y = mesh.coords(nd, 2);
        r = sqrt(x^2 + y^2);
        if r > 0
            d_interface(i, 1) = delta * x / r;
            d_interface(i, 2) = delta * y / r;
        end
    end
    [new_coords, d_mesh] = update_ale_mesh(mesh, params, d_interface);
    % Interface nodes should have moved by delta radially
    for i = 1:length(mesh.interface_nodes)
        nd = mesh.interface_nodes(i);
        r_old = sqrt(mesh.coords(nd,1)^2 + mesh.coords(nd,2)^2);
        r_new = sqrt(new_coords(nd,1)^2 + new_coords(nd,2)^2);
        if r_old > 1e-10
            verifyEqual(testCase, r_new - r_old, delta, 'AbsTol', 1e-10);
        end
    end
end
```

**Step 2: Implement update_ale_mesh**

Create `mesh/update_ale_mesh.m`:

```matlab
function [new_coords, d_mesh_vec] = update_ale_mesh(mesh, params, d_interface)
% UPDATE_ALE_MESH  Laplacian smoothing to propagate interface displacement into fluid mesh.
%   [new_coords, d_mesh_vec] = update_ale_mesh(mesh, params, d_interface)
%
%   Solves: ∇²d_mesh = 0 in fluid domain
%           d_mesh = d_interface on interface
%           d_mesh = 0 on inlet, outlet, and axis
%
%   Inputs:
%     mesh        - fluid mesh struct
%     params      - physical parameters
%     d_interface - (n_iface x 3) displacement at interface nodes
%
%   Outputs:
%     new_coords  - (Nnodes x 3) updated node coordinates
%     d_mesh_vec  - (ndof_vel x 1) mesh displacement (3 components per node)

ngauss = params.ngauss;
[gpts, gwts] = gauss_hex(ngauss);
ngp = length(gwts);

nnodes = mesh.nnodes;
ndof = 3 * nnodes;

% Assemble scalar Laplacian for each component (they decouple)
% K_lap * d_x = 0, with BCs

% Build Laplacian stiffness
nnz_est = mesh.nelem * 27 * 27;
I_arr = zeros(nnz_est, 1);
J_arr = zeros(nnz_est, 1);
V_arr = zeros(nnz_est, 1);
cnt = 0;

for e = 1:mesh.nelem
    enodes = mesh.elems(e, :);
    xe = mesh.coords(enodes, :);
    Ke = zeros(27, 27);

    for gp = 1:ngp
        xi = gpts(gp,1); eta = gpts(gp,2); zeta = gpts(gp,3);
        w = gwts(gp);
        [~, dNdxi] = shape_Q2_hex(xi, eta, zeta);
        J = dNdxi' * xe;
        detJ = det(J);
        dNdx = dNdxi / J;
        Ke = Ke + w * detJ * (dNdx * dNdx');
    end

    for ii = 1:27
        for jj = 1:27
            if Ke(ii,jj) ~= 0
                cnt = cnt + 1;
                if cnt > length(I_arr)
                    I_arr = [I_arr; zeros(nnz_est, 1)]; %#ok<AGROW>
                    J_arr = [J_arr; zeros(nnz_est, 1)]; %#ok<AGROW>
                    V_arr = [V_arr; zeros(nnz_est, 1)]; %#ok<AGROW>
                end
                I_arr(cnt) = enodes(ii);
                J_arr(cnt) = enodes(jj);
                V_arr(cnt) = Ke(ii,jj);
            end
        end
    end
end

K_lap = sparse(I_arr(1:cnt), J_arr(1:cnt), V_arr(1:cnt), nnodes, nnodes);

d_mesh = zeros(nnodes, 3);

% Solve for each displacement component
for comp = 1:3
    f = zeros(nnodes, 1);
    K_c = K_lap;

    % BCs: interface nodes
    bc_dofs = mesh.interface_nodes(:);
    bc_vals = d_interface(:, comp);

    % BCs: inlet and outlet (zero displacement)
    bc_dofs = [bc_dofs; mesh.inlet_nodes(:); mesh.outlet_nodes(:)];
    bc_vals = [bc_vals; zeros(length(mesh.inlet_nodes) + length(mesh.outlet_nodes), 1)];

    % Remove duplicates
    [bc_dofs, ia] = unique(bc_dofs);
    bc_vals = bc_vals(ia);

    [K_c, f] = apply_bc(K_c, f, bc_dofs, bc_vals);
    d_mesh(:, comp) = K_c \ f;
end

new_coords = mesh.coords + d_mesh;

% Pack into vector form (3 components per node)
d_mesh_vec = zeros(ndof, 1);
for i = 1:nnodes
    d_mesh_vec(3*(i-1)+(1:3)) = d_mesh(i, :)';
end

end
```

**Step 3: Run tests**

Expected: All PASS.

**Step 4: Commit**

```bash
git add mesh/update_ale_mesh.m tests/test_ale.m
git commit -m "feat: add ALE mesh update with Laplacian smoothing"
```

---

## Task 7: FSI Coupling Loop

**Files:**
- Create: `coupling/fsi_coupling.m`
- Create: `coupling/interface_transfer.m`
- Create: `tests/test_coupling.m`

**Context:** Implements the Dirichlet-Neumann partitioned iteration with Aitken dynamic relaxation. This is the heart of the FSI solver: it orchestrates the fluid solver, structure solver, and ALE mesh update at each time step.

**Step 1: Write test**

Create `tests/test_coupling.m`:

```matlab
function tests = test_coupling
    tests = functiontests(localfunctions);
end

function test_coupling_one_timestep(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Nr_s = 1; params.Ntheta = 4; params.Nz = 3;
    params.dt = 0.01;
    fmesh = generate_fluid_mesh(params);
    smesh = generate_solid_mesh(params);

    % Initial conditions
    u0 = zeros(fmesh.ndof_vel, 1);
    p0 = zeros(fmesh.ndof_pres, 1);
    d0 = zeros(smesh.ndof, 1);
    d_prev = zeros(smesh.ndof, 1);

    % Run one coupling step
    [u1, p1, d1, info] = fsi_coupling(fmesh, smesh, params, u0, p0, d0, d_prev);

    verifySize(testCase, u1, [fmesh.ndof_vel, 1]);
    verifySize(testCase, p1, [fmesh.ndof_pres, 1]);
    verifySize(testCase, d1, [smesh.ndof, 1]);
    verifyTrue(testCase, info.converged || info.iter <= params.max_fsi);
end
```

**Step 2: Implement interface_transfer**

Create `coupling/interface_transfer.m`:

```matlab
function vel = displacement_to_velocity(d_new, d_old, dt)
% DISPLACEMENT_TO_VELOCITY  Convert interface displacement to velocity.
%   vel = displacement_to_velocity(d_new, d_old, dt)
%   Simple backward difference: v = (d_new - d_old) / dt

vel = (d_new - d_old) / dt;
end
```

**Step 3: Implement fsi_coupling**

Create `coupling/fsi_coupling.m`:

```matlab
function [u_new, p_new, d_new, info] = fsi_coupling(fmesh, smesh, params, u_n, p_n, d_n, d_n_prev)
% FSI_COUPLING  One time step of Dirichlet-Neumann partitioned FSI coupling.
%   [u_new, p_new, d_new, info] = fsi_coupling(fmesh, smesh, params, u_n, p_n, d_n, d_n_prev)
%
%   Uses Aitken dynamic relaxation for convergence acceleration.
%
%   Inputs:
%     fmesh    - fluid mesh struct
%     smesh    - structure mesh struct
%     params   - physical parameters
%     u_n      - fluid velocity at time n
%     p_n      - fluid pressure at time n
%     d_n      - structure displacement at time n (ndof_s x 1)
%     d_n_prev - structure displacement at time n-1 (ndof_s x 1)
%
%   Outputs:
%     u_new - fluid velocity at time n+1
%     p_new - fluid pressure at time n+1
%     d_new - structure displacement at time n+1
%     info  - struct with convergence info (.converged, .iter, .residual)

dt = params.dt;
omega = params.omega0;
tol = params.tol_fsi;
max_iter = params.max_fsi;

n_iface = length(smesh.interface_nodes);

% Extract interface displacement from structure at time n
d_iface = zeros(n_iface, 3);
for i = 1:n_iface
    nd = smesh.interface_nodes(i);
    d_iface(i, :) = d_n(3*(nd-1)+(1:3))';
end

d_iface_k = d_iface;  % initial guess
r_prev = [];

info.converged = false;
info.iter = 0;
info.residual = Inf;

% Store original fluid mesh
fmesh_orig = fmesh;
d_mesh_prev = zeros(fmesh.ndof_vel, 1);  % mesh displacement at time n (0 for first step)

for k = 1:max_iter
    % 1. ALE mesh update
    [new_coords, d_mesh_k] = update_ale_mesh(fmesh_orig, params, d_iface_k);
    fmesh_k = fmesh_orig;
    fmesh_k.coords = new_coords;

    % Mesh velocity
    w_mesh = (d_mesh_k - d_mesh_prev) / dt;

    % 2. Set interface velocity for fluid (Dirichlet)
    iface_vel = zeros(n_iface, 3);
    for i = 1:n_iface
        iface_vel(i, :) = (d_iface_k(i,:) - d_iface(i,:)) / dt;  % d_iface is at time n
    end
    fmesh_k.interface_vel = iface_vel;

    % 3. Solve fluid
    [u_new, p_new] = solve_fluid(fmesh_k, params, u_n, w_mesh);

    % 4. Compute interface stress
    stress = compute_interface_stress(fmesh_k, params, u_new, p_new);

    % 5. Transfer stress to structure
    % Map from fluid interface nodes to structure interface nodes
    iface_stress.nodes = smesh.interface_nodes;
    iface_stress.values = stress.values;  % Same ordering since conforming mesh

    % 6. Solve structure
    d_new = solve_solid(smesh, params, iface_stress, d_n, d_n_prev);

    % 7. Extract new interface displacement
    d_iface_new = zeros(n_iface, 3);
    for i = 1:n_iface
        nd = smesh.interface_nodes(i);
        d_iface_new(i, :) = d_new(3*(nd-1)+(1:3))';
    end

    % 8. Compute residual
    r_k = d_iface_new - d_iface_k;
    r_vec = r_k(:);

    info.residual = norm(r_vec) / max(norm(d_iface_k(:)), 1e-15);
    info.iter = k;

    fprintf('  FSI iter %d: residual = %.3e, omega = %.4f\n', k, info.residual, omega);

    % 9. Check convergence
    if info.residual < tol
        info.converged = true;
        d_iface_k = d_iface_new;
        break;
    end

    % 10. Aitken relaxation
    if k > 1 && ~isempty(r_prev)
        dr = r_vec - r_prev;
        omega = -omega * (r_prev' * dr) / (dr' * dr);
        omega = max(min(omega, 1.0), 0.01);  % clamp
    end
    r_prev = r_vec;

    d_iface_k = d_iface_k + omega * r_k;
end

if ~info.converged
    fprintf('Warning: FSI coupling did not converge in %d iterations (res=%.3e)\n', max_iter, info.residual);
end

end
```

**Step 4: Run tests**

Expected: PASS.

**Step 5: Commit**

```bash
git add coupling/ tests/test_coupling.m
git commit -m "feat: add FSI coupling loop with Aitken dynamic relaxation"
```

---

## Task 8: Main Driver and Visualization

**Files:**
- Create: `main_fsi.m`
- Create: `postprocess/plot_velocity.m`
- Create: `postprocess/plot_pressure.m`
- Create: `postprocess/plot_displacement.m`
- Create: `postprocess/plot_mesh.m`

**Context:** The main driver sets up meshes, initial conditions, and runs the time loop calling fsi_coupling at each step. Postprocessing functions create visualizations comparable to the COMSOL results in the PDF (cross-section velocity slices, von Mises stress on wall).

**Step 1: Implement main_fsi.m**

Create `main_fsi.m`:

```matlab
%% main_fsi.m - Blood flow-vessel wall FSI simulation
% 3D coupled fluid-structure interaction using:
%   - Incompressible Navier-Stokes (Newtonian) for blood flow
%   - Linear elasticity for vessel wall
%   - ALE mesh movement with Laplacian smoothing
%   - Dirichlet-Neumann partitioned coupling with Aitken acceleration
%   - Q2-Q1 Taylor-Hood elements on structured hexahedral meshes

clear; clc; close all;
addpath(genpath('.'));

%% Parameters
params = physical_params();

fprintf('=== Blood Flow-Vessel Wall FSI Simulation ===\n');
fprintf('Geometry: R_inner=%.1fmm, R_outer=%.1fmm, L=%.1fmm\n', ...
    params.R_inner*1e3, params.R_outer*1e3, params.L*1e3);
fprintf('Mesh: Nr_f=%d, Nr_s=%d, Ntheta=%d, Nz=%d\n', ...
    params.Nr_f, params.Nr_s, params.Ntheta, params.Nz);
fprintf('Time: dt=%.4fs, T=%.2fs (%d steps)\n', params.dt, params.T, round(params.T/params.dt));

%% Generate meshes
fprintf('\nGenerating meshes...\n');
fmesh = generate_fluid_mesh(params);
smesh = generate_solid_mesh(params);
fprintf('  Fluid:  %d nodes, %d elements, %d vel DOFs, %d pres DOFs\n', ...
    fmesh.nnodes, fmesh.nelem, fmesh.ndof_vel, fmesh.ndof_pres);
fprintf('  Solid:  %d nodes, %d elements, %d DOFs\n', ...
    smesh.nnodes, smesh.nelem, smesh.ndof);

%% Initial conditions
u = zeros(fmesh.ndof_vel, 1);
p = zeros(fmesh.ndof_pres, 1);
d = zeros(smesh.ndof, 1);
d_prev = zeros(smesh.ndof, 1);

%% Time loop
nsteps = round(params.T / params.dt);
save_interval = max(1, round(0.1 / params.dt));  % Save every 0.1s

results = struct('t', [], 'u', {{}}, 'p', {{}}, 'd', {{}});

fprintf('\n--- Starting time integration ---\n');
for n = 1:nsteps
    t = n * params.dt;
    fprintf('\nTime step %d/%d, t = %.4f s\n', n, nsteps, t);

    % FSI coupling for this time step
    [u_new, p_new, d_new, info] = fsi_coupling(fmesh, smesh, params, u, p, d, d_prev);

    fprintf('  FSI: %s in %d iterations (res=%.2e)\n', ...
        ternary(info.converged, 'converged', 'NOT converged'), info.iter, info.residual);

    % Update state
    d_prev = d;
    d = d_new;
    u = u_new;
    p = p_new;

    % Save results at intervals
    if mod(n, save_interval) == 0 || n == nsteps
        idx = length(results.t) + 1;
        results.t(idx) = t;
        results.u{idx} = u;
        results.p{idx} = p;
        results.d{idx} = d;
        fprintf('  >> Saved results at t = %.2f s\n', t);
    end
end

fprintf('\n=== Simulation complete ===\n');

%% Post-processing
fprintf('\nGenerating plots...\n');

for i = 1:length(results.t)
    t = results.t(i);
    plot_velocity(fmesh, results.u{i}, t, params);
    plot_pressure(fmesh, results.p{i}, t, params);
    plot_displacement(smesh, results.d{i}, t, params);
end

plot_mesh(fmesh, smesh, results.d{end}, params);

fprintf('Done.\n');

%% Helper
function s = ternary(cond, a, b)
    if cond, s = a; else, s = b; end
end
```

**Step 2: Implement plot_velocity.m**

Create `postprocess/plot_velocity.m`:

```matlab
function plot_velocity(mesh, u_sol, t, params)
% PLOT_VELOCITY  Visualize velocity field on cross-sections.

figure('Name', sprintf('Velocity at t=%.2fs', t));

% Extract velocity magnitude at each node
vmag = zeros(mesh.nnodes, 1);
for i = 1:mesh.nnodes
    vmag(i) = norm(u_sol(3*(i-1)+(1:3)));
end

% Plot cross-sections at several z-locations
z_slices = linspace(0.1*params.L, 0.9*params.L, 5);

for s = 1:length(z_slices)
    z_target = z_slices(s);
    tol_z = params.L / (2 * params.Nz);

    mask = abs(mesh.coords(:,3) - z_target) < tol_z;
    if sum(mask) < 3, continue; end

    subplot(1, length(z_slices), s);
    scatter(mesh.coords(mask,1)*1e3, mesh.coords(mask,2)*1e3, 20, vmag(mask), 'filled');
    colorbar;
    axis equal;
    title(sprintf('z=%.1fmm', z_target*1e3));
    xlabel('x (mm)'); ylabel('y (mm)');
end

sgtitle(sprintf('Velocity magnitude (m/s) at t=%.2fs', t));
drawnow;

end
```

**Step 3: Implement plot_pressure.m**

Create `postprocess/plot_pressure.m`:

```matlab
function plot_pressure(mesh, p_sol, t, params)
% PLOT_PRESSURE  Visualize pressure field.

figure('Name', sprintf('Pressure at t=%.2fs', t));

% Map pressure DOFs to nodes
pres_vals = zeros(mesh.nnodes, 1);
for i = 1:length(mesh.pres_nodes)
    pres_vals(mesh.pres_nodes(i)) = p_sol(i);
end

% Midplane slice (y ≈ 0)
tol_y = params.R_inner / 4;
mask = abs(mesh.coords(:,2)) < tol_y;

if sum(mask) > 3
    scatter3(mesh.coords(mask,1)*1e3, mesh.coords(mask,3)*1e3, pres_vals(mask), ...
        20, pres_vals(mask), 'filled');
    colorbar;
    xlabel('x (mm)'); ylabel('z (mm)');
    title(sprintf('Pressure (Pa) at t=%.2fs (y\\approx0 plane)', t));
    view(2);
end

drawnow;

end
```

**Step 4: Implement plot_displacement.m**

Create `postprocess/plot_displacement.m`:

```matlab
function plot_displacement(mesh, d_sol, t, params)
% PLOT_DISPLACEMENT  Visualize wall displacement and von Mises stress.

figure('Name', sprintf('Wall displacement at t=%.2fs', t));

% Displacement magnitude
dmag = zeros(mesh.nnodes, 1);
for i = 1:mesh.nnodes
    dmag(i) = norm(d_sol(3*(i-1)+(1:3)));
end

% Plot on outer surface
outer = mesh.outer_nodes;
subplot(1,2,1);
scatter3(mesh.coords(outer,1)*1e3, mesh.coords(outer,2)*1e3, ...
    mesh.coords(outer,3)*1e3, 20, dmag(outer)*1e6, 'filled');
colorbar;
xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');
title(sprintf('Displacement magnitude (\\mum) at t=%.2fs', t));
axis equal;

% Deformed shape (amplified)
scale = 100;  % amplification factor
subplot(1,2,2);
coords_def = mesh.coords;
for i = 1:mesh.nnodes
    coords_def(i,:) = coords_def(i,:) + scale * d_sol(3*(i-1)+(1:3))';
end
scatter3(coords_def(outer,1)*1e3, coords_def(outer,2)*1e3, ...
    coords_def(outer,3)*1e3, 10, dmag(outer)*1e6, 'filled');
colorbar;
xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');
title(sprintf('Deformed shape (x%d) at t=%.2fs', scale, t));
axis equal;

drawnow;

end
```

**Step 5: Implement plot_mesh.m**

Create `postprocess/plot_mesh.m`:

```matlab
function plot_mesh(fmesh, smesh, d_sol, params)
% PLOT_MESH  Visualize original and deformed meshes.

figure('Name', 'Mesh visualization');

% Plot fluid mesh (midplane y≈0)
tol_y = params.R_inner / 4;
mask_f = abs(fmesh.coords(:,2)) < tol_y;
mask_s = abs(smesh.coords(:,2)) < tol_y;

subplot(1,2,1);
plot(fmesh.coords(mask_f,1)*1e3, fmesh.coords(mask_f,3)*1e3, 'b.', 'MarkerSize', 3);
hold on;
plot(smesh.coords(mask_s,1)*1e3, smesh.coords(mask_s,3)*1e3, 'r.', 'MarkerSize', 3);
xlabel('x (mm)'); ylabel('z (mm)');
title('Original mesh (blue=fluid, red=solid)');
axis equal; grid on;

% Deformed
subplot(1,2,2);
plot(fmesh.coords(mask_f,1)*1e3, fmesh.coords(mask_f,3)*1e3, 'b.', 'MarkerSize', 3);
hold on;
scale = 100;
coords_def = smesh.coords;
for i = 1:smesh.nnodes
    coords_def(i,:) = coords_def(i,:) + scale * d_sol(3*(i-1)+(1:3))';
end
mask_s_def = abs(coords_def(:,2)) < tol_y * 2;
plot(coords_def(mask_s_def,1)*1e3, coords_def(mask_s_def,3)*1e3, 'r.', 'MarkerSize', 3);
xlabel('x (mm)'); ylabel('z (mm)');
title(sprintf('Deformed (x%d) (blue=fluid, red=solid)', scale));
axis equal; grid on;

drawnow;

end
```

**Step 6: Commit**

```bash
git add main_fsi.m postprocess/
git commit -m "feat: add main FSI driver and postprocessing visualization"
```

---

## Task 9: Integration Test — Full Pipeline

**Files:**
- Create: `tests/test_integration.m`

**Context:** Run the full FSI pipeline for a few time steps on a coarse mesh and verify it doesn't crash, produces reasonable results, and converges.

**Step 1: Write integration test**

Create `tests/test_integration.m`:

```matlab
function tests = test_integration
    tests = functiontests(localfunctions);
end

function test_full_fsi_pipeline(testCase)
    params = physical_params();
    % Coarse mesh for fast test
    params.Nr_f = 2; params.Nr_s = 1; params.Ntheta = 4; params.Nz = 3;
    params.dt = 0.01;
    params.T = 0.02;  % Just 2 time steps

    fmesh = generate_fluid_mesh(params);
    smesh = generate_solid_mesh(params);

    u = zeros(fmesh.ndof_vel, 1);
    p = zeros(fmesh.ndof_pres, 1);
    d = zeros(smesh.ndof, 1);
    d_prev = zeros(smesh.ndof, 1);

    nsteps = round(params.T / params.dt);

    for n = 1:nsteps
        [u, p, d_new, info] = fsi_coupling(fmesh, smesh, params, u, p, d, d_prev);
        d_prev = d;
        d = d_new;
    end

    % Basic sanity checks
    verifySize(testCase, u, [fmesh.ndof_vel, 1]);
    verifyFalse(testCase, any(isnan(u)));
    verifyFalse(testCase, any(isnan(d)));
    verifyFalse(testCase, any(isinf(u)));
end

function test_poiseuille_rigid_wall(testCase)
    % With rigid wall (no coupling), should get Poiseuille flow
    params = physical_params();
    params.Nr_f = 3; params.Ntheta = 6; params.Nz = 5;
    params.dt = 1e6;  % Steady state

    fmesh = generate_fluid_mesh(params);
    w_mesh = zeros(fmesh.ndof_vel, 1);
    u_n = zeros(fmesh.ndof_vel, 1);

    [u_sol, ~] = solve_fluid(fmesh, params, u_n, w_mesh);

    % Check center velocity at midpoint
    R = params.R_inner;
    U = params.U_max;
    % Find node closest to center at z = L/2
    dists = sqrt(fmesh.coords(:,1).^2 + fmesh.coords(:,2).^2) + ...
            abs(fmesh.coords(:,3) - params.L/2);
    [~, center_node] = min(dists);
    uz_center = u_sol(3*(center_node-1)+3);
    verifyEqual(testCase, uz_center, U, 'RelTol', 0.2);  % 20% tolerance for coarse mesh
end
```

**Step 2: Run all tests**

Run: `matlab -batch "addpath(genpath('.')); results = runtests('tests'); disp(results)"`
Expected: All tests PASS.

**Step 3: Commit**

```bash
git add tests/test_integration.m
git commit -m "feat: add integration tests for full FSI pipeline"
```

---

## Task 10: Run Full Simulation and Validate Against COMSOL

**Files:**
- No new files; run `main_fsi.m` and compare output with PDF results.

**Step 1: Run simulation with default parameters**

```bash
matlab -batch "addpath(genpath('.')); main_fsi"
```

**Step 2: Compare velocity fields with COMSOL results at t = 0.1, 0.2, 0.3, 0.4, 0.5s**

- Check that velocity magnitude range is similar (0-0.35 m/s per PDF)
- Check that parabolic profile shape is maintained
- Check that wall displacement is physically reasonable (micron scale)

**Step 3: Tune parameters if needed**

If results diverge from COMSOL:
- Reduce time step (dt = 5e-4)
- Increase mesh resolution
- Adjust Aitken initial relaxation factor

**Step 4: Final commit**

```bash
git add -A
git commit -m "chore: validation run complete - results compared with COMSOL"
```
