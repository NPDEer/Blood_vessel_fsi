function tests = test_solid
% TEST_SOLID  Unit tests for 3D linear elasticity solver.
    tests = functiontests(localfunctions);
end

function test_stiffness_symmetric(testCase)
% Stiffness matrix must be symmetric.
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    [K, ~] = assemble_elasticity(mesh, params);
    verifyEqual(testCase, full(K - K'), zeros(size(K)), 'AbsTol', 1e-10);
end

function test_mass_symmetric(testCase)
% Mass matrix must be symmetric.
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    [~, M] = assemble_elasticity(mesh, params);
    verifyEqual(testCase, full(M - M'), zeros(size(M)), 'AbsTol', 1e-10);
end

function test_stiffness_positive_semidefinite(testCase)
% Stiffness matrix eigenvalues must be non-negative (6 rigid body modes = 0).
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    [K, ~] = assemble_elasticity(mesh, params);
    eigvals = eig(full(K));
    verifyGreaterThanOrEqual(testCase, min(eigvals), -1e-8);
end

function test_mass_positive_definite(testCase)
% Mass matrix must be positive definite (all eigenvalues > 0).
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    [~, M] = assemble_elasticity(mesh, params);
    eigvals = eig(full(M));
    verifyGreaterThan(testCase, min(eigvals), 0);
end

function test_matrix_sizes(testCase)
% K and M must be ndof x ndof.
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    [K, M] = assemble_elasticity(mesh, params);
    verifySize(testCase, K, [mesh.ndof, mesh.ndof]);
    verifySize(testCase, M, [mesh.ndof, mesh.ndof]);
end

function test_solve_solid_nonzero_displacement(testCase)
% Under internal pressure, displacement must be nonzero.
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    p_int = 1000;  % Pa
    d_prev  = zeros(mesh.ndof, 1);
    d_prev2 = zeros(mesh.ndof, 1);
    d = solve_solid(mesh, params, p_int, d_prev, d_prev2);
    verifySize(testCase, d, [mesh.ndof, 1]);
    verifyGreaterThan(testCase, norm(d), 0);
end

function test_solve_solid_zero_pressure(testCase)
% With zero pressure and zero initial conditions, displacement should be zero.
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    p_int = 0;
    d_prev  = zeros(mesh.ndof, 1);
    d_prev2 = zeros(mesh.ndof, 1);
    d = solve_solid(mesh, params, p_int, d_prev, d_prev2);
    verifyEqual(testCase, norm(d), 0, 'AbsTol', 1e-12);
end

function test_solve_solid_struct_interface(testCase)
% Solve with struct-based interface stress.
    params = physical_params();
    params.Nr_s = 1; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    stress.nodes = mesh.interface_nodes;
    stress.values = 100 * ones(length(mesh.interface_nodes), 3);
    d_prev  = zeros(mesh.ndof, 1);
    d_prev2 = zeros(mesh.ndof, 1);
    d = solve_solid(mesh, params, stress, d_prev, d_prev2);
    verifySize(testCase, d, [mesh.ndof, 1]);
    verifyGreaterThan(testCase, norm(d), 0);
end
