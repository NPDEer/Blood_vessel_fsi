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

function test_ns_assembly_sparse(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 3;
    mesh = generate_fluid_mesh(params);
    u_prev = zeros(mesh.ndof_vel, 1);
    w_mesh = zeros(mesh.ndof_vel, 1);
    [A, ~] = assemble_ns(mesh, params, u_prev, u_prev, w_mesh);
    verifyTrue(testCase, issparse(A));
    verifyGreaterThan(testCase, nnz(A), 0);
end

function test_solve_fluid_returns_solution(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 3;
    params.dt = 0.01;
    mesh = generate_fluid_mesh(params);
    u_n = zeros(mesh.ndof_vel, 1);
    w_mesh = zeros(mesh.ndof_vel, 1);
    [u_sol, p_sol] = solve_fluid(mesh, params, u_n, w_mesh);
    verifySize(testCase, u_sol, [mesh.ndof_vel, 1]);
    verifySize(testCase, p_sol, [mesh.ndof_pres, 1]);
    verifyFalse(testCase, any(isnan(u_sol)));
    verifyFalse(testCase, any(isnan(p_sol)));
end

function test_solve_fluid_inlet_bc(testCase)
    % Verify that inlet nodes have the prescribed parabolic velocity
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 3;
    params.dt = 0.01;
    mesh = generate_fluid_mesh(params);
    u_n = zeros(mesh.ndof_vel, 1);
    w_mesh = zeros(mesh.ndof_vel, 1);
    [u_sol, ~] = solve_fluid(mesh, params, u_n, w_mesh);

    R = params.R_inner;
    U_max = params.U_max;
    for i = 1:length(mesh.inlet_nodes)
        nid = mesh.inlet_nodes(i);
        x = mesh.coords(nid, 1);
        y = mesh.coords(nid, 2);
        r2 = x^2 + y^2;
        uz_expected = U_max * (1 - r2 / R^2);

        % u_x and u_y should be zero at inlet
        verifyEqual(testCase, u_sol(3*(nid-1)+1), 0, 'AbsTol', 1e-10);
        verifyEqual(testCase, u_sol(3*(nid-1)+2), 0, 'AbsTol', 1e-10);
        % u_z should match parabolic profile
        verifyEqual(testCase, u_sol(3*(nid-1)+3), uz_expected, 'AbsTol', 1e-10);
    end
end

function test_compute_interface_stress_dimensions(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 3;
    params.dt = 0.01;
    mesh = generate_fluid_mesh(params);
    u_n = zeros(mesh.ndof_vel, 1);
    w_mesh = zeros(mesh.ndof_vel, 1);
    [u_sol, p_sol] = solve_fluid(mesh, params, u_n, w_mesh);
    stress = compute_interface_stress(mesh, params, u_sol, p_sol);

    n_iface = length(unique(mesh.interface_nodes));
    verifySize(testCase, stress.nodes, [n_iface, 1]);
    verifySize(testCase, stress.values, [n_iface, 3]);
    verifyFalse(testCase, any(isnan(stress.values(:))));
end
