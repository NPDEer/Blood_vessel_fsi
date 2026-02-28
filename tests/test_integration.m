function tests = test_integration
    tests = functiontests(localfunctions);
end

function test_full_fsi_pipeline(testCase)
    % Run 2 time steps on coarse mesh
    params = physical_params();
    params.Nr_f = 2; params.Nr_s = 1; params.Ntheta = 4; params.Nz = 3;
    params.dt = 0.01; params.T = 0.02;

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

    % Sanity checks
    verifySize(testCase, u, [fmesh.ndof_vel, 1]);
    verifyFalse(testCase, any(isnan(u)));
    verifyFalse(testCase, any(isnan(d)));
    verifyFalse(testCase, any(isinf(u)));
    % Velocity should be nonzero (inlet drives flow)
    verifyGreaterThan(testCase, max(abs(u)), 0);
end

function test_poiseuille_rigid_wall(testCase)
    % Steady Poiseuille flow in rigid cylinder (no coupling, just fluid)
    params = physical_params();
    params.Nr_f = 3; params.Ntheta = 6; params.Nz = 5;
    params.dt = 1e6;  % Effectively steady state

    fmesh = generate_fluid_mesh(params);
    w_mesh = zeros(fmesh.ndof_vel, 1);
    u_n = zeros(fmesh.ndof_vel, 1);

    [u_sol, ~] = solve_fluid(fmesh, params, u_n, w_mesh);

    % Check: center velocity near inlet ≈ U_max
    % Use first interior z-slice (not the inlet BC itself) to verify the
    % parabolic profile is established. On a coarse mesh with stress-free
    % outlet the velocity decays along the tube, so midplane is unreliable.
    R = params.R_inner;
    U = params.U_max;
    r_dist = sqrt(fmesh.coords(:,1).^2 + fmesh.coords(:,2).^2);
    z_vals = unique(fmesh.coords(:,3));
    z_vals = sort(z_vals);
    % Pick the second z-slice (first interior slice after inlet)
    z_target = z_vals(2);
    dists = r_dist + abs(fmesh.coords(:,3) - z_target);
    [~, center_node] = min(dists);
    uz_center = u_sol(3*(center_node-1)+3);
    verifyEqual(testCase, uz_center, U, 'RelTol', 0.25);  % 25% tol for coarse mesh
end

function test_no_nan_propagation(testCase)
    % Verify NaN doesn't appear after multiple steps
    params = physical_params();
    params.Nr_f = 2; params.Nr_s = 1; params.Ntheta = 4; params.Nz = 3;
    params.dt = 0.005; params.T = 0.025;  % 5 steps

    fmesh = generate_fluid_mesh(params);
    smesh = generate_solid_mesh(params);

    u = zeros(fmesh.ndof_vel, 1);
    p = zeros(fmesh.ndof_pres, 1);
    d = zeros(smesh.ndof, 1);
    d_prev = zeros(smesh.ndof, 1);

    nsteps = round(params.T / params.dt);
    for n = 1:nsteps
        [u, p, d_new, ~] = fsi_coupling(fmesh, smesh, params, u, p, d, d_prev);
        d_prev = d;
        d = d_new;
        verifyFalse(testCase, any(isnan(u)), sprintf('NaN in velocity at step %d', n));
        verifyFalse(testCase, any(isnan(d)), sprintf('NaN in displacement at step %d', n));
    end
end
