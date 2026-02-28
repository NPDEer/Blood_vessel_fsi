function tests = test_coupling
    tests = functiontests(localfunctions);
end

function test_coupling_one_timestep(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Nr_s = 1; params.Ntheta = 4; params.Nz = 3;
    params.dt = 0.01;
    fmesh = generate_fluid_mesh(params);
    smesh = generate_solid_mesh(params);
    u0 = zeros(fmesh.ndof_vel, 1);
    p0 = zeros(fmesh.ndof_pres, 1);
    d0 = zeros(smesh.ndof, 1);
    d_prev = zeros(smesh.ndof, 1);
    [u1, p1, d1, info] = fsi_coupling(fmesh, smesh, params, u0, p0, d0, d_prev);
    verifySize(testCase, u1, [fmesh.ndof_vel, 1]);
    verifySize(testCase, p1, [fmesh.ndof_pres, 1]);
    verifySize(testCase, d1, [smesh.ndof, 1]);
    verifyFalse(testCase, any(isnan(u1)));
    verifyFalse(testCase, any(isnan(d1)));
end

function test_displacement_to_velocity(testCase)
    d_new = [1; 2; 3];
    d_old = [0; 1; 1];
    dt = 0.5;
    v = displacement_to_velocity(d_new, d_old, dt);
    verifyEqual(testCase, v, [2; 2; 4], 'AbsTol', 1e-14);
end
