function tests = test_ale
    tests = functiontests(localfunctions);
end

function test_zero_displacement(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 3;
    mesh = generate_fluid_mesh(params);
    d_iface = zeros(length(mesh.interface_nodes), 3);
    [new_coords, ~] = update_ale_mesh(mesh, params, d_iface);
    verifyEqual(testCase, new_coords, mesh.coords, 'AbsTol', 1e-14);
end

function test_uniform_radial_expansion(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 3;
    mesh = generate_fluid_mesh(params);
    delta = 1e-5;
    d_iface = zeros(length(mesh.interface_nodes), 3);
    for i = 1:length(mesh.interface_nodes)
        nd = mesh.interface_nodes(i);
        x = mesh.coords(nd, 1); y = mesh.coords(nd, 2);
        r = sqrt(x^2 + y^2);
        if r > 0
            d_iface(i, 1) = delta * x / r;
            d_iface(i, 2) = delta * y / r;
        end
    end
    [new_coords, ~] = update_ale_mesh(mesh, params, d_iface);
    for i = 1:length(mesh.interface_nodes)
        nd = mesh.interface_nodes(i);
        r_old = sqrt(mesh.coords(nd,1)^2 + mesh.coords(nd,2)^2);
        r_new = sqrt(new_coords(nd,1)^2 + new_coords(nd,2)^2);
        if r_old > 1e-10
            verifyEqual(testCase, r_new - r_old, delta, 'AbsTol', 1e-10);
        end
    end
end

function test_output_sizes(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 3;
    mesh = generate_fluid_mesh(params);
    d_iface = zeros(length(mesh.interface_nodes), 3);
    [new_coords, d_vec] = update_ale_mesh(mesh, params, d_iface);
    verifySize(testCase, new_coords, size(mesh.coords));
    verifySize(testCase, d_vec, [mesh.ndof_vel, 1]);
end
