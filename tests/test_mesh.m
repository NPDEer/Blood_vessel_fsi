function tests = test_mesh
    tests = functiontests(localfunctions);
end

function test_fluid_mesh_node_count(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_fluid_mesh(params);
    verifyGreaterThan(testCase, size(mesh.coords, 1), 0);
    verifyEqual(testCase, size(mesh.coords, 2), 3);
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
    f_iface = fmesh.coords(fmesh.interface_nodes, :);
    s_iface = smesh.coords(smesh.interface_nodes, :);
    f_sorted = sortrows(f_iface, [3 1 2]);
    s_sorted = sortrows(s_iface, [3 1 2]);
    verifyEqual(testCase, size(f_sorted), size(s_sorted));
    verifyEqual(testCase, f_sorted, s_sorted, 'AbsTol', 1e-12);
end

function test_fluid_element_count(testCase)
    params = physical_params();
    params.Nr_f = 2; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_fluid_mesh(params);
    verifyEqual(testCase, mesh.nelem, params.Nr_f * params.Ntheta * params.Nz);
end

function test_solid_element_count(testCase)
    params = physical_params();
    params.Nr_s = 2; params.Ntheta = 4; params.Nz = 2;
    mesh = generate_solid_mesh(params);
    verifyEqual(testCase, mesh.nelem, params.Nr_s * params.Ntheta * params.Nz);
end
