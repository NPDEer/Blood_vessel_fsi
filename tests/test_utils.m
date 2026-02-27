function tests = test_utils
    tests = functiontests(localfunctions);
end

function test_apply_bc_simple(testCase)
    K = [2 -1 0; -1 2 -1; 0 -1 2];
    f = [1; 2; 3];
    bc_dofs = [1 3];
    bc_vals = [0.5 1.0];
    [K2, f2] = apply_bc(K, f, bc_dofs, bc_vals);
    verifyEqual(testCase, full(K2(1,:)), [1 0 0], 'AbsTol', 1e-14);
    verifyEqual(testCase, full(K2(3,:)), [0 0 1], 'AbsTol', 1e-14);
    verifyEqual(testCase, f2(1), 0.5, 'AbsTol', 1e-14);
    verifyEqual(testCase, f2(3), 1.0, 'AbsTol', 1e-14);
    % Free DOF RHS adjusted: f(2) = 2 - (-1)*0.5 - (-1)*1.0 = 3.5
    verifyEqual(testCase, f2(2), 3.5, 'AbsTol', 1e-14);
end

function test_apply_bc_sparse(testCase)
    K = sparse([2 -1 0; -1 2 -1; 0 -1 2]);
    f = [1; 2; 3];
    [K2, f2] = apply_bc(K, f, 2, 5.0);
    verifyTrue(testCase, issparse(K2));
    verifyEqual(testCase, f2(2), 5.0, 'AbsTol', 1e-14);
end

function test_physical_params_fields(testCase)
    p = physical_params();
    verifyTrue(testCase, isfield(p, 'rho_f'));
    verifyTrue(testCase, isfield(p, 'mu'));
    verifyTrue(testCase, isfield(p, 'rho_s'));
    verifyTrue(testCase, isfield(p, 'E'));
    verifyTrue(testCase, isfield(p, 'nu'));
    verifyEqual(testCase, p.rho_f, 1060, 'AbsTol', 1e-10);
    verifyEqual(testCase, p.E, 3e5, 'AbsTol', 1e-10);
end
