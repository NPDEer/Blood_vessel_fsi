function tests = test_fem_basics
% TEST_FEM_BASICS  Unit tests for FEM shape functions and Gauss quadrature.
%   Uses MATLAB's unit testing framework with local test functions.
    tests = functiontests(localfunctions);
end

%% Q1 Tests

function test_Q1_partition_of_unity(testCase)
% Sum of Q1 shape functions must equal 1 at an arbitrary point.
    xi = 0.3; eta = -0.2; zeta = 0.7;
    N = shape_Q1_hex(xi, eta, zeta);
    verifyEqual(testCase, sum(N), 1, 'AbsTol', 1e-14);
end

function test_Q1_nodal_property(testCase)
% N_i(node_j) = delta_{ij} for all 8 corner nodes.
    nodes = [-1 -1 -1;  1 -1 -1;  1  1 -1; -1  1 -1;
             -1 -1  1;  1 -1  1;  1  1  1; -1  1  1];
    for i = 1:8
        N = shape_Q1_hex(nodes(i,1), nodes(i,2), nodes(i,3));
        expected = zeros(1,8);
        expected(i) = 1;
        verifyEqual(testCase, N, expected, 'AbsTol', 1e-14);
    end
end

function test_Q1_derivatives_linear_completeness(testCase)
% Linear completeness: dNdxi_i * xi_n = 1, dNdeta_i * eta_n = 1, dNdzeta_i * zeta_n = 1
    xi = 0.3; eta = -0.2; zeta = 0.7;
    xi_n   = [-1  1  1 -1 -1  1  1 -1];
    eta_n  = [-1 -1  1  1 -1 -1  1  1];
    zeta_n = [-1 -1 -1 -1  1  1  1  1];
    [~, dNdxi] = shape_Q1_hex(xi, eta, zeta);
    verifyEqual(testCase, dNdxi(:,1)' * xi_n',   1, 'AbsTol', 1e-14);
    verifyEqual(testCase, dNdxi(:,2)' * eta_n',  1, 'AbsTol', 1e-14);
    verifyEqual(testCase, dNdxi(:,3)' * zeta_n', 1, 'AbsTol', 1e-14);
end

%% Q2 Tests

function test_Q2_partition_of_unity(testCase)
% Sum of Q2 shape functions must equal 1 at an arbitrary point.
    xi = 0.3; eta = -0.2; zeta = 0.7;
    N = shape_Q2_hex(xi, eta, zeta);
    verifyEqual(testCase, sum(N), 1, 'AbsTol', 1e-14);
end

function test_Q2_nodal_property_node1(testCase)
% N_1(-1,-1,-1) = 1 and N_i(-1,-1,-1) = 0 for i != 1.
    N = shape_Q2_hex(-1, -1, -1);
    expected = zeros(1, 27);
    expected(1) = 1;
    verifyEqual(testCase, N, expected, 'AbsTol', 1e-14);
end

function test_Q2_has_27_nodes(testCase)
% Q2 shape function vector must have 27 entries.
    N = shape_Q2_hex(0, 0, 0);
    verifySize(testCase, N, [1, 27]);
    [~, dNdxi] = shape_Q2_hex(0, 0, 0);
    verifySize(testCase, dNdxi, [27, 3]);
end

function test_Q2_nodal_property_all_nodes(testCase)
% N_i(node_j) = delta_{ij} for all 27 nodes (corners, edges, faces, center).
    node_coords = [-1 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1;
                   -1 -1  1; 1 -1  1; 1 1  1; -1 1  1;
                    0 -1 -1; 1  0 -1; 0  1 -1; -1 0 -1;
                    0 -1  1; 1  0  1; 0  1  1; -1 0  1;
                   -1 -1  0; 1 -1  0; 1  1  0; -1 1  0;
                    0  0 -1; 0  0  1; 0 -1  0;
                    1  0  0; 0  1  0; -1 0  0; 0 0 0];
    for i = 1:27
        N = shape_Q2_hex(node_coords(i,1), node_coords(i,2), node_coords(i,3));
        expected = zeros(1, 27);
        expected(i) = 1;
        verifyEqual(testCase, N, expected, 'AbsTol', 1e-14);
    end
end

%% Gauss Quadrature Tests

function test_gauss_integrates_constant(testCase)
% Integral of 1 over [-1,1]^3 = 2^3 = 8.
    [~, wts] = gauss_hex(2);
    verifyEqual(testCase, sum(wts), 8, 'AbsTol', 1e-14);
end

function test_gauss_integrates_xi2_eta2(testCase)
% Integral of xi^2*eta^2 over [-1,1]^3 = (2/3)*(2/3)*2 = 8/9.
    [pts, wts] = gauss_hex(2);
    f = pts(:,1).^2 .* pts(:,2).^2;
    integral_val = sum(f .* wts);
    verifyEqual(testCase, integral_val, 8/9, 'AbsTol', 1e-14);
end

function test_gauss_3pt_exact_degree5(testCase)
% 3-point Gauss is exact for polynomials up to degree 5.
% Test: integral of xi^5*eta^3*zeta^1 over [-1,1]^3
% Each 1D integral: int_{-1}^{1} t^n dt = 0 for odd n.
% So the integral = 0. Verify 3-point rule gets it exactly.
%
% Also test a non-trivial case: xi^4*eta^2*zeta^0
% = (2/5)*(2/3)*2 = 8/15
    [pts, wts] = gauss_hex(3);

    % Odd powers -> integral is 0
    f1 = pts(:,1).^5 .* pts(:,2).^3 .* pts(:,3);
    verifyEqual(testCase, sum(f1 .* wts), 0, 'AbsTol', 1e-14);

    % Even powers: xi^4 * eta^2 * 1 -> (2/5)*(2/3)*2 = 8/15
    f2 = pts(:,1).^4 .* pts(:,2).^2;
    verifyEqual(testCase, sum(f2 .* wts), 8/15, 'AbsTol', 1e-14);
end
