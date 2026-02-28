function d_new = solve_solid(mesh, params, interface_stress, d_prev, d_prev2)
% SOLVE_SOLID  Solve one time step of structural elasticity.
%   d_new = solve_solid(mesh, params, interface_stress, d_prev, d_prev2)
%
%   Time discretization (Newmark / backward Euler for 2nd order ODE):
%     (rho_s/dt^2) M d^{n+1} + K d^{n+1} = F + (rho_s/dt^2) M (2*d_prev - d_prev2)
%
%   Inputs:
%     mesh            - solid mesh struct from generate_solid_mesh
%     params          - parameter struct from physical_params
%     interface_stress - either:
%                        scalar (uniform pressure in Pa), or
%                        struct with .nodes (Nn x 1) and .values (Nn x 3)
%     d_prev          - displacement at time n   (ndof x 1)
%     d_prev2         - displacement at time n-1 (ndof x 1)
%
%   Output:
%     d_new           - displacement at time n+1 (ndof x 1)

    rho_s = params.rho_s;
    dt    = params.dt;
    ndof  = mesh.ndof;

    % 1. Assemble stiffness and mass matrices
    [K, M] = assemble_elasticity(mesh, params);

    % 2. Build LHS: A = (rho_s/dt^2)*M + K
    coeff = rho_s / dt^2;
    A = coeff * M + K;

    % 3. Build RHS: rhs = (rho_s/dt^2)*M*(2*d_prev - d_prev2)
    rhs = coeff * M * (2*d_prev - d_prev2);

    % 4. Add interface load
    if isstruct(interface_stress)
        % Struct with .nodes and .values: add force values directly
        for i = 1:length(interface_stress.nodes)
            nid = interface_stress.nodes(i);
            rhs(3*(nid-1)+1) = rhs(3*(nid-1)+1) + interface_stress.values(i, 1);
            rhs(3*(nid-1)+2) = rhs(3*(nid-1)+2) + interface_stress.values(i, 2);
            rhs(3*(nid-1)+3) = rhs(3*(nid-1)+3) + interface_stress.values(i, 3);
        end
    elseif isscalar(interface_stress)
        % Uniform pressure: integrate on inner surface
        F_press = assemble_pressure_load(mesh, params, interface_stress);
        rhs = rhs + F_press;
    end

    % 5. Apply Dirichlet BCs: fixed ends (d=0 at z=0 and z=L)
    bc_dofs = [];
    for i = 1:length(mesh.end_nodes)
        nid = mesh.end_nodes(i);
        bc_dofs = [bc_dofs; 3*(nid-1)+1; 3*(nid-1)+2; 3*(nid-1)+3];
    end
    bc_vals = zeros(length(bc_dofs), 1);

    [A, rhs] = apply_bc(A, rhs, bc_dofs, bc_vals);

    % 6. Solve
    d_new = A \ rhs;
end


function F = assemble_pressure_load(mesh, params, pressure)
% ASSEMBLE_PRESSURE_LOAD  Surface integral of pressure on inner face.
%   F = assemble_pressure_load(mesh, params, pressure)
%
%   Integrates traction = -p * n_hat on the inner (xi=-1) face of solid
%   elements that touch the interface.

    ngp  = params.ngauss;
    ndof = mesh.ndof;
    F    = zeros(ndof, 1);

    % Get 2D Gauss quadrature (surface integration on eta-zeta face)
    [gpts1d, gwts1d] = gauss_1d(ngp);

    % Identify interface elements: elements with >= 9 nodes on the interface
    interface_set = unique(mesh.interface_nodes);

    for e = 1:mesh.nelem
        elem_nodes = mesh.elems(e, :);  % 1x27
        n_on_interface = sum(ismember(elem_nodes, interface_set));

        if n_on_interface < 9
            continue;
        end

        xe = mesh.coords(elem_nodes, :);  % 27x3

        % Integrate on the xi = -1 face
        for gi = 1:ngp
            for gj = 1:ngp
                eta  = gpts1d(gi);
                zeta = gpts1d(gj);
                w    = gwts1d(gi) * gwts1d(gj);

                xi = -1;  % inner face

                [N, dNdxi] = shape_Q2_hex(xi, eta, zeta);

                % Physical position derivatives w.r.t. eta and zeta
                % dx/deta  = sum dN/deta  * x_a
                % dx/dzeta = sum dN/dzeta * x_a
                dxdeta  = dNdxi(:, 2)' * xe;  % 1x3
                dxdzeta = dNdxi(:, 3)' * xe;  % 1x3

                % Surface normal = cross(dx/deta, dx/dzeta)
                n_vec = cross(dxdeta, dxdzeta);
                dA = norm(n_vec);
                n_hat = n_vec / dA;

                % Traction: -p * n_hat (pressure acts inward on structure)
                % The outward normal of the inner face points inward (toward
                % the fluid). We want force = -p * n_outward, but we need to
                % check the orientation. The cross product of deta x dzeta
                % at xi=-1 should give the outward normal pointing toward
                % decreasing xi (i.e., inward toward fluid). Pressure pushes
                % from fluid to structure, so traction = p * |n_vec|/|n_vec| * n_hat
                % Actually: the normal from cross(deta, dzeta) at xi=-1 points
                % in the -xi direction (outward from element = toward fluid).
                % Pressure acts from fluid to structure = opposite to this normal.
                % So traction = -pressure * n_hat = force per unit area pushing into wall.
                % But we want force ON the structure, which is +pressure in the
                % direction from fluid to wall = -n_hat direction...
                % Simplification: traction on structure = +pressure * (-n_hat)
                % because n_hat points outward (toward fluid), and pressure pushes
                % from fluid into wall.
                % However, the sign convention is: normal from cross product at xi=-1
                % points in -xi direction = toward fluid (outward from element face).
                % The pressure acts on the INNER surface of the wall, pushing outward
                % (radially outward, i.e., in +xi direction from element perspective).
                % So: traction = pressure * (-n_hat) where n_hat is outward normal of face.
                % Wait - pressure acts to push the wall outward (radially).
                % The outward normal of the xi=-1 face points inward (toward lumen).
                % So pressure * (-n_hat) points outward (away from lumen) = correct.
                traction = -pressure * n_hat;

                % Accumulate to global force vector
                for a = 1:27
                    if N(a) ~= 0
                        nid = elem_nodes(a);
                        F(3*(nid-1)+1) = F(3*(nid-1)+1) + w * dA * N(a) * traction(1);
                        F(3*(nid-1)+2) = F(3*(nid-1)+2) + w * dA * N(a) * traction(2);
                        F(3*(nid-1)+3) = F(3*(nid-1)+3) + w * dA * N(a) * traction(3);
                    end
                end
            end
        end
    end
end


function [pts, wts] = gauss_1d(ngp)
% GAUSS_1D  1D Gauss-Legendre points and weights on [-1,1].
    switch ngp
        case 1
            pts = 0;
            wts = 2;
        case 2
            pts = [-1; 1] / sqrt(3);
            wts = [1; 1];
        case 3
            pts = [-sqrt(3/5); 0; sqrt(3/5)];
            wts = [5/9; 8/9; 5/9];
        case 4
            a = sqrt((3 - 2*sqrt(6/5)) / 7);
            b = sqrt((3 + 2*sqrt(6/5)) / 7);
            w1 = (18 + sqrt(30)) / 36;
            w2 = (18 - sqrt(30)) / 36;
            pts = [-b; -a; a; b];
            wts = [w2; w1; w1; w2];
        otherwise
            error('gauss_1d: ngp must be 1, 2, 3, or 4');
    end
end
