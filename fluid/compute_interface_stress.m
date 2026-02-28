function stress = compute_interface_stress(mesh, params, u_sol, p_sol)
% COMPUTE_INTERFACE_STRESS  Compute fluid traction on the interface.
%   stress = compute_interface_stress(mesh, params, u_sol, p_sol)
%
%   Computes consistent nodal forces from the fluid stress tensor on the
%   interface boundary (outermost radial surface of the fluid domain).
%
%   Inputs:
%     mesh   - fluid mesh struct from generate_fluid_mesh
%     params - parameter struct from physical_params
%     u_sol  - velocity solution (ndof_vel x 1)
%     p_sol  - pressure solution (ndof_pres x 1)
%
%   Outputs:
%     stress - struct with fields:
%       .nodes  - (n_iface x 1) interface node indices
%       .values - (n_iface x 3) traction force at each interface node

    mu  = params.mu;
    ngp = params.ngauss;

    ndof_vel  = mesh.ndof_vel;
    ndof_pres = mesh.ndof_pres;

    % Map pressure nodes to sequential DOF indices
    pres_node_to_dof = sparse(mesh.pres_nodes, 1, 1:ndof_pres, mesh.nnodes, 1);

    % 1D Gauss quadrature for surface integration
    [gpts1d, gwts1d] = gauss_1d(ngp);

    % Interface node set
    interface_set = unique(mesh.interface_nodes);
    n_iface = length(interface_set);

    % Accumulate traction forces at interface nodes
    force_accum = zeros(mesh.nnodes, 3);

    for e = 1:mesh.nelem
        enodes_Q2 = mesh.elems(e, :);     % 1x27
        enodes_Q1 = mesh.elems_Q1(e, :);  % 1x8

        % Check if this element has a face on the interface (>= 9 nodes on interface)
        n_on_interface = sum(ismember(enodes_Q2, interface_set));
        if n_on_interface < 9
            continue;
        end

        xe = mesh.coords(enodes_Q2, :);  % 27x3

        % Extract element velocity and pressure
        vel_dofs = zeros(81, 1);
        for a = 1:27
            for d = 1:3
                vel_dofs(3*(a-1)+d) = 3*(enodes_Q2(a)-1) + d;
            end
        end
        ue = u_sol(vel_dofs);  % 81x1

        pe = zeros(8, 1);
        for a = 1:8
            pe(a) = p_sol(full(pres_node_to_dof(enodes_Q1(a))));
        end

        % Surface integral on xi = +1 face (outermost radial face = interface)
        for gi = 1:ngp
            for gj = 1:ngp
                eta  = gpts1d(gi);
                zeta = gpts1d(gj);
                w    = gwts1d(gi) * gwts1d(gj);

                xi = 1;  % outer face

                [N2, dN2dxi] = shape_Q2_hex(xi, eta, zeta);
                [N1, ~]      = shape_Q1_hex(xi, eta, zeta);

                % Jacobian
                J    = dN2dxi' * xe;   % 3x3
                dN2dx = dN2dxi / J;    % 27x3

                % Surface tangent vectors at xi = +1 face
                dxdeta  = dN2dxi(:, 2)' * xe;  % 1x3
                dxdzeta = dN2dxi(:, 3)' * xe;  % 1x3

                % Surface normal (outward from element at xi=+1)
                n_vec = cross(dxdeta, dxdzeta);
                dA = norm(n_vec);
                n_hat = n_vec / dA;

                % Compute pressure at this point
                p_gp = N1 * pe;

                % Compute velocity gradient at this point
                grad_u = zeros(3, 3);  % grad_u(i,j) = du_i/dx_j
                for a = 1:27
                    for di = 1:3
                        for dj = 1:3
                            grad_u(di, dj) = grad_u(di, dj) + ...
                                dN2dx(a, dj) * ue(3*(a-1)+di);
                        end
                    end
                end

                % Cauchy stress: sigma = -p*I + mu*(grad_u + grad_u')
                sigma = -p_gp * eye(3) + mu * (grad_u + grad_u');

                % Traction: t = sigma * n_hat'
                traction = (sigma * n_hat')';  % 1x3

                % Accumulate weighted shape function * traction
                for a = 1:27
                    if N2(a) ~= 0
                        nid = enodes_Q2(a);
                        force_accum(nid, :) = force_accum(nid, :) + ...
                            w * dA * N2(a) * traction;
                    end
                end
            end
        end
    end

    % Extract interface node forces
    stress.nodes  = interface_set(:);
    stress.values = force_accum(interface_set, :);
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
