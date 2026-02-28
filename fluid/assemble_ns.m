function [A, rhs] = assemble_ns(mesh, params, u_prev, u_n, w_mesh)
% ASSEMBLE_NS  Assemble Navier-Stokes system (ALE, backward Euler, Picard).
%   [A, rhs] = assemble_ns(mesh, params, u_prev, u_n, w_mesh)
%
%   Block system:
%     [M/dt + C(u_prev-w) + K_visc, -G] [u^{n+1}]   [M/dt * u_n]
%     [D,                            0 ] [p^{n+1}] = [0          ]
%
%   where D = -G' (negative transpose of gradient block).
%
%   Inputs:
%     mesh   - fluid mesh struct from generate_fluid_mesh
%     params - parameter struct from physical_params
%     u_prev - velocity from previous Picard iteration (ndof_vel x 1)
%     u_n    - velocity at previous time step (ndof_vel x 1)
%     w_mesh - ALE mesh velocity (ndof_vel x 1)
%
%   Outputs:
%     A   - (total_dof x total_dof) sparse matrix
%     rhs - (total_dof x 1) right-hand side vector
%       where total_dof = ndof_vel + ndof_pres

    rho   = params.rho_f;
    mu    = params.mu;
    dt    = params.dt;
    ngp   = params.ngauss;

    ndof_vel  = mesh.ndof_vel;
    ndof_pres = mesh.ndof_pres;
    total_dof = ndof_vel + ndof_pres;
    nelem     = mesh.nelem;

    % Map pressure nodes to sequential DOF indices
    pres_node_to_dof = sparse(mesh.pres_nodes, 1, 1:ndof_pres, mesh.nnodes, 1);

    % Gauss quadrature
    [gpts, gwts] = gauss_hex(ngp);
    ngptot = size(gpts, 1);

    % Pre-allocate triplet arrays
    % Each element: vel block is 81x81, pressure-vel coupling is 81x8 (and 8x81)
    % Total entries per element: 81*81 + 2*81*8 + 8*8
    n_vel  = 81;   % 27 nodes * 3 components
    n_pres = 8;    % 8 pressure nodes
    n_total = n_vel + n_pres;  % 89
    nnz_per_elem = n_total * n_total;
    total_nnz = nnz_per_elem * nelem;

    II = zeros(total_nnz, 1);
    JJ = zeros(total_nnz, 1);
    VV = zeros(total_nnz, 1);

    rhs = zeros(total_dof, 1);
    offset = 0;

    for e = 1:nelem
        enodes_Q2 = mesh.elems(e, :);      % 1x27
        enodes_Q1 = mesh.elems_Q1(e, :);   % 1x8
        xe = mesh.coords(enodes_Q2, :);    % 27x3

        % Element velocity DOFs
        vel_dofs = zeros(n_vel, 1);
        for a = 1:27
            for d = 1:3
                vel_dofs(3*(a-1)+d) = 3*(enodes_Q2(a)-1) + d;
            end
        end

        % Element pressure DOFs (offset by ndof_vel)
        pres_dofs = zeros(n_pres, 1);
        for a = 1:8
            pres_dofs(a) = ndof_vel + full(pres_node_to_dof(enodes_Q1(a)));
        end

        % Extract element velocity vectors
        ue_prev = u_prev(vel_dofs);  % 81x1
        ue_n    = u_n(vel_dofs);     % 81x1
        we      = w_mesh(vel_dofs);  % 81x1

        % Element matrices
        Ke  = zeros(n_vel, n_vel);    % viscous + mass/dt + convection
        Me_rhs = zeros(n_vel, 1);     % mass/dt * u_n contribution
        Ge  = zeros(n_vel, n_pres);   % pressure gradient block

        for g = 1:ngptot
            xi   = gpts(g, 1);
            eta  = gpts(g, 2);
            zeta = gpts(g, 3);
            w    = gwts(g);

            [N2, dN2dxi] = shape_Q2_hex(xi, eta, zeta);
            [N1, ~]      = shape_Q1_hex(xi, eta, zeta);

            % Jacobian
            J    = dN2dxi' * xe;   % 3x3
            detJ = det(J);
            dN2dx = dN2dxi / J;    % 27x3, physical derivatives

            jw = w * detJ;  % quadrature weight * Jacobian determinant

            % Compute velocity at Gauss point from previous Picard iterate
            u_gp = zeros(3, 1);
            w_gp = zeros(3, 1);
            for a = 1:27
                for d = 1:3
                    u_gp(d) = u_gp(d) + N2(a) * ue_prev(3*(a-1)+d);
                    w_gp(d) = w_gp(d) + N2(a) * we(3*(a-1)+d);
                end
            end

            % ALE convection velocity
            c_gp = u_gp - w_gp;

            % Assemble element matrices node-by-node
            for a = 1:27
                for b = 1:27
                    % Mass matrix contribution: rho * N_a * N_b / dt
                    mass_ab = rho * N2(a) * N2(b) / dt * jw;

                    % Viscous contribution: mu * grad(N_a) : grad(N_b)
                    visc_ab = mu * (dN2dx(a,:) * dN2dx(b,:)') * jw;

                    % Convection contribution: rho * N_a * (c . grad(N_b))
                    conv_ab = rho * N2(a) * (c_gp' * dN2dx(b,:)') * jw;

                    % Add to diagonal blocks (same component)
                    for d = 1:3
                        row = 3*(a-1)+d;
                        col = 3*(b-1)+d;
                        Ke(row, col) = Ke(row, col) + mass_ab + visc_ab + conv_ab;
                    end

                    % Additional viscous term: mu * dN_a/dx_j * dN_b/dx_i
                    % (from symmetric gradient: mu * (grad u + grad u^T))
                    % This gives off-diagonal coupling between components
                    for di = 1:3
                        for dj = 1:3
                            row = 3*(a-1)+di;
                            col = 3*(b-1)+dj;
                            Ke(row, col) = Ke(row, col) + mu * dN2dx(a, dj) * dN2dx(b, di) * jw;
                        end
                    end
                end

                % RHS: mass/dt * u_n
                for d = 1:3
                    row = 3*(a-1)+d;
                    for b = 1:27
                        Me_rhs(row) = Me_rhs(row) + rho * N2(a) * N2(b) / dt * jw * ue_n(3*(b-1)+d);
                    end
                end
            end

            % Pressure gradient block G: G(vel_dof_d, pres_dof) = integral(dN2_a/dx_d * N1_b)
            for a = 1:27
                for b = 1:8
                    val = N1(b) * jw;
                    for d = 1:3
                        Ge(3*(a-1)+d, b) = Ge(3*(a-1)+d, b) + dN2dx(a, d) * val;
                    end
                end
            end
        end

        % Assemble element block: [Ke, -Ge; -Ge', zeros]
        all_dofs = [vel_dofs; pres_dofs];
        Ae = [Ke, -Ge; -Ge', zeros(n_pres, n_pres)];
        fe = [Me_rhs; zeros(n_pres, 1)];

        % Store in triplet format
        [rows, cols] = ndgrid(1:n_total, 1:n_total);
        idx_range = offset + (1:nnz_per_elem);
        II(idx_range) = all_dofs(rows(:));
        JJ(idx_range) = all_dofs(cols(:));
        VV(idx_range) = Ae(:);
        offset = offset + nnz_per_elem;

        % Accumulate RHS
        rhs(all_dofs) = rhs(all_dofs) + fe;
    end

    % Assemble sparse matrix
    A = sparse(II, JJ, VV, total_dof, total_dof);
end
