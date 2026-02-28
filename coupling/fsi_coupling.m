function [u_new, p_new, d_new, info] = fsi_coupling(fmesh, smesh, params, u_n, p_n, d_n, d_n_prev)
% FSI_COUPLING  One time step of Dirichlet-Neumann partitioned FSI.
%
%   [u_new, p_new, d_new, info] = fsi_coupling(fmesh, smesh, params, u_n, p_n, d_n, d_n_prev)
%
%   Uses Aitken dynamic relaxation on the interface displacement to
%   converge the fluid-structure coupling within each time step.
%
%   Inputs:
%     fmesh    - fluid mesh struct (reference configuration)
%     smesh    - solid mesh struct
%     params   - physical parameters (from physical_params)
%     u_n      - fluid velocity at time n (ndof_vel x 1)
%     p_n      - fluid pressure at time n (ndof_pres x 1)
%     d_n      - structure displacement at time n (ndof_s x 1)
%     d_n_prev - structure displacement at time n-1 (ndof_s x 1)
%
%   Outputs:
%     u_new    - fluid velocity at time n+1 (ndof_vel x 1)
%     p_new    - fluid pressure at time n+1 (ndof_pres x 1)
%     d_new    - structure displacement at time n+1 (ndof_s x 1)
%     info     - struct with .converged, .iter, .residual

    dt      = params.dt;
    tol_fsi = params.tol_fsi;
    max_fsi = params.max_fsi;
    omega   = params.omega0;

    n_iface = length(smesh.interface_nodes);

    % Extract interface displacement at time n from solid DOF vector
    d_iface_n = zeros(n_iface, 3);
    for i = 1:n_iface
        nd = smesh.interface_nodes(i);
        d_iface_n(i, :) = d_n(3*(nd-1) + (1:3))';
    end

    % Initialize current interface displacement guess
    d_iface_k = d_iface_n;

    % Mesh displacement from previous iteration (zero for first iteration)
    d_mesh_prev = zeros(fmesh.ndof_vel, 1);

    r_prev = [];
    info.converged = false;
    info.iter = 0;
    info.residual = Inf;

    for k = 1:max_fsi
        % 1. ALE mesh update
        [new_coords, d_mesh_k] = update_ale_mesh(fmesh, params, d_iface_k);

        % Copy fluid mesh and update coordinates
        fmesh_k = fmesh;
        fmesh_k.coords = new_coords;

        % Mesh velocity
        w_mesh = (d_mesh_k - d_mesh_prev) / dt;

        % 2. Set interface velocity on fluid mesh
        iface_vel = displacement_to_velocity(d_iface_k, d_iface_n, dt);
        fmesh_k.interface_vel = iface_vel;

        % 3. Solve fluid
        [u_new, p_new] = solve_fluid(fmesh_k, params, u_n, w_mesh);

        % 4. Compute interface stress
        stress = compute_interface_stress(fmesh_k, params, u_new, p_new);

        % 5. Transfer stress to structure
        iface_stress.nodes  = smesh.interface_nodes;
        iface_stress.values = stress.values;

        % 6. Solve structure
        d_new = solve_solid(smesh, params, iface_stress, d_n, d_n_prev);

        % 7. Extract new interface displacement from structure solution
        d_iface_new = zeros(n_iface, 3);
        for i = 1:n_iface
            nd = smesh.interface_nodes(i);
            d_iface_new(i, :) = d_new(3*(nd-1) + (1:3))';
        end

        % 8. Residual
        r_k = d_iface_new - d_iface_k;
        r_vec = r_k(:);

        % 9. Convergence check
        res = norm(r_vec) / max(norm(d_iface_k(:)), 1e-15);
        fprintf('  FSI iter %d: res = %.3e, omega = %.4f\n', k, res, omega);

        if res < tol_fsi
            info.converged = true;
            info.iter = k;
            info.residual = res;
            return;
        end

        % 10. Aitken relaxation
        if k > 1 && ~isempty(r_prev)
            dr = r_vec - r_prev;
            denom = dr' * dr;
            if denom > 0
                omega = -omega * (r_prev' * dr) / denom;
                omega = max(0.01, min(1.0, omega));
            end
        end

        % Update interface displacement with relaxation
        d_iface_k = d_iface_k + omega * r_k;

        % Store residual for next Aitken step
        r_prev = r_vec;

        % Update mesh displacement for next iteration
        d_mesh_prev = d_mesh_k;
    end

    % Did not converge within max iterations
    info.converged = false;
    info.iter = max_fsi;
    info.residual = res;
    fprintf('  FSI: did NOT converge after %d iterations (res = %.3e)\n', max_fsi, res);
end
