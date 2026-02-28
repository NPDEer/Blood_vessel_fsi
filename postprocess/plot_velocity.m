function plot_velocity(fmesh, u_sol, t, params)
% PLOT_VELOCITY  Visualize velocity magnitude on cross-sections of the fluid domain.
%
%   plot_velocity(fmesh, u_sol, t, params)
%
%   Plots velocity magnitude at 5 z-locations using scatter plots with
%   color mapped to velocity magnitude.
%
%   Inputs:
%     fmesh  - fluid mesh struct from generate_fluid_mesh
%     u_sol  - velocity solution vector (ndof_vel x 1), 3 DOFs per node
%     t      - current time (for title)
%     params - physical parameters struct

    nnodes = fmesh.nnodes;
    coords = fmesh.coords;

    % Compute velocity magnitude at each node
    vmag = zeros(nnodes, 1);
    for i = 1:nnodes
        dofs = 3*(i-1) + (1:3);
        vmag(i) = norm(u_sol(dofs));
    end

    % Select 5 z-locations for cross-sections
    z_min = min(coords(:, 3));
    z_max = max(coords(:, 3));
    z_locs = linspace(z_min, z_max, 7);
    z_locs = z_locs(2:6);  % interior 5 locations

    fig = figure('Name', sprintf('Velocity at t=%.4f s', t), 'Visible', 'off');

    for s = 1:5
        z_target = z_locs(s);
        % Find nodes near this z-location
        tol_z = (z_max - z_min) / (2 * params.Nz * 4);
        mask = abs(coords(:, 3) - z_target) < tol_z;
        idx = find(mask);

        if isempty(idx)
            continue;
        end

        subplot(1, 5, s);
        scatter(coords(idx, 1) * 1e3, coords(idx, 2) * 1e3, 20, vmag(idx), 'filled');
        colorbar;
        axis equal;
        xlabel('x [mm]');
        ylabel('y [mm]');
        title(sprintf('z=%.1f mm', z_target * 1e3));
        caxis_min = 0;
        caxis_max = max(vmag(idx));
        if caxis_max > caxis_min
            caxis([caxis_min, caxis_max]);
        end
    end

    sgtitle(sprintf('Velocity magnitude [m/s], t = %.4f s', t));
    drawnow;
end
