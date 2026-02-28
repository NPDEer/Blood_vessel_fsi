function plot_pressure(fmesh, p_sol, t, ~)
% PLOT_PRESSURE  Visualize pressure on midplane slice of the fluid domain.
%
%   plot_pressure(fmesh, p_sol, t, params)
%
%   Plots pressure at nodes near the midplane (y ~ 0) using scatter3.
%
%   Inputs:
%     fmesh  - fluid mesh struct from generate_fluid_mesh
%     p_sol  - pressure solution vector (ndof_pres x 1)
%     t      - current time (for title)
%     params - physical parameters struct (unused, reserved for future use)

    coords = fmesh.coords;
    pres_nodes = fmesh.pres_nodes;

    % Map pressure DOFs to node values
    p_nodal = zeros(length(pres_nodes), 1);
    for i = 1:length(pres_nodes)
        if i <= length(p_sol)
            p_nodal(i) = p_sol(i);
        end
    end

    % Pressure node coordinates
    pcoords = coords(pres_nodes, :);

    % Midplane slice: select nodes near y = 0
    y_range = max(pcoords(:, 2)) - min(pcoords(:, 2));
    tol_y = max(y_range / 20, 1e-10);
    mask = abs(pcoords(:, 2)) < tol_y;
    idx = find(mask);

    if isempty(idx)
        % Fallback: use nodes closest to y=0
        [~, sort_idx] = sort(abs(pcoords(:, 2)));
        n_show = min(50, length(sort_idx));
        idx = sort_idx(1:n_show);
    end

    fig = figure('Name', sprintf('Pressure at t=%.4f s', t), 'Visible', 'off');
    scatter3(pcoords(idx, 1) * 1e3, pcoords(idx, 3) * 1e3, p_nodal(idx), ...
        30, p_nodal(idx), 'filled');
    colorbar;
    xlabel('x [mm]');
    ylabel('z [mm]');
    zlabel('Pressure [Pa]');
    title(sprintf('Pressure (midplane y~0), t = %.4f s', t));
    view(2);
    drawnow;
end
