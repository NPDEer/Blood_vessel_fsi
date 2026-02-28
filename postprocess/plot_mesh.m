function plot_mesh(fmesh, smesh, d_sol, ~)
% PLOT_MESH  Visualize fluid and solid meshes on the midplane.
%
%   plot_mesh(fmesh, smesh, d_sol, params)
%
%   Plots midplane (y ~ 0) nodes for both fluid (blue) and solid (red),
%   showing original and deformed configurations side by side.
%
%   Inputs:
%     fmesh  - fluid mesh struct from generate_fluid_mesh
%     smesh  - solid mesh struct from generate_solid_mesh
%     d_sol  - solid displacement solution vector (ndof x 1)
%     params - physical parameters struct (unused, reserved for future use)

    amp = 100;  % amplification factor

    % --- Fluid midplane nodes ---
    fc = fmesh.coords;
    y_range_f = max(fc(:, 2)) - min(fc(:, 2));
    tol_f = max(y_range_f / 20, 1e-10);
    f_mask = abs(fc(:, 2)) < tol_f;
    f_idx = find(f_mask);

    % --- Solid midplane nodes ---
    sc = smesh.coords;
    y_range_s = max(sc(:, 2)) - min(sc(:, 2));
    tol_s = max(y_range_s / 20, 1e-10);
    s_mask = abs(sc(:, 2)) < tol_s;
    s_idx = find(s_mask);

    % Compute deformed solid coordinates (midplane nodes)
    s_deformed = sc;
    for nd = 1:smesh.nnodes
        dofs = 3*(nd-1) + (1:3);
        s_deformed(nd, :) = sc(nd, :) + amp * d_sol(dofs)';
    end

    fig = figure('Name', 'Mesh overview', 'Visible', 'off');

    % Subplot 1: original mesh
    subplot(1, 2, 1);
    hold on;
    if ~isempty(f_idx)
        scatter(fc(f_idx, 3) * 1e3, fc(f_idx, 1) * 1e3, 10, 'b', 'filled');
    end
    if ~isempty(s_idx)
        scatter(sc(s_idx, 3) * 1e3, sc(s_idx, 1) * 1e3, 10, 'r', 'filled');
    end
    hold off;
    axis equal;
    xlabel('z [mm]');
    ylabel('x [mm]');
    title('Original mesh (midplane y~0)');
    legend('Fluid', 'Solid', 'Location', 'best');

    % Subplot 2: deformed mesh (amplified)
    subplot(1, 2, 2);
    hold on;
    if ~isempty(f_idx)
        scatter(fc(f_idx, 3) * 1e3, fc(f_idx, 1) * 1e3, 10, 'b', 'filled');
    end
    if ~isempty(s_idx)
        scatter(s_deformed(s_idx, 3) * 1e3, s_deformed(s_idx, 1) * 1e3, 10, 'r', 'filled');
    end
    hold off;
    axis equal;
    xlabel('z [mm]');
    ylabel('x [mm]');
    title(sprintf('Deformed mesh (amp=%dx, midplane y~0)', amp));
    legend('Fluid', 'Solid', 'Location', 'best');

    sgtitle('Fluid-solid mesh');
    drawnow;
end
