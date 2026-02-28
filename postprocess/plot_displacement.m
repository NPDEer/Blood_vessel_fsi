function plot_displacement(smesh, d_sol, t, ~)
% PLOT_DISPLACEMENT  Visualize displacement on the outer vessel wall surface.
%
%   plot_displacement(smesh, d_sol, t, params)
%
%   Plots displacement magnitude on outer surface nodes and shows the
%   deformed shape with an amplification factor of 100.
%
%   Inputs:
%     smesh  - solid mesh struct from generate_solid_mesh
%     d_sol  - displacement solution vector (ndof x 1), 3 DOFs per node
%     t      - current time (for title)
%     params - physical parameters struct (unused, reserved for future use)

    coords = smesh.coords;
    outer = smesh.outer_nodes;
    amp = 100;  % amplification factor

    % Compute displacement magnitude at outer surface nodes
    dmag = zeros(length(outer), 1);
    d_vec = zeros(length(outer), 3);
    for i = 1:length(outer)
        nd = outer(i);
        dofs = 3*(nd-1) + (1:3);
        d_vec(i, :) = d_sol(dofs)';
        dmag(i) = norm(d_vec(i, :));
    end

    outer_coords = coords(outer, :);

    fig = figure('Name', sprintf('Displacement at t=%.4f s', t), 'Visible', 'off');

    % Subplot 1: displacement magnitude on original surface
    subplot(1, 2, 1);
    scatter3(outer_coords(:, 1) * 1e3, outer_coords(:, 2) * 1e3, ...
        outer_coords(:, 3) * 1e3, 20, dmag * 1e6, 'filled');
    colorbar;
    axis equal;
    xlabel('x [mm]');
    ylabel('y [mm]');
    zlabel('z [mm]');
    title(sprintf('|d| [\\mum], t = %.4f s', t));

    % Subplot 2: deformed shape (amplified)
    subplot(1, 2, 2);
    deformed = outer_coords + amp * d_vec;
    scatter3(deformed(:, 1) * 1e3, deformed(:, 2) * 1e3, ...
        deformed(:, 3) * 1e3, 20, dmag * 1e6, 'filled');
    colorbar;
    axis equal;
    xlabel('x [mm]');
    ylabel('y [mm]');
    zlabel('z [mm]');
    title(sprintf('Deformed (amp=%dx), t = %.4f s', amp, t));

    sgtitle(sprintf('Wall displacement, t = %.4f s', t));
    drawnow;
end
