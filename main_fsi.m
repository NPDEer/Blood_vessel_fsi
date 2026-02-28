%% main_fsi.m - Blood flow-vessel wall FSI simulation
% 3D partitioned FSI solver for blood flow through a deformable vessel.
% Uses Dirichlet-Neumann coupling with Aitken relaxation.

clear; clc; close all;
addpath(genpath('.'));

%% Parameters
params = physical_params();

fprintf('=== Blood Flow-Vessel Wall FSI Simulation ===\n');
fprintf('Fluid: rho=%.0f kg/m^3, mu=%.4f Pa*s\n', params.rho_f, params.mu);
fprintf('Solid: rho=%.0f kg/m^3, E=%.0e Pa, nu=%.2f\n', params.rho_s, params.E, params.nu);
fprintf('Geometry: R_inner=%.1f mm, R_outer=%.1f mm, L=%.1f mm\n', ...
    params.R_inner*1e3, params.R_outer*1e3, params.L*1e3);
fprintf('Time: dt=%.4f s, T=%.3f s\n', params.dt, params.T);

%% Generate meshes
fprintf('\nGenerating meshes...\n');
fmesh = generate_fluid_mesh(params);
smesh = generate_solid_mesh(params);

fprintf('Fluid mesh: %d nodes, %d elements, %d vel DOFs, %d pres DOFs\n', ...
    fmesh.nnodes, fmesh.nelem, fmesh.ndof_vel, fmesh.ndof_pres);
fprintf('Solid mesh: %d nodes, %d elements, %d DOFs\n', ...
    smesh.nnodes, smesh.nelem, smesh.ndof);

%% Initial conditions
u = zeros(fmesh.ndof_vel, 1);
p = zeros(fmesh.ndof_pres, 1);
d = zeros(smesh.ndof, 1);
d_prev = zeros(smesh.ndof, 1);

%% Inline ternary helper
iff = @(c, a, b) subsref({b, a}, struct('type', '{}', 'subs', {{c + 1}}));

%% Time loop
nsteps = round(params.T / params.dt);
save_interval = max(1, round(0.1 / params.dt));  % Save every 0.1s
results = struct('t', [], 'u', {{}}, 'p', {{}}, 'd', {{}});

fprintf('\n=== Starting time integration: %d steps ===\n', nsteps);

for n = 1:nsteps
    t = n * params.dt;
    fprintf('\nTime step %d/%d, t = %.4f s\n', n, nsteps, t);

    [u_new, p_new, d_new, info] = fsi_coupling(fmesh, smesh, params, u, p, d, d_prev);

    fprintf('  FSI: %s in %d iters (res=%.2e)\n', ...
        iff(info.converged, 'converged', 'NOT converged'), info.iter, info.residual);

    d_prev = d;
    d = d_new;
    u = u_new;
    p = p_new;

    if mod(n, save_interval) == 0 || n == nsteps
        idx = length(results.t) + 1;
        results.t(idx) = t;
        results.u{idx} = u;
        results.p{idx} = p;
        results.d{idx} = d;
    end
end

fprintf('\n=== Simulation complete. Saved %d snapshots ===\n', length(results.t));

%% Post-processing
fprintf('\nGenerating plots...\n');
for i = 1:length(results.t)
    plot_velocity(fmesh, results.u{i}, results.t(i), params);
    plot_pressure(fmesh, results.p{i}, results.t(i), params);
    plot_displacement(smesh, results.d{i}, results.t(i), params);
end
plot_mesh(fmesh, smesh, results.d{end}, params);
fprintf('Done.\n');
