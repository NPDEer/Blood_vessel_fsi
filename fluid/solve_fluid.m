function [u_sol, p_sol] = solve_fluid(mesh, params, u_n, w_mesh)
% SOLVE_FLUID  Solve one time step of incompressible Navier-Stokes with Picard iteration.
%   [u_sol, p_sol] = solve_fluid(mesh, params, u_n, w_mesh)
%
%   Inputs:
%     mesh   - fluid mesh struct from generate_fluid_mesh
%     params - parameter struct from physical_params
%     u_n    - velocity at previous time step (ndof_vel x 1)
%     w_mesh - ALE mesh velocity (ndof_vel x 1)
%
%   Outputs:
%     u_sol  - velocity solution (ndof_vel x 1)
%     p_sol  - pressure solution (ndof_pres x 1)
%
%   BCs:
%     Inlet  (z=0): parabolic u_z = U_max*(1-r^2/R^2), u_x=u_y=0
%     Interface: no-slip (u=0) unless mesh.interface_vel is set
%     Outlet (z=L): natural BC (stress-free, do nothing)

    max_picard = 20;
    tol_picard = 1e-6;

    ndof_vel  = mesh.ndof_vel;
    ndof_pres = mesh.ndof_pres;
    total_dof = ndof_vel + ndof_pres;

    R     = params.R_inner;
    U_max = params.U_max;

    % --- Build boundary condition arrays ---
    bc_dofs = [];
    bc_vals = [];

    % Inlet BCs: parabolic profile u_z = U_max*(1 - r^2/R^2), u_x=u_y=0
    for i = 1:length(mesh.inlet_nodes)
        nid = mesh.inlet_nodes(i);
        x = mesh.coords(nid, 1);
        y = mesh.coords(nid, 2);
        r2 = x^2 + y^2;

        uz = U_max * (1 - r2 / R^2);

        bc_dofs = [bc_dofs; 3*(nid-1)+1; 3*(nid-1)+2; 3*(nid-1)+3];
        bc_vals = [bc_vals; 0; 0; uz];
    end

    % Interface BCs: no-slip (u=0) or prescribed velocity from FSI
    if isfield(mesh, 'interface_vel') && ~isempty(mesh.interface_vel)
        % FSI coupling: prescribed interface velocity
        for i = 1:length(mesh.interface_nodes)
            nid = mesh.interface_nodes(i);
            bc_dofs = [bc_dofs; 3*(nid-1)+1; 3*(nid-1)+2; 3*(nid-1)+3];
            bc_vals = [bc_vals; mesh.interface_vel(i, 1); ...
                               mesh.interface_vel(i, 2); ...
                               mesh.interface_vel(i, 3)];
        end
    else
        % No FSI: no-slip on interface (rigid wall)
        for i = 1:length(mesh.interface_nodes)
            nid = mesh.interface_nodes(i);
            bc_dofs = [bc_dofs; 3*(nid-1)+1; 3*(nid-1)+2; 3*(nid-1)+3];
            bc_vals = [bc_vals; 0; 0; 0];
        end
    end

    % Remove duplicate BC DOFs (inlet and interface nodes might overlap)
    [bc_dofs, ia] = unique(bc_dofs);
    bc_vals = bc_vals(ia);

    % --- Picard iteration ---
    u_prev = u_n;  % initial guess from previous time step

    for iter = 1:max_picard
        % Assemble
        [A, rhs] = assemble_ns(mesh, params, u_prev, u_n, w_mesh);

        % Apply boundary conditions
        [A, rhs] = apply_bc(A, rhs, bc_dofs, bc_vals);

        % Solve
        sol = A \ rhs;

        u_new = sol(1:ndof_vel);
        p_new = sol(ndof_vel+1:end);

        % Check convergence
        du = norm(u_new - u_prev);
        if du < tol_picard * (norm(u_new) + eps)
            break;
        end

        u_prev = u_new;
    end

    u_sol = u_new;
    p_sol = p_new;
end
