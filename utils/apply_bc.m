function [K, f] = apply_bc(K, f, bc_dofs, bc_vals)
% APPLY_BC  Symmetric elimination of Dirichlet boundary conditions.
%   [K, f] = apply_bc(K, f, bc_dofs, bc_vals)
%
%   Modifies sparse system K*x = f so that x(bc_dofs) = bc_vals.
%   Uses symmetric elimination to preserve matrix symmetry.

    % Ensure K is sparse
    if ~issparse(K)
        K = sparse(K);
    end

    bc_vals = bc_vals(:);

    % 1. Adjust RHS for free DOFs: f = f - K(:, bc_dofs) * bc_vals
    f = f - K(:, bc_dofs) * bc_vals;

    % 2. Zero rows and columns corresponding to BC DOFs
    K(bc_dofs, :) = 0;
    K(:, bc_dofs) = 0;

    % 3. Set diagonal entries to 1 using sparse indexing
    for i = 1:length(bc_dofs)
        K(bc_dofs(i), bc_dofs(i)) = 1;
    end

    % 4. Set RHS at BC DOFs
    f(bc_dofs) = bc_vals;
end
