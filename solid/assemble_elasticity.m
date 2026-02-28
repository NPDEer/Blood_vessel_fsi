function [K, M] = assemble_elasticity(mesh, params)
% ASSEMBLE_ELASTICITY  Assemble stiffness and mass matrices for 3D linear elasticity.
%   [K, M] = assemble_elasticity(mesh, params)
%
%   Q2 27-node hex elements. Returns sparse K and M (ndof x ndof).
%   ndof = 3 * mesh.nnodes (3 displacement components per node).
%
%   Uses isotropic elasticity with Voigt notation:
%     [eps_xx, eps_yy, eps_zz, gamma_xy, gamma_yz, gamma_xz]

    E   = params.E;
    nu  = params.nu;
    rho = params.rho_s;
    ngp = params.ngauss;

    ndof  = mesh.ndof;
    nelem = mesh.nelem;

    % --- Build isotropic elasticity matrix C (6x6 Voigt) ---
    lambda = E * nu / ((1 + nu) * (1 - 2*nu));
    mu     = E / (2 * (1 + nu));

    C = [lambda + 2*mu, lambda,       lambda,       0,  0,  0;
         lambda,       lambda + 2*mu, lambda,       0,  0,  0;
         lambda,       lambda,       lambda + 2*mu, 0,  0,  0;
         0,            0,            0,             mu, 0,  0;
         0,            0,            0,             0,  mu, 0;
         0,            0,            0,             0,  0,  mu];

    % --- Gauss quadrature ---
    [gpts, gwts] = gauss_hex(ngp);
    ngptot = size(gpts, 1);

    % --- Pre-allocate triplet arrays ---
    % Each element contributes 81x81 entries to K and M
    nnz_per_elem = 81 * 81;
    total_nnz = nnz_per_elem * nelem;
    II_K = zeros(total_nnz, 1);
    JJ_K = zeros(total_nnz, 1);
    VV_K = zeros(total_nnz, 1);
    II_M = zeros(total_nnz, 1);
    JJ_M = zeros(total_nnz, 1);
    VV_M = zeros(total_nnz, 1);

    offset = 0;

    % --- Loop over elements ---
    for e = 1:nelem
        elem_nodes = mesh.elems(e, :);          % 1x27
        xe = mesh.coords(elem_nodes, :);        % 27x3

        Ke = zeros(81, 81);
        Me = zeros(81, 81);

        for g = 1:ngptot
            xi   = gpts(g, 1);
            eta  = gpts(g, 2);
            zeta = gpts(g, 3);
            w    = gwts(g);

            [N, dNdxi] = shape_Q2_hex(xi, eta, zeta);

            % Jacobian: J = dNdxi' * xe -> 3x3
            J = dNdxi' * xe;
            detJ = det(J);

            % Physical derivatives: dNdx = dNdxi * inv(J)
            dNdx = dNdxi / J;

            % Build B matrix (6 x 81)
            B = zeros(6, 81);
            for a = 1:27
                col = 3*(a-1);
                B(1, col+1) = dNdx(a, 1);                     % eps_xx
                B(2, col+2) = dNdx(a, 2);                     % eps_yy
                B(3, col+3) = dNdx(a, 3);                     % eps_zz
                B(4, col+1) = dNdx(a, 2);                     % gamma_xy
                B(4, col+2) = dNdx(a, 1);
                B(5, col+2) = dNdx(a, 3);                     % gamma_yz
                B(5, col+3) = dNdx(a, 2);
                B(6, col+1) = dNdx(a, 3);                     % gamma_xz
                B(6, col+3) = dNdx(a, 1);
            end

            Ke = Ke + w * detJ * (B' * C * B);

            % Build N_mat (3 x 81) for mass matrix
            N_mat = zeros(3, 81);
            for a = 1:27
                col = 3*(a-1);
                N_mat(1, col+1) = N(a);
                N_mat(2, col+2) = N(a);
                N_mat(3, col+3) = N(a);
            end

            Me = Me + w * detJ * rho * (N_mat' * N_mat);
        end

        % Global DOF indices for this element
        dofs = zeros(81, 1);
        for a = 1:27
            dofs(3*(a-1)+1) = 3*(elem_nodes(a)-1) + 1;
            dofs(3*(a-1)+2) = 3*(elem_nodes(a)-1) + 2;
            dofs(3*(a-1)+3) = 3*(elem_nodes(a)-1) + 3;
        end

        % Store in triplet arrays
        [rows, cols] = ndgrid(1:81, 1:81);
        idx_range = offset + (1:nnz_per_elem);
        II_K(idx_range) = dofs(rows(:));
        JJ_K(idx_range) = dofs(cols(:));
        VV_K(idx_range) = Ke(:);
        II_M(idx_range) = dofs(rows(:));
        JJ_M(idx_range) = dofs(cols(:));
        VV_M(idx_range) = Me(:);

        offset = offset + nnz_per_elem;
    end

    % --- Assemble sparse matrices ---
    K = sparse(II_K, JJ_K, VV_K, ndof, ndof);
    M = sparse(II_M, JJ_M, VV_M, ndof, ndof);
end
