function [new_coords, d_mesh_vec] = update_ale_mesh(mesh, params, d_interface)
% UPDATE_ALE_MESH  Laplacian smoothing for ALE mesh motion.
%
%   [new_coords, d_mesh_vec] = update_ale_mesh(mesh, params, d_interface)
%
%   Solves the Laplacian equation nabla^2 d_mesh = 0 on the fluid domain
%   with Dirichlet BCs:
%     d_mesh = d_interface   on interface nodes (r = R_inner)
%     d_mesh = 0             on inlet and outlet nodes
%
%   Inputs:
%     mesh        - fluid mesh struct (reference configuration)
%     params      - physical parameters struct
%     d_interface - (n_iface x 3) displacement at interface nodes
%
%   Outputs:
%     new_coords  - (Nnodes x 3) updated node coordinates
%     d_mesh_vec  - (ndof_vel x 1) mesh displacement vector (3 per node)

    nnodes = mesh.nnodes;
    nelem  = mesh.nelem;
    ngp    = params.ngauss;

    % --- Assemble scalar Laplacian stiffness matrix ---
    [gp, gw] = gauss_hex(ngp);
    ngp_total = size(gp, 1);

    % Triplet storage for sparse assembly
    npe = 27;  % nodes per Q2 hex element
    max_entries = nelem * npe * npe;
    II = zeros(max_entries, 1);
    JJ = zeros(max_entries, 1);
    VV = zeros(max_entries, 1);
    idx = 0;

    for e = 1:nelem
        enodes = mesh.elems(e, :);
        xe = mesh.coords(enodes, :);  % 27 x 3

        Ke = zeros(npe, npe);

        for q = 1:ngp_total
            [N, dNdxi] = shape_Q2_hex(gp(q,1), gp(q,2), gp(q,3));

            % Jacobian: J = dNdxi' * xe  (3x3)
            J = dNdxi' * xe;
            detJ = det(J);
            invJ = J \ eye(3);

            % Shape function derivatives in physical coords: dNdx = dNdxi * invJ
            dNdx = dNdxi * invJ;  % 27 x 3

            % Accumulate: Ke(a,b) += w * detJ * dNdx(a,:) * dNdx(b,:)'
            Ke = Ke + gw(q) * detJ * (dNdx * dNdx');
        end

        % Store in triplet format
        for a = 1:npe
            for b = 1:npe
                idx = idx + 1;
                II(idx) = enodes(a);
                JJ(idx) = enodes(b);
                VV(idx) = Ke(a, b);
            end
        end
    end

    K_lap = sparse(II(1:idx), JJ(1:idx), VV(1:idx), nnodes, nnodes);

    % --- Solve for each displacement component ---
    d_mesh = zeros(nnodes, 3);

    % BC nodes: interface gets d_interface, inlet/outlet get zero
    iface_nodes = mesh.interface_nodes(:);
    inlet_nodes = mesh.inlet_nodes(:);
    outlet_nodes = mesh.outlet_nodes(:);

    % Zero-displacement BC DOFs (inlet + outlet)
    zero_bc_dofs = unique([inlet_nodes; outlet_nodes]);

    for comp = 1:3
        % Build BC arrays for this component
        % Interface nodes
        iface_vals = d_interface(:, comp);

        % Combine all BC DOFs and values
        all_bc_dofs = [iface_nodes; zero_bc_dofs];
        all_bc_vals = [iface_vals; zeros(length(zero_bc_dofs), 1)];

        % Remove duplicates: if a node appears in both interface and inlet/outlet,
        % keep the first occurrence (interface takes priority, but typically
        % they don't overlap; inlet/outlet override if they do overlap at corners)
        [all_bc_dofs, ia] = unique(all_bc_dofs, 'stable');
        all_bc_vals = all_bc_vals(ia);

        % Make a copy of K_lap since apply_bc modifies K in-place
        K_comp = K_lap;
        f_comp = zeros(nnodes, 1);

        [K_comp, f_comp] = apply_bc(K_comp, f_comp, all_bc_dofs, all_bc_vals);

        d_mesh(:, comp) = K_comp \ f_comp;
    end

    % --- Update coordinates ---
    new_coords = mesh.coords + d_mesh;

    % --- Pack into vector form (3 DOFs per node, interleaved) ---
    d_mesh_vec = zeros(mesh.ndof_vel, 1);
    d_mesh_vec(1:3:end) = d_mesh(:, 1);
    d_mesh_vec(2:3:end) = d_mesh(:, 2);
    d_mesh_vec(3:3:end) = d_mesh(:, 3);

end
