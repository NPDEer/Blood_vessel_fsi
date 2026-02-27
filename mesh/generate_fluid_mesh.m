function mesh = generate_fluid_mesh(params)
% GENERATE_FLUID_MESH  Structured Q2 hexahedral mesh for cylindrical fluid domain.
%
%   mesh = generate_fluid_mesh(params)
%
%   Generates a structured mesh filling the interior cylinder 0 <= r <= R_inner
%   using a collapsed-axis approach: at r=0, all theta nodes collapse to a
%   single axis node per z-level.
%
%   Inputs:
%     params - struct from physical_params() with fields:
%              R_inner, L, Nr_f, Ntheta, Nz
%
%   Outputs:
%     mesh - struct with fields:
%       coords          - (Nnodes x 3) node coordinates [x, y, z]
%       elems           - (Nelem x 27) Q2 element connectivity
%       elems_Q1        - (Nelem x 8) Q1 pressure connectivity
%       interface_nodes - node indices at r = R_inner
%       inlet_nodes     - node indices at z = 0
%       outlet_nodes    - node indices at z = L
%       nnodes          - total number of nodes
%       nelem           - total number of elements
%       ndof_vel        - velocity DOFs (3 * nnodes)
%       ndof_pres       - pressure DOFs
%       pres_nodes      - unique pressure node indices

    R = params.R_inner;
    L = params.L;
    Nr  = params.Nr_f;
    Nth = params.Ntheta;
    Nz  = params.Nz;

    % Q2 node counts per direction
    nr  = 2*Nr + 1;    % radial: i=1 is axis, i=2..nr are rings
    nth = 2*Nth;        % circumferential (periodic, no +1)
    nz  = 2*Nz + 1;    % axial

    % Radial Q2 node positions (0 to R), nr values
    r_nodes = linspace(0, R, nr);

    % Theta Q2 node positions (0 to 2*pi, periodic: nth points, not nth+1)
    theta_nodes = linspace(0, 2*pi, nth + 1);
    theta_nodes = theta_nodes(1:nth);  % drop the duplicate at 2*pi

    % Axial Q2 node positions
    z_nodes = linspace(0, L, nz);

    % --- Node numbering ---
    % Axis nodes: indices 1..nz (one per z-level, at r=0)
    % Ring nodes: index = nz + (k-1)*nth*(nr-1) + (j-1)*(nr-1) + (i-1)
    %   where i=2..nr (radial ring index), j=1..nth (theta), k=1..nz (axial)
    n_axis = nz;
    n_ring = (nr - 1) * nth * nz;
    nnodes = n_axis + n_ring;

    % Node ID helper (returns global node index)
    %   i: radial index 1..nr (1 = axis)
    %   j: theta index 1..nth (periodic)
    %   k: axial index 1..nz
    function id = node_id(i, j, k)
        if i == 1
            id = k;
        else
            jj = mod(j - 1, nth) + 1;  % periodic wrap
            id = n_axis + (k-1)*nth*(nr-1) + (jj-1)*(nr-1) + (i-1);
        end
    end

    % --- Generate coordinates ---
    coords = zeros(nnodes, 3);

    % Axis nodes
    for k = 1:nz
        coords(k, :) = [0, 0, z_nodes(k)];
    end

    % Ring nodes
    for k = 1:nz
        for j = 1:nth
            for i = 2:nr
                nid = node_id(i, j, k);
                r = r_nodes(i);
                th = theta_nodes(j);
                coords(nid, :) = [r*cos(th), r*sin(th), z_nodes(k)];
            end
        end
    end

    % --- Element connectivity ---
    % Q2 permutation: tensor-product (i,j,k) ordering to standard FEM ordering
    % Same permutation as in shape_Q2_hex.m
    perm = [1 3 9 7 19 21 27 25 ...
            2 6 8 4 20 24 26 22 ...
            10 12 18 16 ...
            5 23 11 15 17 13 ...
            14];

    nelem = Nr * Nth * Nz;
    elems = zeros(nelem, 27);
    elem_idx = 0;

    for ek = 1:Nz
        for ej = 1:Nth
            for ei = 1:Nr
                elem_idx = elem_idx + 1;

                % Starting indices in Q2 grid for this element
                i_start = 2*(ei-1) + 1;
                j_start = 2*(ej-1) + 1;
                k_start = 2*(ek-1) + 1;

                % Build 27 nodes in tensor-product order (i fastest, then j, then k)
                tp_nodes = zeros(27, 1);
                for lk = 1:3
                    for lj = 1:3
                        for li = 1:3
                            tp_idx = (lk-1)*9 + (lj-1)*3 + li;
                            gi = i_start + (li-1);
                            gj = j_start + (lj-1);
                            gk = k_start + (lk-1);
                            tp_nodes(tp_idx) = node_id(gi, gj, gk);
                        end
                    end
                end

                % Apply permutation
                elems(elem_idx, :) = tp_nodes(perm);
            end
        end
    end

    % --- Q1 pressure connectivity (corner nodes = first 8 of Q2) ---
    elems_Q1 = elems(:, 1:8);

    % --- Boundary node sets ---
    % Interface nodes: outermost ring (i = nr)
    interface_nodes = zeros(nth * nz, 1);
    idx = 0;
    for k = 1:nz
        for j = 1:nth
            idx = idx + 1;
            interface_nodes(idx) = node_id(nr, j, k);
        end
    end

    % Inlet nodes: z = 0 (k = 1), including axis
    inlet_nodes = zeros(1 + (nr-1)*nth, 1);
    inlet_nodes(1) = node_id(1, 1, 1);  % axis node
    idx = 1;
    for j = 1:nth
        for i = 2:nr
            idx = idx + 1;
            inlet_nodes(idx) = node_id(i, j, 1);
        end
    end

    % Outlet nodes: z = L (k = nz), including axis
    outlet_nodes = zeros(1 + (nr-1)*nth, 1);
    outlet_nodes(1) = node_id(1, 1, nz);  % axis node
    idx = 1;
    for j = 1:nth
        for i = 2:nr
            idx = idx + 1;
            outlet_nodes(idx) = node_id(i, j, nz);
        end
    end

    % --- Pressure nodes ---
    pres_nodes = unique(elems_Q1(:));

    % --- Assemble output struct ---
    mesh.coords          = coords;
    mesh.elems           = elems;
    mesh.elems_Q1        = elems_Q1;
    mesh.interface_nodes = interface_nodes;
    mesh.inlet_nodes     = inlet_nodes;
    mesh.outlet_nodes    = outlet_nodes;
    mesh.nnodes          = nnodes;
    mesh.nelem           = nelem;
    mesh.ndof_vel        = 3 * nnodes;
    mesh.pres_nodes      = pres_nodes;
    mesh.ndof_pres       = length(pres_nodes);
end
