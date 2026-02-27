function mesh = generate_solid_mesh(params)
% GENERATE_SOLID_MESH  Structured Q2 hexahedral mesh for annular solid domain.
%
%   mesh = generate_solid_mesh(params)
%
%   Generates a structured mesh filling the vessel wall annulus
%   R_inner <= r <= R_outer. No axis singularity.
%
%   Inputs:
%     params - struct from physical_params() with fields:
%              R_inner, R_outer, L, Nr_s, Ntheta, Nz
%
%   Outputs:
%     mesh - struct with fields:
%       coords          - (Nnodes x 3) node coordinates [x, y, z]
%       elems           - (Nelem x 27) Q2 element connectivity
%       interface_nodes - node indices at r = R_inner (inner wall)
%       outer_nodes     - node indices at r = R_outer (outer wall)
%       end_nodes       - node indices at z = 0 and z = L
%       nnodes          - total number of nodes
%       nelem           - total number of elements
%       ndof            - total DOFs (3 * nnodes)

    R_in  = params.R_inner;
    R_out = params.R_outer;
    L     = params.L;
    Nr    = params.Nr_s;
    Nth   = params.Ntheta;
    Nz    = params.Nz;

    % Q2 node counts per direction
    nr  = 2*Nr + 1;    % radial
    nth = 2*Nth;        % circumferential (periodic, no +1)
    nz  = 2*Nz + 1;    % axial

    % Node positions
    r_nodes     = linspace(R_in, R_out, nr);
    theta_nodes = linspace(0, 2*pi, nth + 1);
    theta_nodes = theta_nodes(1:nth);
    z_nodes     = linspace(0, L, nz);

    % --- Node numbering ---
    % Simple structured: node_id(i,j,k) = (k-1)*nth*nr + (j-1)*nr + i
    % with periodic wrap in j
    nnodes = nr * nth * nz;

    function id = node_id(i, j, k)
        jj = mod(j - 1, nth) + 1;  % periodic wrap
        id = (k-1)*nth*nr + (jj-1)*nr + i;
    end

    % --- Generate coordinates ---
    coords = zeros(nnodes, 3);
    for k = 1:nz
        for j = 1:nth
            for i = 1:nr
                nid = node_id(i, j, k);
                r  = r_nodes(i);
                th = theta_nodes(j);
                coords(nid, :) = [r*cos(th), r*sin(th), z_nodes(k)];
            end
        end
    end

    % --- Element connectivity ---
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

                i_start = 2*(ei-1) + 1;
                j_start = 2*(ej-1) + 1;
                k_start = 2*(ek-1) + 1;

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

                elems(elem_idx, :) = tp_nodes(perm);
            end
        end
    end

    % --- Boundary node sets ---
    % Interface nodes: inner wall (i = 1, r = R_inner)
    interface_nodes = zeros(nth * nz, 1);
    idx = 0;
    for k = 1:nz
        for j = 1:nth
            idx = idx + 1;
            interface_nodes(idx) = node_id(1, j, k);
        end
    end

    % Outer wall nodes (i = nr, r = R_outer)
    outer_nodes = zeros(nth * nz, 1);
    idx = 0;
    for k = 1:nz
        for j = 1:nth
            idx = idx + 1;
            outer_nodes(idx) = node_id(nr, j, k);
        end
    end

    % End nodes: z = 0 (k=1) and z = L (k=nz)
    end_nodes = zeros(nr * nth * 2, 1);
    idx = 0;
    for j = 1:nth
        for i = 1:nr
            idx = idx + 1;
            end_nodes(idx) = node_id(i, j, 1);
        end
    end
    for j = 1:nth
        for i = 1:nr
            idx = idx + 1;
            end_nodes(idx) = node_id(i, j, nz);
        end
    end

    % --- Assemble output struct ---
    mesh.coords          = coords;
    mesh.elems           = elems;
    mesh.interface_nodes = interface_nodes;
    mesh.outer_nodes     = outer_nodes;
    mesh.end_nodes       = end_nodes;
    mesh.nnodes          = nnodes;
    mesh.nelem           = nelem;
    mesh.ndof            = 3 * nnodes;
end
