function [N, dNdxi] = shape_Q2_hex(xi, eta, zeta)
% SHAPE_Q2_HEX  27-node triquadratic hexahedral shape functions on [-1,1]^3.
%
%   [N, dNdxi] = shape_Q2_hex(xi, eta, zeta)
%
%   Inputs:
%     xi, eta, zeta  - coordinates in reference domain [-1,1]^3 (scalars)
%
%   Outputs:
%     N      - 1x27 shape function values
%     dNdxi  - 27x3 shape function derivatives [dN/dxi, dN/deta, dN/dzeta]
%
%   Node ordering: 8 corners, 12 edge midpoints, 6 face centers, 1 body center.
%   Built as tensor product of 1D quadratic Lagrange functions at {-1, 0, +1}.

% 1D quadratic Lagrange basis at nodes {-1, 0, +1}
%   L1(t) = t*(t-1)/2   (node at -1)
%   L2(t) = (1-t^2)     (node at  0)  -- note: 1-t^2 = -(t-1)(t+1)
%   L3(t) = t*(t+1)/2   (node at +1)
L  = @(t) [t.*(t-1)/2;  1-t.^2;  t.*(t+1)/2];
dL = @(t) [(2*t-1)/2;   -2*t;    (2*t+1)/2];

Lxi  = L(xi);    dLxi  = dL(xi);
Leta = L(eta);   dLeta = dL(eta);
Lze  = L(zeta);  dLze  = dL(zeta);

% Build all 27 tensor-product shape functions
% Tensor index = (k-1)*9 + (j-1)*3 + i, with i,j,k in {1,2,3}
N_tp = zeros(27, 1);

% First loop: compute shape function values
for k = 1:3
    for j = 1:3
        for i = 1:3
            idx = (k-1)*9 + (j-1)*3 + i;
            N_tp(idx) = Lxi(i) * Leta(j) * Lze(k);
        end
    end
end

% Second loop: compute derivatives only if requested
if nargout > 1
    dNdxi_tp = zeros(27, 3);
    for k = 1:3
        for j = 1:3
            for i = 1:3
                idx = (k-1)*9 + (j-1)*3 + i;
                dNdxi_tp(idx,1) = dLxi(i) * Leta(j) * Lze(k);
                dNdxi_tp(idx,2) = Lxi(i) * dLeta(j) * Lze(k);
                dNdxi_tp(idx,3) = Lxi(i) * Leta(j) * dLze(k);
            end
        end
    end
end

% Permutation from tensor-product ordering to standard FEM ordering:
% 8 corners, 12 edge midpoints, 6 face centers, 1 body center
perm = [1 3 9 7 19 21 27 25 ...       % corners
        2 6 8 4 20 24 26 22 ...       % edge midpoints (bottom/top face edges)
        10 12 18 16 ...               % edge midpoints (vertical edges)
        5 23 11 15 17 13 ...          % face centers
        14];                           % body center

N = N_tp(perm)';  % Return as 1x27 row vector

if nargout > 1
    dNdxi = dNdxi_tp(perm, :);
end

end
