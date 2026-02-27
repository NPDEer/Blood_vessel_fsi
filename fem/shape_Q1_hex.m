function [N, dNdxi] = shape_Q1_hex(xi, eta, zeta)
% SHAPE_Q1_HEX  8-node trilinear hexahedral shape functions on [-1,1]^3.
%
%   [N, dNdxi] = shape_Q1_hex(xi, eta, zeta)
%
%   Inputs:
%     xi, eta, zeta  - coordinates in reference domain [-1,1]^3 (scalars)
%
%   Outputs:
%     N      - 1x8 shape function values
%     dNdxi  - 8x3 shape function derivatives [dN/dxi, dN/deta, dN/dzeta]
%
%   Node ordering (same as Q2 corners):
%     1: (-1,-1,-1)   5: (-1,-1,+1)
%     2: (+1,-1,-1)   6: (+1,-1,+1)
%     3: (+1,+1,-1)   7: (+1,+1,+1)
%     4: (-1,+1,-1)   8: (-1,+1,+1)

% Corner coordinates
xi_n   = [-1  1  1 -1 -1  1  1 -1]';
eta_n  = [-1 -1  1  1 -1 -1  1  1]';
zeta_n = [-1 -1 -1 -1  1  1  1  1]';

% Shape functions: N_i = (1/8)(1 + xi_i*xi)(1 + eta_i*eta)(1 + zeta_i*zeta)
N = ((1/8) * (1 + xi_n*xi) .* (1 + eta_n*eta) .* (1 + zeta_n*zeta))';  % Return as 1x8 row vector

if nargout > 1
    dNdxi = zeros(8, 3);
    dNdxi(:,1) = (1/8) * xi_n   .* (1 + eta_n*eta) .* (1 + zeta_n*zeta);
    dNdxi(:,2) = (1/8) * (1 + xi_n*xi) .* eta_n    .* (1 + zeta_n*zeta);
    dNdxi(:,3) = (1/8) * (1 + xi_n*xi) .* (1 + eta_n*eta) .* zeta_n;
end

end
