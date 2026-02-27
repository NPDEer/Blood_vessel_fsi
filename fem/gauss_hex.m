function [pts, wts] = gauss_hex(ngp)
% GAUSS_HEX  Gauss-Legendre quadrature for hexahedral element on [-1,1]^3.
%
%   [pts, wts] = gauss_hex(ngp)
%
%   Input:
%     ngp  - number of Gauss points per direction (1, 2, 3, or 4)
%
%   Outputs:
%     pts  - (ngp^3)x3 matrix of integration point coordinates [xi, eta, zeta]
%     wts  - (ngp^3)x1 vector of integration weights

% 1D Gauss-Legendre points and weights on [-1,1]
switch ngp
    case 1
        g = 0;
        w = 2;
    case 2
        g = [-1; 1] / sqrt(3);
        w = [1; 1];
    case 3
        g = [-sqrt(3/5); 0; sqrt(3/5)];
        w = [5/9; 8/9; 5/9];
    case 4
        a = sqrt((3 - 2*sqrt(6/5)) / 7);
        b = sqrt((3 + 2*sqrt(6/5)) / 7);
        w1 = (18 + sqrt(30)) / 36;
        w2 = (18 - sqrt(30)) / 36;
        g = [-b; -a; a; b];
        w = [w2; w1; w1; w2];
    otherwise
        error('gauss_hex: ngp must be 1, 2, 3, or 4 (got %d)', ngp);
end

% Tensor product for 3D
npts = ngp^3;
pts = zeros(npts, 3);
wts = zeros(npts, 1);

idx = 0;
for k = 1:ngp
    for j = 1:ngp
        for i = 1:ngp
            idx = idx + 1;
            pts(idx, :) = [g(i), g(j), g(k)];
            wts(idx)    = w(i) * w(j) * w(k);
        end
    end
end

end
