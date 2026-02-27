function params = physical_params()
% PHYSICAL_PARAMS  Return struct of physical and simulation parameters
%   for 3D blood flow-vessel wall FSI solver.

    % Blood (fluid)
    params.rho_f = 1060;       % kg/m^3, blood density
    params.mu    = 0.0035;     % Pa*s, dynamic viscosity

    % Vessel wall (structure)
    params.rho_s = 1100;       % kg/m^3
    params.E     = 3e5;        % Pa, Young's modulus (0.3 MPa)
    params.nu    = 0.45;       % Poisson's ratio

    % Geometry (meters)
    params.R_inner = 1e-3;     % 1 mm
    params.R_outer = 1.2e-3;   % 1.2 mm
    params.L       = 20e-3;    % 20 mm

    % Inlet
    params.U_max = 0.3;        % m/s

    % Time
    params.dt    = 1e-3;       % s
    params.T     = 0.5;        % s

    % Mesh resolution
    params.Nr_f  = 4;          % radial elements in fluid
    params.Nr_s  = 2;          % radial elements in wall
    params.Ntheta = 8;         % circumferential elements
    params.Nz    = 10;         % axial elements

    % Coupling
    params.omega0   = 0.5;     % Aitken relaxation
    params.tol_fsi  = 1e-6;    % FSI tolerance
    params.max_fsi  = 50;      % max FSI iterations

    % Gauss quadrature
    params.ngauss = 3;         % 3-point per direction
end
