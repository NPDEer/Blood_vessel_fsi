function vel = displacement_to_velocity(d_new, d_old, dt)
% DISPLACEMENT_TO_VELOCITY  Convert displacement difference to velocity.
%   vel = displacement_to_velocity(d_new, d_old, dt)
%
%   Inputs:
%     d_new - displacement at current time (vector or matrix)
%     d_old - displacement at previous time (same size as d_new)
%     dt    - time step size
%
%   Output:
%     vel   - velocity = (d_new - d_old) / dt

    vel = (d_new - d_old) / dt;
end
