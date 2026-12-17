function rho = camera_general_r(theta,alpha)
% CAMERA_GENERAL_R - radial projection function of the general camera model
%   Gives the normalised image distance RHO from the projection of
%   the optical axis for a line-of-sight at angle THETA to the
%   optical axis:
%
%          / tan(alpha*theta)/alpha   for alpha > 0
%    rho = | theta                    for alpha = 0
%          \ sin(alpha*theta)/alpha   for alpha < 0
%
%   alpha = 1 is the pin-hole camera, 1/2 stereographic, 0
%   equidistant, -1/2 equisolid-angle and -1 orthographic
%   projection. The image position is then
%   [u,v] = [f_u*rho*cos(phi), f_v*rho*sin(phi)] + [u0,v0].
%   Directions outside the range where the projection is
%   single-valued (alpha*theta >= pi/2 for alpha > 0,
%   |alpha*theta| > pi/2 for alpha < 0) give NaN.
%
% Calling:
%   rho = camera_general_r(theta,alpha)
% Input:
%   theta - angle(s) to the optical axis (radians), theta >= 0
%   alpha - scalar shape parameter of the projection
% Output:
%   rho   - normalised image distance, same size as theta
%
% See also CAMERA_GENERAL_THETA, CAMERA_MODEL, CAMERA_INVMODEL

%   Copyright © 2026 Bjorn Gustavsson, <bjorn.gustavsson@uit.no>
%   This is free software, licensed under GNU GPL version 2 or later

alpha_tol = 1e-8; % below this |alpha| the projection is theta to
                  % within alpha^2*theta^3/3 < 1e-16

if alpha > alpha_tol
  rho = tan(alpha*theta)/alpha;
  rho(alpha*theta >= pi/2) = NaN;
elseif alpha < -alpha_tol
  rho = sin(alpha*theta)/alpha;
  rho(abs(alpha*theta) > pi/2) = NaN;
else
  rho = theta;
end
