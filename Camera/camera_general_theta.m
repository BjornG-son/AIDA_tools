function theta = camera_general_theta(rho,alpha)
% CAMERA_GENERAL_THETA - inverse radial projection of the general camera model
%   Gives the angle THETA to the optical axis for a normalised image
%   distance RHO from the projection of the optical axis, inverting:
%
%          / tan(alpha*theta)/alpha   for alpha > 0
%    rho = | theta                    for alpha = 0
%          \ sin(alpha*theta)/alpha   for alpha < 0
%
%   For alpha < 0 image distances with |alpha*rho| > 1 are outside
%   the image circle and give NaN.
%
% Calling:
%   theta = camera_general_theta(rho,alpha)
% Input:
%   rho   - normalised image distance(s), rho >= 0
%   alpha - scalar shape parameter of the projection
% Output:
%   theta - angle to the optical axis (radians), same size as rho
%
% See also CAMERA_GENERAL_R, CAMERA_MODEL, CAMERA_INVMODEL

%   Copyright © 2026 Bjorn Gustavsson, <bjorn.gustavsson@uit.no>
%   This is free software, licensed under GNU GPL version 2 or later

alpha_tol = 1e-8; % Same limit as in camera_general_r

if alpha > alpha_tol
  theta = atan(alpha*rho)/alpha;
elseif alpha < -alpha_tol
  x = alpha*rho;
  theta = asin(max(-1,min(1,x)))/alpha;
  theta(abs(x) > 1) = NaN;
else
  theta = rho;
end
