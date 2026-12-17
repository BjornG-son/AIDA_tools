function [optpar,optmod,exact,maxdev] = camera_optmod_legacy2general(optpar,optmod,allow_approx)
% CAMERA_OPTMOD_LEGACY2GENERAL - convert legacy camera models to the general model 12
%   The legacy radial camera models 1, 2, 4 and 5 are all special
%   cases of the general camera model (OPTMOD = 12), where the
%   normalised image distance from the projection of the optical
%   axis is:
%
%    ((u-u0)/f_u)^2 + ((v-v0)/f_v)^2)^(1/2) = g_alpha(theta)
%
%   with g_alpha(theta) = tan(alpha*theta)/alpha for alpha > 0,
%   theta for alpha == 0 and sin(alpha*theta)/alpha for alpha < 0,
%   and alpha stored in OPTPAR(8). The conversions are exact:
%
%    1 - f*tan(theta)        -> alpha = 1,  f unchanged
%    2 - f*sin(a*theta)      -> alpha = -a, f -> f*a
%    4 - f*theta^a, a == 1   -> alpha = 0,  f unchanged
%    5 - f*tan(a*theta)      -> alpha = a,  f -> f*a
%
%   Model 4 with a ~= 1 cannot be represented and is returned
%   unchanged. Model 3, f*(a*theta + (1-a)*tan(theta)), is only
%   converted when ALLOW_APPROX is true; then alpha and the focal
%   widths are least-squares fitted to the model-3 projection over
%   the image, and MAXDEV gives the largest deviation in units of
%   the image size (multiply with the image size for pixels). All
%   other models (non-parametric, ASK, ...) are returned unchanged.
%   The rotation angles and the optical-axis displacements are
%   never changed. If OPTPAR(9) holds the model number it is
%   updated as well.
%
% Calling:
%   [optpar,optmod,exact,maxdev] = camera_optmod_legacy2general(optpar,optmod,allow_approx)
% Input:
%   optpar       - optical parameters, array (structs are returned unchanged)
%   optmod       - camera model number
%   allow_approx - optional, true to also convert model 3
%                  approximately, default false
% Output:
%   optpar - optical parameters for the general model
%   optmod - 12 if converted, otherwise the input OPTMOD
%   exact  - true if the conversion was exact (or not needed)
%   maxdev - largest deviation between the original and converted
%            projection in units of the image size (0 when exact)
%
% See also CAMERA_MODEL, CAMERA_INVMODEL, CAMERA_GENERAL_R

%   Copyright © 2026 Bjorn Gustavsson, <bjorn.gustavsson@uit.no>
%   This is free software, licensed under GNU GPL version 2 or later

if nargin < 3 || isempty(allow_approx)
  allow_approx = false;
end

exact = true;
maxdev = 0;

if ~isnumeric(optpar) || isempty(optmod) || ~any(optmod == [1 2 3 4 5])
  return
end

if numel(optpar) < 8
  optpar(end+1:8) = 0;
end
a = optpar(8);

switch optmod
 case 1
  optpar(8) = 1;
 case 2
  optpar(1:2) = optpar(1:2)*a;
  optpar(8) = -a;
 case 4
  if a ~= 1
    exact = false;
    return
  end
  optpar(8) = 0;
 case 5
  optpar(1:2) = optpar(1:2)*a;
  optpar(8) = a;
 case 3
  if ~allow_approx
    exact = false;
    return
  end
  [alpha,scale,maxdev] = fit_model3(optpar(1:2),a);
  optpar(1:2) = optpar(1:2)*scale;
  optpar(8) = alpha;
  exact = false;
end

optmod = 12;
if numel(optpar) >= 9
  optpar(9) = optmod;
end


function [alpha,scale,maxdev] = fit_model3(f,a)
% Least-squares fit of scale*g_alpha(theta) to the model-3
% projection a*theta + (1-a)*tan(theta) for the angles that are
% inside the image: out to the corners, where the normalised image
% distance is about 0.71/min(|f|).
rho3 = @(th) a*th + (1-a)*tan(th);
th = linspace(0,85*pi/180,2000);
rho_corner = sqrt(2)/2/min(abs(f));
th = th(rho3(th) <= rho_corner);
if numel(th) < 10
  th = linspace(0,max(th(end),1e-3),200);
end
r3 = rho3(th);

cost = @(p) sum((p(2)*camera_general_r(th,p(1)) - r3).^2);
p = fminsearch(@(p) nan2big(cost(p)),[1-a,1],optimset('TolX',1e-10,'TolFun',1e-14,'MaxFunEvals',4000));
alpha = p(1);
scale = p(2);
maxdev = max(abs(scale*camera_general_r(th,alpha) - r3))*max(abs(f));


function c = nan2big(c)
if ~isfinite(c)
  c = realmax/1e3;
end
