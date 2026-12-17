function [u,w] = camera_model(az,ze,e1,e2,e3,optpar,optmod,imsiz)
% CAMERA_MODEL - determine the image coordinates of light from [az,ze]
% The point source is in the direction described by the azimuth and
% zenith angles AZ, ZE. E1, E2 and E3 are the rotated camera coordinate
% system. OPTPAR is the optical parameters, OPTMOD is the camera
% model, and IMSIZ is the image size.
%
% Calling:
%  [u,w] = camera_model(az,ze,e1,e2,e3,optpar,optmod,imsiz)
%
% Input:
%  az - azimuthal angle (radians) of lines of sight
%  ze - zenith angle (radians) of lines of sight, should have same
%       size as az.
%  e1 - unit vector for horizontal image coordinates
%  e2 - unit vector for vertical image coordinates
%  e3 - unit vector for optical axis of camera
%  OPTPAR - is a vector caracterising the optical
%           transfer function, or an OPTPAR struct, with fields:
%           sinzecosaz, sinzesinaz, u, v that define the horizontal
%           components of a pixel l-o-s, and the pixel coordinates
%           for the corresponding horizontal l-o-s components,
%           respectively, and optionally a field rot (when used a
%           vector with 3 Tait-Bryant rotaion angles)
%  For the parametric models OPTPAR is an array where the elements
%  have the following meaning:
%  OPTPAR(1) is the horizontal focal width f_u (relative to image width)
%  OPTPAR(2) is the vertical focal width f_v (relative to image height)
%  OPTPAR(3:5) are the camera rotation angles (used in CAMERA_BASE)
%  OPTPAR(6) is the horizontal displacement of the optical axis
%  OPTPAR(7) is the vertical displacement of the optical axis
%  OPTPAR(8) is the shape parameter alpha of the projection
%  All lengths are relative to the image size.
%  OPTMOD - is the optical model/transfer function to use:
%          12 - general model, the image distance from the
%               projection of the optical axis [u0,v0] is:
%               ((u-u0)/f_u)^2 + ((v-v0)/f_v)^2)^(1/2) =
%                 tan(alpha*theta)/alpha  for alpha > 0
%                 theta                   for alpha = 0
%                 sin(alpha*theta)/alpha  for alpha < 0
%               alpha = 1 is the pin-hole camera, 1/2 stereographic,
%               0 equidistant fish-eye, -1/2 equisolid-angle and -1
%               orthographic projection.
%          -1 - non-parametric, unrotated from zenith, with look-up
%               tables,
%          -2 - non-parametric, rotated from zenith, with look-up
%               tables (7 and 8 are accepted as aliases of -1 and -2),
%          -3 - non-parametric, scattered look-up points,
%          11 - ASK camera model.
%  Legacy models, kept for old calibrations:
%           1 - f*tan(theta),           converted to 12 with alpha = 1
%           2 - f*sin(a*theta),         converted to 12 with alpha = -a
%           4 - f*theta^a,              converted to 12 with alpha = 0
%                                       when a == 1
%           5 - f*tan(a*theta),         converted to 12 with alpha = a
%           3 - f(a*theta + (1-a)*tan(theta))
%           6 - Kiruna all-sky camera
%           9 - Kosch camera
%  IMSIZ  - image size in pixels, [rows, columns].
%
% See also CAMERA_INVMODEL, CAMERA_GENERAL_R, CAMERA_OPTMOD_LEGACY2GENERAL

%   Copyright © 2001-03-30 Bjorn Gustavsson, <bjorn.gustavsson@irf.se>
%   This is free software, licensed under GNU GPL version 2 or later

if nargin < 8
  error('camera_model:imsiz',...
        'camera_model needs the image size IMSIZ as eighth input argument')
end
bx = imsiz(2);
by = imsiz(1);

% Legacy models 1, 2, 4 and 5 are special cases of the general model
[optpar,optmod] = camera_optmod_legacy2general(optpar,optmod);

if any( optmod == [-1 -2 7 8] )

  % Non-parametric look-up tables of the horizontal components of
  % the line-of-sight in the camera coordinate system. -1 and -2
  % differ only in how the rotations are determined during the
  % calibration.
  [dot_e_e1,dot_e_e2] = los_in_camera(az,ze,e1,e2,e3);
  cosazsinze_i = linspace(-1,1,50); % cos*sin are confined to the
  sinazsinze_i = linspace(-1,1,50); % interval [-1 1]
  u = interp2(sinazsinze_i,cosazsinze_i,optpar.u,dot_e_e1,dot_e_e2);
  w = interp2(sinazsinze_i,cosazsinze_i,optpar.v,dot_e_e1,dot_e_e2);

elseif optmod == -3

  [dot_e_e1,dot_e_e2] = los_in_camera(az,ze,e1,e2,e3);
  u = griddata(sin(optpar.az(:)).*sin(optpar.ze(:)),...
               cos(optpar.az(:)).*sin(optpar.ze(:)),...
               optpar.u(:),...
               dot_e_e1,dot_e_e2);
  w = griddata(sin(optpar.az(:)).*sin(optpar.ze(:)),...
               cos(optpar.az(:)).*sin(optpar.ze(:)),...
               optpar.v(:),...
               dot_e_e1,dot_e_e2);

elseif optmod == 11

  % ASK camera model
  [x,y] = ASK_camera_model(az,pi/2-ze,optpar);
  u = x/bx;
  w = y/by;

elseif optmod == 9

  % Kosch camera, no rotations, image coordinates in pixels
  zep = ( -0.111218 + 1.178282*(ze*180/pi) - ...
          0.017945*(ze*180/pi).^2 + 0.00043*(ze*180/pi).^3 );
  u = (10.174/2*zep.*cos(az) + 369)/bx;
  w = ( 9.569/2*zep.*sin(az) + 250)/by;

else

  f1 = optpar(1);
  f2 = optpar(2);
  dx = optpar(6);
  dy = optpar(7);
  alpha = optpar(8);

  % Projections of the unit vector in direction [az,ze] onto e1, e2, e3
  [sese1,sese2,sese3] = los_in_camera(az,ze,e1,e2,e3);
  % Distance from the optical axis, and the angle to it
  sese1_p_sese2 = ( sese1.^2 + sese2.^2 ).^.5;
  theta = atan2(sese1_p_sese2,sese3);
  % Direction cosines in the image plane, set to 0 on the optical
  % axis to avoid divide-by-zero
  cos_phi = sese1./sese1_p_sese2;
  sin_phi = sese2./sese1_p_sese2;
  cos_phi(sese1_p_sese2 == 0) = 0;
  sin_phi(sese1_p_sese2 == 0) = 0;

  switch optmod
   case 12
    % General model: rho = g_alpha(theta)
    rho = camera_general_r(theta,alpha);

   case 3
    % Legacy: rho = alpha*theta + (1-alpha)*tan(theta)
    rho = alpha*theta + (1-alpha)*tan(theta);
    rho(theta >= pi/2) = NaN;

   case 4
    % Legacy: rho = theta^alpha, (alpha == 1 is converted to model 12)
    rho = theta.^alpha;

   case 6
    % Old Kiruna all-sky camera
    % within +-1 pixel for zenith < 65-70 degrees
    coefs = [1053.5 -1.0125 15.28 -109.4 58.874];
    r_of_th = ( coefs(1)*theta + ...
                coefs(2)*theta.^2 + ...
                coefs(3)*theta.^3 + ...
                coefs(4)*theta.^4 + ...
                coefs(5)*theta.^5 );
    % NOTE: this model has always returned the image coordinates
    % without the final scaling with the image size, kept as it was.
    u = f1*cos_phi.*r_of_th/bx + .5 + dx;
    w = f2*sin_phi.*r_of_th/by + .5 + dy;
    return

   otherwise

    u = nan(size(az));
    w = nan(size(az));
    warning('camera_model:unknown',...
            'Trying to use unknown camera model: %g',optmod)
    return

  end

  % Shift to the projection of the optical axis
  u = f1*rho.*cos_phi + .5 + dx;
  w = f2*rho.*sin_phi + .5 + dy;

end

% From relative to pixel coordinates
u = u*bx;
w = w*by;


function [dot_e_e1,dot_e_e2,dot_e_e3] = los_in_camera(az,ze,e1,e2,e3)
% Projections of the unit line-of-sight vector in direction [az,ze]
% onto the camera unit vectors e1, e2 and e3.
sinze = sin(ze);
es1 = sinze.*sin(az);
es2 = sinze.*cos(az);
es3 = cos(ze);
dot_e_e1 = es1*e1(1) + es2*e1(2) + es3*e1(3);
dot_e_e2 = es1*e2(1) + es2*e2(2) + es3*e2(3);
dot_e_e3 = es1*e3(1) + es2*e3(2) + es3*e3(3);
