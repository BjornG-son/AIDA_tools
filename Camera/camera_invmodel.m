function [phi,theta] = camera_invmodel(u,v,optpar,optmod,imsiz)
% CAMERA_INVMODEL - line-of-sight azimuthal and polar angles PHI THETA
% relative to the optical axis of the camera.
%
% Calling:
% [phi,theta] = camera_invmodel(u,v,optpar,optmod,imsiz)
%
% Input:
%  [U,V]  - is the position in the image of the pixel.
%  OPTPAR - is a vector caracterising the optical
%           transfer function, or an OPTPAR struct, with fields:
%           sinzecosaz, sinzesinaz, u, v that define the horizontal
%           components of a pixel l-o-s, and the pixel coordinates
%           for the corresponding horizontal l-o-s components,
%           respectively, and optionally a field rot (when used a
%           vector with 3 Tait-Bryant rotaion angles). See
%           CAMERA_MODEL for the meaning of the elements of OPTPAR
%           for the parametric models.
%  OPTMOD - is the optical model/transfer function to use:
%          12 - general model, the image distance from the
%               projection of the optical axis [u0,v0] is:
%               ((u-u0)/f_u)^2 + ((v-v0)/f_v)^2)^(1/2) =
%                 tan(alpha*theta)/alpha  for alpha > 0
%                 theta                   for alpha = 0
%                 sin(alpha*theta)/alpha  for alpha < 0
%          -1 - non-parametric, unrotated from zenith, with look-up
%               tables,
%          -2 - non-parametric, rotated from zenith, with look-up
%               tables (7 and 8 are accepted as aliases of -1 and -2),
%          -3 - non-parametric, scattered look-up points,
%          11 - ASK camera model.
%  Legacy models 1, 2, 4 and 5 are converted to model 12, legacy
%  models 3 and 6 are still supported, see CAMERA_MODEL.
%  IMSIZ  - image size in pixels, [rows, columns].
%
% Output:
%  PHI   - azimuthal angle around the optical axis (radians)
%  THETA - polar angle from the optical axis (radians). Image
%          positions outside the image circle of the projection
%          give NaN.
%
% See also CAMERA_MODEL, CAMERA_GENERAL_THETA

%   Copyright © 19970907 Bjorn Gustavsson, <bjorn.gustavsson@irf.se>
%   This is free software, licensed under GNU GPL version 2 or later

if nargin < 5
  error('camera_invmodel:imsiz',...
        'camera_invmodel needs the image size IMSIZ as fifth input argument')
end
bx = imsiz(2);
by = imsiz(1);

U = u/bx;
V = v/by;

% Legacy models 1, 2, 4 and 5 are special cases of the general model
[optpar,optmod] = camera_optmod_legacy2general(optpar,optmod);

if any( optmod == [-1 -2 7 8] )

  % Non-parametric look-up tables. The normalized image coordinates
  % are constrained to the interval [0-1]
  u_i = linspace(0,1,50);
  v_i = linspace(0,1,50);
  sinzecosaz = interp2(u_i,v_i,optpar.sinzecosaz,U,V);
  sinzesinaz = interp2(u_i,v_i,optpar.sinzesinaz,U,V);
  theta = acos(interp2(u_i,v_i,optpar.cosze,U,V));
  phi = atan2(sinzesinaz,sinzecosaz);

elseif optmod == -3

  % Non-parametric scattered look-up points.
  sinzecosaz = griddata(optpar.u(:),optpar.v(:),...
                        sin(optpar.ze(:)).*cos(optpar.az(:)),...
                        U,V);
  sinzesinaz = griddata(optpar.u(:),optpar.v(:),...
                        sin(optpar.ze(:)).*sin(optpar.az(:)),...
                        U,V);
  theta = acos(griddata(optpar.u(:),optpar.v(:),...
                        cos(optpar.ze(:)),...
                        U,V));
  phi = atan2(sinzesinaz,sinzecosaz);

elseif optmod == 11

  % ASK camera model
  [phi,el] = ASK_camera_invmodel(u,v,optpar);
  theta = pi/2-el;

elseif optmod == 6

  % Optical transfer of the old all sky camera in Kiruna.
  r0 = .25*(bx+by);
  xmp = bx/2;
  ymp = by/2;
  alpha = 180;
  beta = 4.35;
  rnmp = .002;
  a(5) = 89.997;
  a(1) = -74.956;
  a(2) = -21.581;
  a(3) = 34.321;
  a(4) = -27.562;

  xnmp = xmp +rnmp*r0*cos(3*pi/2-alpha*pi/180);
  ynmp = ymp +rnmp*r0*sin(3*pi/2-alpha*pi/180);
  rn = ((u-xnmp).^2+(v-ynmp).^2).^.5/r0;
  rn = min(rn,1);
  h = a(1)*rn+a(2)*rn.^2+a(3)*rn.^3+a(4)*rn.^4+a(5);
  h = max(h,5);
  h = h*pi/180;

  theta = pi/2-h;
  phi = atan2(u-xnmp,v-ynmp)-beta*pi/180;

elseif any( optmod == [3 4 12] )

  f1 = optpar(1);
  f2 = optpar(2);
  du = optpar(6);
  dv = optpar(7);
  alpha = optpar(8);

  % Normalised image coordinates relative to the projection of the
  % optical axis
  x = ( U - .5 - du ) / f1;
  y = ( V - .5 - dv ) / f2;
  r = ( x.^2 + y.^2 ).^.5;
  phi = atan2(x,y);

  switch optmod
   case 12
    % General model: rho = g_alpha(theta)
    theta = camera_general_theta(r,alpha);
   case 3
    % Legacy: rho = alpha*theta + (1-alpha)*tan(theta)
    theta = newrap1(r,alpha,1e-10);
   case 4
    % Legacy: rho = theta^alpha -> theta = rho^(1/alpha)
    theta = r.^(1/alpha);
  end

else

  error('camera_invmodel:unknown',...
        'Trying to use unknown camera model: %g',optmod)

end


function [theta] = m3roftheta(alpha, theta, r )

theta = ( alpha * theta + ( 1 - alpha ) * tan( theta ) - r );


function [dm3] = dm3roftheta( alpha, theta )

dm3 = ( alpha + ( 1 - alpha ) * ( 1 + (tan(theta)).*tan(theta) ) );


function [theta] = newrap1( r, alpha, tol )
% Newton - Raphson solution for optical model 3
% ( r = a*theta + (1-a)*tan(theta) )
% The method converges fast for 0<r<.81 to give errors less than 1e-17 within 5
% itterations. ( B. G. 1996 04 20 )
max_iter = 100;

thetaout = atan(r);
diff = m3roftheta(alpha,thetaout,r);
n_iter = 0;
while ( any(abs(diff(:)) > tol) ) && n_iter < max_iter

  thetaout = thetaout - diff./dm3roftheta(alpha,thetaout);
  diff = m3roftheta(alpha,thetaout,r);
  n_iter = n_iter + 1;

end
if n_iter == max_iter
  warning('camera_invmodel:noconvergence',...
          'Inverting camera model 3 did not converge for all pixels')
  thetaout(abs(diff) > tol) = NaN;
end

theta = thetaout;
