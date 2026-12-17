function [dohm] = dohmega2( theta , optpar, omode, alpha )
% DOHMEGA2 - calculate the solid angle spanned by a pixel.
%          
% Calling:
% [dohm] = dohmega2( theta , f, omode, alpha )
% 
% INPUT:
%  THETA is the polar angle relative to the optical axis,
%  OPTPAR is the optical parameter,
%  OMODE  is the optical transfer function number and 
%  ALFA is an additional parameter. 
% 
%          See also DOHMEGA and  DOHMEGA2


%   Copyright � 19970907 Bjorn Gustavsson, <bjorn.gustavsson@irf.se>
%   This is free software, licensed under GNU GPL version 2 or later

narginchk(4,4)
fu = optpar(1);
fv = optpar(2);
alpha = optpar(8);
% £££ f = optpar(1);
% £££ du = optpar(6);
% £££ dv = optpar(7);

if ( omode == 1 )
  
  dohm = (cos(theta).^3/fu/fv);
  
elseif ( omode == 2 )
  % u^2+v^2 = f*sin(theta/2)
  %dohm = (4/f/f)*ones(size(theta));
  % replaced with u^2+v^2 = f*sin(theta*alpha)
  dohm = (1/alpha/fu/fv)*sin(theta)./cos(alpha*theta)./sin(alpha*theta);
  % limit theta -> 0: sin(theta)/(sin(a*theta)*a*cos(a*theta)) -> 1/a^2
  dohm(theta(:)<1e-13) = (1/fu/fv/alpha^2);
  
elseif ( omode == 3 )
  
  %a = cos(theta);
  %b = theta;
  
  dohm = sin(theta)./(-1+alpha*tan(theta).^2-tan(theta).^2)./(-tan(theta)*alpha+ alpha*theta+tan(theta))/fu/fv;
  dohm(theta(:) < 1e-13) = (1/fu/fv);
  
elseif ( omode == 4 )
  % r = f*theta^alpha
  dohm = sin(theta)./theta.^(2*alpha-1)/alpha/fu/fv;
  dohm(theta(:) < 1e-13) = (1/fu/fv);
elseif ( omode == 5 )
  % u^2+v^2 = f*tan( alpha*theta/2 )
  dohm = (1/alpha/fu/fv)*sin(theta).*cos(alpha*theta).^3./sin(alpha*theta);
  dohm(theta(:)<1e-13) = (1/fu/fv/alpha.^2);

elseif ( omode == 12 )
  % General model: rho = g(theta), with g = tan(alpha*theta)/alpha,
  % theta or sin(alpha*theta)/alpha for alpha >, == or < 0.
  % dOmega = sin(theta)/( fu*fv*g(theta)*g'(theta) )
  g = camera_general_r(theta,alpha);
  if alpha > 1e-8
    dg = sec(alpha*theta).^2;
  elseif alpha < -1e-8
    dg = cos(alpha*theta);
  else
    dg = ones(size(theta));
  end
  dohm = sin(theta)./(g.*dg)/fu/fv;
  dohm(theta(:)<1e-13) = (1/fu/fv);

end
dohm = abs(dohm);
