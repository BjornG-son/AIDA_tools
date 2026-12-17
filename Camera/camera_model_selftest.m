function ok = camera_model_selftest
% CAMERA_MODEL_SELFTEST - consistency tests of the camera models
%   Checks that:
%   1, CAMERA_MODEL and CAMERA_INVMODEL are inverses for the general
%      model 12 over a range of alpha, for a rotated camera,
%   2, the legacy models 1, 2, 4 and 5 give the same image
%      positions as their textbook projection formulas,
%   3, the general model is continuous through alpha = 0,
%   4, directions outside the projection give NaN,
%   5, DOHMEGA2 for model 12 agrees with the legacy formulas,
%   6, legacy model 3 is approximated well by the general model,
%   7, the Starcal fit cost functions AUTOMAT2 and AUTOMAT4 put no
%      penalty on optpar(8) for models 11 and 12 (if on the path).
%
% Calling:
%   ok = camera_model_selftest
% Output:
%   ok - true if all tests passed
%
% See also CAMERA_MODEL, CAMERA_INVMODEL, CAMERA_OPTMOD_LEGACY2GENERAL

%   Copyright © 2026 Bjorn Gustavsson, <bjorn.gustavsson@uit.no>
%   This is free software, licensed under GNU GPL version 2 or later

global s_prefs % used by AUTOMAT4 in test 7
ok = true;
imsiz = [512 640];
rot = [12 -7 25];
[e1,e2,e3] = camera_base(rot(1),rot(2),rot(3));
e1 = e1(:)'; e2 = e2(:)'; e3 = e3(:)';

% Directions within 60 degrees of the optical axis
[th0,ph0] = meshgrid(linspace(0,60,31)*pi/180,linspace(-pi,pi,37));
los = sin(th0(:)).*cos(ph0(:))*e1 + sin(th0(:)).*sin(ph0(:))*e2 + cos(th0(:))*e3;
ze = atan2(sqrt(los(:,1).^2 + los(:,2).^2),los(:,3)); % acos loses precision near 0
az = atan2(los(:,1),los(:,2));
% Angles to/around the optical axis, as defined by camera_invmodel:
% theta from e3 and phi = atan2(los*e1',los*e2')
th_ref = th0(:);
ph_ref = atan2(cos(ph0(:)),sin(ph0(:)));

% 1, round trip for the general model
for alpha = [1 0.5 1e-9 0 -1e-9 -0.5 -0.8]
  optpar = [0.4 -0.45 rot 0.01 -0.02 alpha];
  [u,v] = camera_model(az,ze,e1,e2,e3,optpar,12,imsiz);
  [ph,th] = camera_invmodel(u,v,optpar,12,imsiz);
  dth = max(abs(th-th_ref));
  dph = max(abs(angle(exp(1i*(ph-ph_ref))).*sin(th_ref)));
  ok = check(ok,dth < 1e-10 && dph < 1e-10,...
             sprintf('round trip, alpha = %g: max dtheta %.1e, dphi %.1e',alpha,dth,dph));
end

% 2, legacy models against their projection formulas
a = 0.7;
f = [0.4 -0.45];
legacy = {1, @(th) tan(th);
          2, @(th) sin(a*th);
          4, @(th) th;
          5, @(th) tan(a*th)};
for i1 = 1:size(legacy,1)
  optmod = legacy{i1,1};
  optpar = [f rot 0.01 -0.02 a];
  if optmod == 4
    optpar(8) = 1;
  end
  [u,v] = camera_model(az,ze,e1,e2,e3,optpar,optmod,imsiz);
  rho = legacy{i1,2}(th_ref);
  u_ref = (f(1)*rho.*sin(ph_ref) + 0.5 + 0.01)*imsiz(2);
  v_ref = (f(2)*rho.*cos(ph_ref) + 0.5 - 0.02)*imsiz(1);
  du = max(abs([u-u_ref;v-v_ref]));
  ok = check(ok,du < 1e-8,sprintf('legacy model %d: max deviation %.1e pixels',optmod,du));
  [~,th] = camera_invmodel(u,v,optpar,optmod,imsiz);
  dth = max(abs(th-th_ref));
  ok = check(ok,dth < 1e-10,sprintf('legacy model %d inverse: max dtheta %.1e',optmod,dth));
end

% 3, continuity through alpha = 0
th = linspace(0,1.2,100);
dg = max(abs(camera_general_r(th,1e-7) - th)) + max(abs(camera_general_r(th,-1e-7) - th));
ok = check(ok,dg < 1e-12,sprintf('continuity at alpha = 0: %.1e',dg));

% 4, outside the projection
r = camera_general_r([0.4 1.6]*pi/2,1);
t = camera_general_theta(2,-1);
ok = check(ok,isfinite(r(1)) && isnan(r(2)) && isnan(t),'NaN outside the projection');
[u,v] = camera_model(pi/3,pi/2+0.3,[1 0 0],[0 1 0],[0 0 1],[0.4 0.4 0 0 0 0 0 1],12,imsiz);
ok = check(ok,isnan(u) && isnan(v),'NaN behind a pin-hole camera');

% 5, pixel solid angle, including the limit at theta = 0
th = [0 1e-14 linspace(0.01,1.2,50)];
for i1 = [1 2 4 5]
  optpar = [f rot 0 0 a];
  if i1 == 4, optpar(8) = 1; end
  if i1 == 1, optpar(8) = 1; end
  dO_legacy = dohmega2(th,optpar,i1,optpar(8));
  optpar12 = camera_optmod_legacy2general(optpar,i1);
  dO_12 = dohmega2(th,optpar12,12,optpar12(8));
  d = max(abs(dO_12./dO_legacy - 1));
  ok = check(ok,d < 1e-10,sprintf('dohmega2 model 12 vs legacy %d: %.1e',i1,d));
end

% 6, approximation of model 3, f = 0.6 is a ~80 degree wide field
% of view. The approximation is not exact (a few pixels out at the
% image corners for intermediate a), so a re-fit is recommended
% after converting; here only check that it is sane.
for a3 = [0 0.3 0.6 1]
  [optpar12,optmod,exact,maxdev] = camera_optmod_legacy2general([0.6 0.6 rot 0 0 a3],3,true);
  ok = check(ok,optmod == 12 && ~exact && maxdev*max(imsiz) < 5,...
             sprintf('model 3, a = %g -> alpha = %.3f, max deviation %.2g pixels',...
                     a3,optpar12(8),maxdev*max(imsiz)));
end

% 7, the star-fit cost functions (Starcal) put no penalty on
% optpar(8) for the general model 12 and the ASK model 11: the cost
% must equal the plain residual norm.
if exist('automat2','file') && exist('automat4','file')
  s_prefs.hu_nm_ln = 5;
  sel = 1:37:numel(az);
  for optmod = [12 11]
    optpar = [0.4 -0.45 rot 0.01 -0.02 -0.3];
    if optmod == 11
      optpar(8) = 30;
    end
    [u,v] = camera_model(az(sel),ze(sel),e1,e2,e3,optpar,optmod,imsiz);
    ids = [az(sel) ze(sel) u+1 v-2]; % residual of sqrt(5) per star
    c2 = automat2(optpar,ids,optmod,optpar,zeros(size(optpar)),imsiz);
    c4 = automat4(optpar,ids,optmod,optpar,zeros(size(optpar)),imsiz);
    n = numel(sel);
    c2_ref = sqrt(5*n);
    c4_ref = sqrt(n*25*tanh(sqrt(5)/5)^2);
    d = max(abs([c2-c2_ref,c4-c4_ref]));
    ok = check(ok,all(isfinite(u)) && d < 1e-9,...
               sprintf('no optpar(8) penalty in automat2/automat4, model %d: %.1e',optmod,d));
  end
else
  fprintf('  skip: automat2/automat4 (Starcal) not on the path\n')
end

if ok
  disp('camera_model_selftest: all tests passed')
else
  disp('camera_model_selftest: FAILED')
end


function ok = check(ok,passed,msg)
if passed
  fprintf('  pass: %s\n',msg)
else
  fprintf('  FAIL: %s\n',msg)
  ok = false;
end
