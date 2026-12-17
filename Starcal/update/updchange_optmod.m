function SkMp = updchange_optmod(SkMp,OptF_struct)
% UPDCHANGE_OPTMOD - callback for changing the camera model in the drop-down
%   Called when the camera model is changed in the "Projection par"
%   window for setting optical parameters and starting the search
%   for optical parameters. The selectable models are given by
%   STARCAL_OPTMOD_LIST.
%
%   When the general model (12) is selected and the current optical
%   parameters belong to one of the legacy parametric models (1-5)
%   they are converted to the general model, exactly for models 1,
%   2, 4 and 5 and approximately (least-squares) for model 3. For
%   the general model the radial projection function has unit slope
%   at the optical axis for every alpha, so the focal widths need no
%   rescaling when only alpha is changed. For the non-parametric and
%   ASK models the parameters are not changed here.
%
% Calling:
%   SkMp = updchange_optmod(SkMp,OptF_struct)

%   Copyright © 2011 Bjorn Gustavsson, <bjorn.gustavsson@irf.se>
%   This is free software, licensed under GNU GPL version 2 or later


[~,optmod_list] = starcal_optmod_list;
optmod_new = optmod_list(get(OptF_struct.ui7(8),'Value'));

if optmod_new ~= 12 || ~isfield(SkMp,'optpar') || ~isnumeric(SkMp.optpar)
  return
end

[optpar,optmod,~,maxdev] = camera_optmod_legacy2general(SkMp.optpar,SkMp.optmod,true);
if optmod ~= 12
  % Not a parametric model that can be converted, leave the
  % parameters in the GUI as they are
  return
end
if maxdev > 0
  fprintf('Converted camera model %d to the general model, alpha = %g, max deviation %.2f pixels\n',...
          SkMp.optmod,optpar(8),maxdev*max(size(SkMp.img)))
end

SkMp.current_optmod = optmod;
SkMp.optmod = optmod;
SkMp.optpar = optpar;

set(OptF_struct.ui7(4),'String',num2str(optpar(1)));
set(OptF_struct.ui7(5),'String',num2str(optpar(2)));
set(OptF_struct.ui7(12),'String',num2str(optpar(8)));
