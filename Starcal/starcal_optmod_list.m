function [labels,optmods,idx] = starcal_optmod_list(optmod)
% STARCAL_OPTMOD_LIST - camera models selectable in the starcal GUI
%   Returns the labels shown in the camera-model drop-down menu of
%   the "Projection par" window and the camera-model number (OPTMOD,
%   as used by CAMERA_MODEL) of each entry, in drop-down order. This
%   is the only place that maps drop-down positions to model
%   numbers.
%
% Calling:
%   [labels,optmods,idx] = starcal_optmod_list(optmod)
% Input:
%   optmod  - optional, a camera-model number
% Output:
%   labels  - cell array with the drop-down labels
%   optmods - array with the corresponding camera-model numbers
%   idx     - drop-down position for OPTMOD. Legacy parametric
%             models (1-5) map to the general model, the
%             non-parametric models (-1, -2, 7, 8) to the
%             non-parametric entry, and unknown models to 1.
%
% See also CAMERA_MODEL, UPDAUTOMAT, RUNOPTICSOPTIMIZATION

%   Copyright © 2026 Bjorn Gustavsson, <bjorn.gustavsson@uit.no>
%   This is free software, licensed under GNU GPL version 2 or later

labels = {'General tan(alpha*theta)/alpha | theta | sin(alpha*theta)/alpha',...
          'non-parametric',...
          'ASK'};
optmods = [12, -2, 11];

idx = 1;
if nargin > 0 && ~isempty(optmod)
  if any(optmod == [-1 -2 7 8])
    idx = find(optmods == -2);
  elseif any(optmods == optmod)
    idx = find(optmods == optmod);
  end
end
