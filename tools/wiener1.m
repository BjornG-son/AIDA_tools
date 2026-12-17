function [f,noiseout] = wiener1(varargin)
%WIENER1 Perform 1-D adaptive noise-removal filtering.
%   WIENER1 lowpass filters an intensity array that has been
%   degraded by a slowly varying power additive noise. WIENER1 uses
%   a element-wise adaptive Wiener method based on statistics
%   estimated from a local neighborhood of each element.
%
%   J = WIENER1(I,N) filters the array I using
%   pixel-wise adaptive Wiener filtering, using neighborhoods of
%   length N to estimate the local mean and standard deviation. If
%   you omit the N argument, N default to 5. The additive noise
%   (Gaussian white noise) power is assumed to be NOISE.
%
%   [J,NOISE] = WIENER2(I,[M N]) also estimates the additive
%   noise power before doing the filtering. WIENER2 returns this
%   estimate as NOISE.
%
%   Class Support
%   -------------
%   The input image I can be of class uint8 or double. The output
%   image J is of the same class as I.
%
%   Example
%   -------
%       I = imread('saturn.tif');
%       J = imnoise(I,'gaussian',0,0.005);
%       K = wiener2(J,[5 5]);
%       imshow(J), figure, imshow(K)
%
%   See also FILTER2, MEDFILT2.

%   The following syntax is grandfathered:
%
%   J = WIENER1(I,M,MBLOCK,NOISE) or [J,NOISE] =
%   WIENER2(I,M,MBLOCK NBLOCK) processes the intensity
%   image I as above but in blocks of size MBLOCK-by-NBLOCK.  Use
%   J = WIENER2(I,M,SIZE(I),NOISE) to process the matrix all
%   at once. 

%   Clay M. Thompson 2-17-93
%   Revised Steven L. Eddins, November 1996
%   Copyright (c) 1993-97 by The MathWorks, Inc.
%   $Revision: 5.8 $  $Date: 1997/03/11 17:46:43 $

% Uses algorithm developed by Lee (1980).
% Reference: "Two-Dimensional Signal and Image Processing" by 
% Jae S. Lim, pp.536-540.

[g, nhood, block, noise, msg] = ParseInputs(varargin{:});
if (~isempty(msg))
  error(msg);
end

if isa(g, 'uint8')
  u8out = 1;
  if (islogical(g))
    % It doesn't make much sense to pass a binary image
    % in to this function, but just in case.
    logicalOut = 1;
    g = double(g);
  else
    logicalOut = 0;  
    g = double(g)/255;    
  end
else
  u8out = 0;
end

% Estimate the local mean of f.
localMean = conv2(g,ones([1 nhood])/nhood,'same');
% Estimate of the local variance of f.
localVar = conv2(g.^2,ones([1 nhood])/nhood,'same') - localMean.^2;

% Estimate the noise power if necessary.
if (isempty(noise))
  noise = mean2(localVar);
  noiseout = localVar;
end
noiseout = localVar;

% Compute result
% f = localMean + (max(0, localVar - noise) ./ ...
%           max(localVar, noise)) .* (g - localMean);
%
% Computation is split up to minimize use of memory
% for temp arrays.
f = g - localMean;
g = localVar - noise; 
g = max(g, 0);
localVar = max(localVar, noise);
f = f ./ localVar;
f = f .* g;
f = f + localMean;

if u8out==1,
  if (logicalOut)
    f = uint8(f);
  else
    f = uint8(round(f*255));
  end
end

%%%
%%% Subfunction ParseInputs
%%%
function [g, nhood, block, noise, msg] = ParseInputs(varargin)

g = [];
nhood = [5];
block = [];
noise = [];
msg = '';

switch nargin
case 0
    msg = 'Too few input arguments';
    return;
    
case 1
    % wiener2(I)
    
    g = varargin{1};
    
case 2
    g = varargin{1};
    switch prod(size(varargin{2}))
    case 1
        % wiener1(I,noise)
        
        nhood = varargin{2};
        
    case 2
        % wiener1(I,[n])

        nhood = varargin{2};
        
    otherwise
        msg = 'Invalid input syntax';
        return;
    end
    
case 3
    g = varargin{1};
    if (prod(size(varargin{3})) == 2)
        % wiener2(I,[m n],[mblock nblock])  GRANDFATHERED
        nhood = varargin{2};
        block = varargin{3};
        
    else
        % wiener2(I,[m n],noise)
        nhood = varargin{2};
        noise = varargin{3};
    end
    
case 4
    % wiener2(I,[m n],[mblock nblock],noise)  GRANDFATHERED
    g = varargin{1};
    nhood = varargin{2};
    block = varargin{3};
    noise = varargin{4};
    
otherwise
    msg = 'Too many input arguments';
    return;
end

if (isempty(block))
    block = bestblk(size(g));
end
