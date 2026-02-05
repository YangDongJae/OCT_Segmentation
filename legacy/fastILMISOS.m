function [ILM, NFL, ISOS] = fastILMISOS(intImg, sigma, thrILM, thrNFL, thrISOS)
% FAST, LOOP-FREE (ACROSS A-SCANS) VERSION OF YOUR ILM/NFL/ISOS FINDER
% intImg: L x W x H intensity volume (z,x,frame)
% sigma : scalar or 3-vector for imgaussfilt3
% thrILM, thrNFL, thrISOS: thresholds (defaults similar to your code)

if nargin == 2, thrILM  = 0.1; end
if nargin == 2, thrNFL  = 10; end
if nargin == 2, thrISOS = 10; end

[L, W, H] = size(intImg);

% Rayleigh Noise Standard Deviation Factor
rnf = 2/(4-pi);

%% Denoise
intImg = imgaussfilt3(intImg, sigma);
normFactor = 64/mean(max(intImg,[],1),'all');
intImg = max((intImg-rnf)*normFactor,0);

%% Segment ILM
% First round - just detect first edge over threshold
zgrad1 = diff(intImg,1,1) .* intImg(1:L-1,:,:);
maskILM = (zgrad1 > thrILM);   % L x W x H (logical)

z = repmat(reshape(1:L-1, [], 1, 1), [1 W H]);
z(~maskILM) = Inf;
ILM = squeeze(min(z,[],1));  % Temporary ILM (simple edge detection)

% Use connectivity to select one dominant CC (bwconncomp) and fill holes if desired
CC = bwconncomp(maskILM, 26);                % 6/18/26 as you prefer
if CC.NumObjects
    % linear indices of current first-edge picks (one per column where present)
    [X,Y]   = ndgrid(1:W, 1:H);
    valid   = isfinite(ILM);
    idxPick = sub2ind([L-1, W, H], ILM(valid), X(valid), Y(valid));

    % count how many picks fall inside each component
    mark = false(numel(maskILM),1);
    mark(idxPick) = true;
    hits  = cellfun(@(p) nnz(mark(p)), CC.PixelIdxList);

    % choose the component with most hits; if none hit, fall back to largest
    if any(hits)
        [~, k] = max(hits);
    else
        [~, k] = max(cellfun(@numel, CC.PixelIdxList));
    end

    % keep only that component
    maskILM = false(size(maskILM));
    maskILM(CC.PixelIdxList{k}) = true;
else
    maskILM(:) = false;
end

% Recompute ILM
z = repmat(reshape(1:L-1, [], 1, 1), [1 W H]);
z(~maskILM) = Inf;
ILM = squeeze(min(z,[],1));   % W x H, Inf if none

% Map to voxel-like coord and add sub-pixel refinement
ILM = subpixelEdgeCrossing(ILM, zgrad1, thrILM, 'up') + sigma(1);

% Fill any missing ILM (Inf/NaN) smoothly so the plot never breaks
badILM = ~isfinite(ILM);
if any(badILM,'all')
    ILM = fillMissingSmooth(ILM, badILM);
end

ILM = ILM + 2*sigma(1);

%% NFL Detection (loop-free)
zStart  = max(2, floor(ILM));            % need z-1 available for subpixel
zEnd    = min(L, floor(ILM + 8*sigma(1)));

z = reshape(1:L, [], 1, 1);              % L x 1 x 1
searchNFL = (z >= reshape(zStart,1,W,H)) & ...
            (z <= reshape(zEnd,1,W,H));  % L x W x H

% 1) FIRST z where intensity >= thrNFL within the window
aboveThr   = (intImg >= thrNFL) & searchNFL;           % L x W x H
zMaskA     = z + zeros(size(intImg), 'like', intImg);  % L x W x H
zMaskA(~aboveThr) = Inf;
zFirstAbove = squeeze(min(zMaskA, [], 1));             % W x H (Inf if none)

% 2) AFTER that z, find FIRST z where intensity < thrNFL
afterAbove = (z >= reshape(zFirstAbove+1,1,W,H));   % L x W x H
belowThr   = (intImg < thrNFL) & afterAbove;                     % L x W x H
zMaskB     = z + zeros(size(intImg), 'like', intImg);            % L x W x H
zMaskB(~belowThr) = Inf;
zFirstBelow = squeeze(min(zMaskB, [], 1));                       % W x H (Inf if none)

NFL1 = zFirstBelow;
NFLexists = isfinite(zFirstAbove) & isfinite(zFirstBelow);

% Map to voxel-like coord and add sub-pixel refinement
NFL1 = subpixelEdgeCrossing(NFL1, intImg, thrNFL, 'down');

% Fallback when no valid segment: ILM + sigma(1)
NFL2 = ILM + 2*sigma(1);
NFL1(~NFLexists) = NFL2(~NFLexists);

% Calculate maximum intensity in the NFL
searchMax = (z >= reshape(zFirstAbove,1,W,H)) & ...
            (z <= reshape(zFirstBelow,1,W,H));  % L x W x H
maxInt = squeeze(max(intImg.*searchMax,[],1));

% weighted sum of the two (smooth transition)
weight = min(max((maxInt-thrNFL)/thrNFL,0),1);
NFL = NFL1 .* weight + NFL2 .* (1-weight);

%% Exclude retina-below-NFL for ISOS search
z = repmat(reshape(1:L, [], 1, 1), [1 W H]);
searchMask3 = z > reshape(NFL + 4*sigma(1), 1,W,H); 
intImg3 = intImg .* searchMask3;

%% Normalize per A-scan (avoid divide-by-zero)
maxA = min(max(intImg3,[],1)/60,1); % 1 x W x H
intImg3 = intImg3 ./ max(maxA,eps); % implicit expansion

%% ISOS = first positive edge > thrISOS below NFL + shift
zgrad3 = diff(intImg3,1,1) .* intImg3(1:L-1,:,:);             % (L-1) x W x H
maskISOS = (zgrad3 > thrISOS);

z = repmat(reshape(1:(L-1), [],1,1), [1 W H]);
z(~maskISOS) = Inf;
ISOS = squeeze(min(z,[],1));

ISOS = subpixelEdgeCrossing(ISOS, zgrad3, thrISOS, 'up') + sigma(1);

% Fill any missing ISOS (Inf/NaN) smoothly so the plot never breaks
badISOS = ~isfinite(ISOS);
if any(badISOS,'all')
    ISOS = fillMissingSmooth(ISOS, badISOS);
end

% %% DEBUG PLOT
% for f = 1:H
%     figure(777); clf;
% 
%     subplot(2,2,1)
%     imagesc(intImg(:,:,f)); colormap gray; hold on;
%     plot(ILM(:,f),'r'); plot(NFL(:,f),'y'); plot(ISOS(:,f),'c'); hold off;
%     title('Int')
% 
%     subplot(2,2,2)
%     imagesc(zgrad1(:,:,f), [0 thrILM]); colormap gray; hold on;
%     plot(ILM(:,f),'r'); plot(NFL(:,f),'y'); plot(ISOS(:,f),'c'); hold off;
%     title('ILM gradient')
% 
%     subplot(2,2,3)
%     imagesc(intImg3(:,:,f)); colormap gray; hold on;
%     plot(ILM(:,f),'r'); plot(NFL(:,f),'y'); plot(ISOS(:,f),'c'); hold off;
%     title('ISOS Int')
% 
%     subplot(2,2,4)
%     imagesc(zgrad3(:,:,f), [0 thrISOS]); colormap gray; hold on;
%     plot(ILM(:,f),'r'); plot(NFL(:,f),'y'); plot(ISOS(:,f),'c'); hold off;
%     title('ISOS gradient')
% end

end

%% Helper Functions
function Zout = fillMissingSmooth(Zin, miss)
% Simple, robust fill for 2D maps using scattered natural + linear extrapolation
% Zin: W x H
    Z = Zin;
    Z(isinf(Z)) = NaN;
    [W, H] = size(Z);
    [X, Y] = ndgrid(1:W, 1:H);

    known = ~miss & ~isnan(Z);
    if ~any(known,'all')
        Zout = zeros(W,H,'like',Z); return;
    end

    xv = double(X(known));  yv = double(Y(known));  zv = double(Z(known));
    F = scatteredInterpolant(xv, yv, zv, 'natural', 'linear');   % linear extrapolation
    Z(miss) = F(double(X(miss)), double(Y(miss)));
    Zout = Z;
end