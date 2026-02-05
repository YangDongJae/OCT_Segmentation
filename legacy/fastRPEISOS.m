function [RPE, ISOS, ILM, NFL] = fastRPEISOS(intImg, sigma, thrRPE, thrISOS)
% BOTTOM-UP SEGMENTATION: RPE FIRST, THEN ISOS
% Robust against vascular artifacts using intensity-based detection
%
% intImg: L x W x H intensity volume (z,x,frame)
% sigma : scalar or 3-vector for imgaussfilt3
% thrRPE : intensity percentile for RPE (default 0.7)
% thrISOS: threshold for ISOS positive edge (default 5)
%
% Returns:
%   RPE  : W x H (deepest boundary, choroid-scleral interface)
%   ISOS : W x H (photoreceptor OS/IS junction)
%   ILM  : W x H (dummy - set to 1)
%   NFL  : W x H (dummy - set to 10)

if nargin < 3, thrRPE  = 0.7; end  % Changed to intensity percentile
if nargin < 4, thrISOS = 5; end

[L, W, H] = size(intImg);

% Rayleigh Noise Standard Deviation Factor
rnf = 2/(4-pi);

%% STEP 0: Pre-processing with vertical smoothing (anti-vascular)
% First: Light 3D Gaussian to reduce speckle noise
intImg = imgaussfilt3(intImg, sigma);
normFactor = 64/mean(max(intImg,[],1),'all');
intImg = max((intImg-rnf)*normFactor,0);

% Second: Lateral averaging to suppress vascular walls (5-7 A-scans)
% This blurs out vessel edges but preserves thick RPE band
lateralKernel = ones(1, 7, 1) / 7;  % Average across 7 adjacent A-scans
intImgSmooth = convn(intImg, lateralKernel, 'same');

% Third: Strong vertical (z-axis) smoothing to merge RPE into single thick band
% Vertical kernel: 1D Gaussian along z only
sigmaZ_strong = max(sigma(1) * 2, 3);  % Stronger than initial sigma
vertKernel = fspecial('gaussian', [round(6*sigmaZ_strong), 1], sigmaZ_strong);
intImgCoarse = zeros(size(intImgSmooth), 'like', intImgSmooth);
for f = 1:H
    for x = 1:W
        intImgCoarse(:,x,f) = conv(intImgSmooth(:,x,f), vertKernel, 'same');
    end
end

%% STEP 1: Coarse RPE detection using Ridge Filter + Intensity-weighted peak
% Strategy: RPE is the BRIGHTEST and THICKEST band (not a thin edge)
% Ridge filter emphasizes thick bands over thin vessel walls

% Define search window (lower 60% of image)
zStart = round(L * 0.4);
zEnd   = round(L * 0.9);

%% Apply Ridge Detection Filter (finds "Dark-Bright-Dark" pattern)
% This filter responds strongly to THICK layers (RPE), not thin edges (vessels)
ridgeKernel = [-1; -1; -1; 3; 3; 3; -1; -1; -1];
ridgeKernel = ridgeKernel / sum(abs(ridgeKernel));

ridgeResponse = zeros(L, W, H, 'like', intImgCoarse);
for h = 1:H
    for w = 1:W
        ridgeResponse(:,w,h) = conv(intImgCoarse(:,w,h), ridgeKernel, 'same');
    end
end
ridgeResponse = max(ridgeResponse, 0);  % Keep only positive responses

% Combine ridge response with intensity (weighted sum)
% RPE has BOTH high intensity AND strong ridge response
alpha = 0.6;  % Weight for ridge vs intensity
combinedResponse = alpha * ridgeResponse + (1-alpha) * intImgCoarse;

% Apply search ROI
z = reshape(1:L, [], 1, 1);
searchROI = (z >= zStart) & (z <= zEnd);
combinedResponseROI = combinedResponse .* searchROI;

% Find depth of MAXIMUM combined response in each A-scan
[maxResp, maxIdx] = max(combinedResponseROI, [], 1);
RPE_coarse = squeeze(maxIdx);

% Response filter: Only trust if peak is strong enough
maxRespVec = maxResp(:);
maxRespVec(maxRespVec == 0) = [];
responseThreshold = quantile(maxRespVec, thrRPE);  % e.g., 70th percentile

weakPeaks = (maxResp < responseThreshold);
weakPeaks = squeeze(weakPeaks);

% Fill weak peaks
if any(weakPeaks,'all')
    strongRPE = RPE_coarse(~weakPeaks);
    if ~isempty(strongRPE)
        medianRPE = median(strongRPE);
        RPE_coarse(weakPeaks) = medianRPE;
    end
end

% Smooth the coarse RPE surface (2D median filter)
RPE_coarse = medfilt2(RPE_coarse, [5 5]);

%% STEP 1.5: Fine-tune RPE using ridge response in narrow ROI
% Now we know approximately where RPE is, refine on combined metric
% Search in ±5 pixel window around coarse estimate (STRICT ROI)

searchWindow = 5;
RPE_fine = zeros(W, H, 'like', RPE_coarse);

% Compute ridge response on ORIGINAL (less smoothed) image for fine detail
ridgeResponseFine = zeros(L, W, H, 'like', intImg);
for h = 1:H
    for w = 1:W
        ridgeResponseFine(:,w,h) = conv(intImg(:,w,h), ridgeKernel, 'same');
    end
end
ridgeResponseFine = max(ridgeResponseFine, 0);

% Combined metric for fine-tuning
combinedFine = 0.5 * ridgeResponseFine + 0.5 * intImg;

for f = 1:H
    for x = 1:W
        zCoarse = round(RPE_coarse(x, f));
        zMin = max(2, zCoarse - searchWindow);
        zMax = min(L-1, zCoarse + searchWindow);
        
        % Extract local neighborhood from combined metric
        localResponse = combinedFine(zMin:zMax, x, f);
        
        % Find local maximum
        [~, localMaxIdx] = max(localResponse);
        RPE_fine(x, f) = zMin + localMaxIdx - 1;
    end
end

% Final RPE with sub-pixel refinement using gradient
zgrad_neg = -diff(intImg, 1, 1);
RPE = subpixelEdgeCrossing(RPE_fine, zgrad_neg, 0.5, 'down');

% Fill any remaining missing values
badRPE = ~isfinite(RPE) | (RPE < zStart) | (RPE > zEnd);
if any(badRPE,'all')
    RPE = fillMissingSmooth(RPE, badRPE, mean(RPE(~badRPE),'all'));
end

% Clamp to valid range
RPE = max(zStart, min(zEnd, RPE));

%% STEP 2: Segment ISOS (above RPE) using gradient on original image
% ISOS is the FIRST strong POSITIVE edge ABOVE RPE
% Search window: [RPE - 35*sigma(1), RPE - 5*sigma(1)]

zStart_ISOS = max(2, floor(RPE - 35*sigma(1)));     % Start well above RPE
zEnd_ISOS   = max(2, floor(RPE - 5*sigma(1)));      % End just above RPE

z = reshape(1:L, [], 1, 1);  % Redefine for clarity
searchISOS = (z >= reshape(zStart_ISOS,1,W,H)) & ...
             (z <= reshape(zEnd_ISOS,1,W,H));        % L x W x H

% Compute positive gradient on ORIGINAL image (not over-smoothed)
zgrad_pos = diff(intImg,1,1) .* intImg(1:L-1,:,:);   % (L-1) x W x H

% Find the LAST (deepest) positive edge above threshold
% This is more robust than "first" when there are vessels above ISOS
maskISOS = (zgrad_pos > thrISOS) & searchISOS(1:L-1,:,:);
z_grad = repmat(reshape(1:(L-1), [],1,1), [1 W H]);
z_grad(~maskISOS) = -Inf;  % Use -Inf to find MAX (last/deepest occurrence)
ISOS = squeeze(max(z_grad,[],1));  % W x H

% Add sub-pixel refinement
ISOS = subpixelEdgeCrossing(ISOS, zgrad_pos, thrISOS, 'up') + sigma(1);

% Fill any missing ISOS values
badISOS = ~isfinite(ISOS) | (ISOS < 1);
if any(badISOS,'all')
    validRPE = RPE(~badRPE);
    if ~isempty(validRPE)
        defaultISOS = mean(validRPE) - 20*sigma(1);
    else
        defaultISOS = L/2;
    end
    ISOS = fillMissingSmooth(ISOS, badISOS, defaultISOS);
end

% Ensure ISOS is above RPE with reasonable separation
ISOS = max(2, min(ISOS, RPE - 3*sigma(1)));

%% STEP 3: Dummy ILM and NFL (not used for now)
% Set to reasonable defaults that won't break downstream code
ILM = ones(W, H) * 5;                    % Top surface dummy
NFL = ones(W, H) * (10 + 2*sigma(1));    % Just below ILM dummy

end

%% Helper Functions
function Zout = fillMissingSmooth(Zin, miss, defaultVal)
% Simple, robust fill for 2D maps using scattered natural + linear extrapolation
% Zin: W x H
    Z = Zin;
    Z(isinf(Z)) = NaN;
    [W, H] = size(Z);
    [X, Y] = ndgrid(1:W, 1:H);

    known = ~miss & ~isnan(Z);
    if ~any(known,'all')
        Zout = ones(W,H,'like',Z) * defaultVal; 
        return;
    end

    xv = double(X(known));  yv = double(Y(known));  zv = double(Z(known));
    F = scatteredInterpolant(xv, yv, zv, 'natural', 'linear');
    Z(miss) = F(double(X(miss)), double(Y(miss)));
    Zout = Z;
end
