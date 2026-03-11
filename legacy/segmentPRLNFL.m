function [ILM, NFL, ISOS, RPE] = segmentPRLNFL(intImg, Info)
% Inputs:
%   intImg: L x W x H (z, x, frame)
%   Info.sigmaZ/X/Y (for fastILMISOS smoothing)
%   Info.depthPerPixel in mm/pixel
%   (Flattening is used to apply an anisotropic 3D Gaussian)

%% 0) Defaults
if ~isfield(Info, 'thrEdge'),        Info.thrEdge          = 5; end   % + edge on avg grad
if ~isfield(Info, 'dBRange'),        Info.dBRange          = 40; end
if ~isfield(Info, 'segmentFigureOn'), Info.segmentFigureOn = false; end
if ~isfield(Info, 'preISOSDebugOn'), Info.preISOSDebugOn = false; end
if ~isfield(Info, 'preISOSDebugMaxFrames'), Info.preISOSDebugMaxFrames = 3; end

% Center-first high-confidence RANSAC expansion (Method M)
if ~isfield(Info, 'mM_centerFirstFit'),     Info.mM_centerFirstFit     = true;      end
if ~isfield(Info, 'mM_centerFracX'),        Info.mM_centerFracX        = 0.45;      end
if ~isfield(Info, 'mM_centerFracY'),        Info.mM_centerFracY        = 0.55;      end
if ~isfield(Info, 'mM_seedMADmult'),        Info.mM_seedMADmult        = 2.5;       end
if ~isfield(Info, 'mM_seedTolScale'),       Info.mM_seedTolScale       = 0.75;      end
if ~isfield(Info, 'mM_expandTolScale'),     Info.mM_expandTolScale     = 1.00;      end
if ~isfield(Info, 'mM_seedMinPoints'),      Info.mM_seedMinPoints      = 80;        end
if ~isfield(Info, 'mM_seedMedfiltKernel'),  Info.mM_seedMedfiltKernel  = [9 9];     end

% ISOS_offset outlier clipping (Method L)
if ~isfield(Info, 'mL_isosOffsetClip'),    Info.mL_isosOffsetClip    = false; end
if ~isfield(Info, 'mL_clipMADmult'),       Info.mL_clipMADmult       = 3;     end  % MAD multiplier for outlier threshold
if ~isfield(Info, 'mL_medfiltKernel'),     Info.mL_medfiltKernel     = [5 5]; end  % medfilt2 kernel for replacement values

%% 1) Initial layers
debugOpts = buildPreISOSDebugOpts(Info);
[ILM, NFL, ISOS_pre, fastDebugInfo] = fastILMISOS(intImg, [Info.sigmaZ Info.sigmaX Info.sigmaY], [], [], [], debugOpts);
[L, W, H] = size(intImg);

%%
% Metric-aware RANSAC surface fit
if ~isfield(Info,'scanSize') || numel(Info.scanSize)~=2
    error('Info.scanSize must be [scanX_mm scanY_mm].');
end

% RANSAC sampling density per mm
samplesPerMM = 100;

% Inlier tolerance of 25 um in RANSAC
[ISOS_fit, ransacDebug] = fitISOS_RANSAC_subsample(ISOS_pre, Info.scanSize, samplesPerMM, ...
    InlierTol = 25e-3/Info.depthPerPixel, ...
    UseCenterFirst = Info.mM_centerFirstFit, ...
    CenterFracX = Info.mM_centerFracX, ...
    CenterFracY = Info.mM_centerFracY, ...
    SeedMADmult = Info.mM_seedMADmult, ...
    SeedTolScale = Info.mM_seedTolScale, ...
    ExpandTolScale = Info.mM_expandTolScale, ...
    SeedMinPoints = Info.mM_seedMinPoints, ...
    SeedMedfiltKernel = Info.mM_seedMedfiltKernel);

%% 2) Build flattened slab around ISOS: [-10 µm, +90 µm]
dzLow_mm  = -0.01;       % -10 µm
dzHigh_mm =  0.09;       % +90 µm
dzLow  = round(dzLow_mm  / Info.depthPerPixel);
dzHigh = round(dzHigh_mm / Info.depthPerPixel);
slabLen = dzHigh - dzLow + 1;

% Choose target index where ISOS should land after shift so that the [dzLow..dzHigh]
% window maps to [1..slabLen] indices:
z0 = 1 - dzLow;                                    % scalar

% Per-(x,y) fractional shift (in samples) to move ISOS to z0
s = z0 - ISOS_fit;                                 % W x H (can be fractional)
s3 = reshape(s, [1 W H]);                          % 1 x W x H for broadcasting

% FFT along z, multiply by per-column phase ramp, IFFT back
X = double(intImg);                                % L x W x H
F = fft(X, [], 1);                                 % along z
k = reshape(0:L-1, [L 1 1]);                       % frequency index
phase = exp(-1i * 2*pi/L * k .* s3);               % L x W x H (broadcasted)
Xshift = ifft(F .* phase, [], 1, 'symmetric');     % L x W x H

% Extract global slab (now constant across columns)
flatSlab = Xshift(1 : slabLen, :, :);

%% 4) Anisotropic 3D Gaussian on the flattened slab
%     Use imgaussfilt3 with sigma = [sigmaZ, 4*sigmaX, 4*sigmaY]
anisSig = [Info.sigmaZ, 4*Info.sigmaX, 4*Info.sigmaY];
flatSlabFilt = imgaussfilt3(flatSlab, anisSig);

%% 5) Re-segment ISOS and segment RPE in the filtered, flattened slab
%     Both use the same helper: select window near an average edge, then per-column
%     peak picking (polarity-specific) with sub-pixel parabolic refinement.
winHalf = max(1, round(2*Info.sigmaZ));            % half-window in gradient index

ISOS_offset = zeros(W, H);                          % offsets in SLAB coordinates
RPE_offset  = zeros(W, H);

for f = 1:H
    V = double(flatSlabFilt(:,:,f));                % slabLen x W

    % ISOS: *first* strong *positive* edge
    ISOS_offset(:,f) = detectClosestPeaksFromEdges(V, +1, Info.thrEdge, winHalf);

    % RPE: *last* strong *negative* edge
    RPE_offset(:,f) = detectClosestPeaksFromEdges(V, -1, Info.thrEdge, winHalf);
end

%% 5b) Method L: ISOS_offset outlier clipping (median + MAD hybrid)
if Info.mL_isosOffsetClip
    medVal = median(ISOS_offset(:), 'omitnan');
    madVal = 1.4826 * median(abs(ISOS_offset(:) - medVal), 'omitnan');
    clipThresh = Info.mL_clipMADmult * madVal;
    outlierMask = abs(ISOS_offset - medVal) > clipThresh;
    % Replace outliers with local median (preserves valid local variation)
    ISOS_offset_med = medfilt2(ISOS_offset, Info.mL_medfiltKernel, 'symmetric');
    nOutliers = sum(outlierMask(:));
    ISOS_offset(outlierMask) = ISOS_offset_med(outlierMask);
    fprintf('  [MethodL] ISOS_offset clip: median=%.2f MAD=%.2f thresh=%.2f outliers=%d (%.1f%%)',...
        medVal, madVal, clipThresh, nOutliers, 100*nOutliers/numel(ISOS_offset));
    fprintf(' -> replaced with medfilt2(%s)\n', mat2str(Info.mL_medfiltKernel));
end

% Map back to original coords and clamp
ISOS = ISOS_fit + dzLow + ISOS_offset;
RPE  = ISOS_fit + dzLow + RPE_offset;

ISOS = max(1, min(L, ISOS));
RPE  = max(1, min(L, RPE));

%% 6) Debug plot
if Info.segmentFigureOn
    fig301 = figure(301);
    if isfield(Info,'figurePos24') && numel(Info.figurePos24) >= 5
        set(fig301,'OuterPosition',Info.figurePos24{5});
    end
    for f = 1:H
        figure(301);
        imagesc(10*log10(intImg(:,:,f)+1), [0 Info.dBRange]); colormap gray; hold on;
        plot(ILM(:,f), 'r', 'LineWidth', 1.2);     % ILM in red
        plot(NFL(:,f), 'g', 'LineWidth', 1.2);     % NFL in green
        plot(ISOS_fit(:,f),'b', 'LineWidth', 1.2); % fitted ISOS in blue
        plot(ISOS(:,f),'y', 'LineWidth', 1.2);     % refined ISOS in yellow
        plot(RPE(:,f), 'c', 'LineWidth', 1.2);     % RPE in cyan

        title(sprintf('Frame %d/%d', f, H));
        hold off; drawnow;
        pause(0.01);
    end
end

if Info.preISOSDebugOn
    savePreISOSDiagnostics(intImg, ILM, NFL, ISOS_pre, ISOS_fit, ISOS, RPE, fastDebugInfo, ransacDebug, Info);
end
end

function debugOpts = buildPreISOSDebugOpts(Info)
debugOpts = struct('enabled', false);

if ~Info.preISOSDebugOn
    return;
end

debugOpts.enabled = true;
debugOpts.maxFrames = Info.preISOSDebugMaxFrames;
debugOpts.noiseFloor = getStructField(Info, 'noiseFloor', 0);
debugOpts.dBRange = getStructField(Info, 'dBRange', 40);
debugOpts.prefix = getStructField(Info, 'segDebugPrefix', '');
debugOpts.datasetId = getStructField(Info, 'datasetId', -1);
debugOpts.vol = getStructField(Info, 'currentVol', -1);
debugOpts.subvol = getStructField(Info, 'currentSubvol', -1);
end

% ------------------------- helpers -----------------------------
function [ISOS_fit, debugInfo] = fitISOS_RANSAC_subsample(ISOS_pre, scansize_mm, samplesPerMM, varargin)
% Metric-aware subsampling + polynomial RANSAC surface fit + full-grid eval
% ISOS_pre   : W x H (z-indices)
% scansize_mm: [scanX_mm, scanY_mm]
% samplesPerMM: target subsample density (e.g., 50)
%
% Name-Value (optional):
%   'PolyOrder' : 2 or 3 (default 3; poly22 or poly33)
%   'MaxIter'   : RANSAC iterations (default 500)
%   'MinSamp'   : minimal subset size (default = nTerms + 4)
%   'InlierTol' : inlier threshold in z-pixels (default auto via MAD of subsample Z)

    p = inputParser;
    addParameter(p,'PolyOrder',3,@(v) ismember(v,[2,3]));
    addParameter(p,'MaxIter',500,@(v) isnumeric(v) && v>0);
    addParameter(p,'MinSamp',[],@(v) isempty(v) || (isnumeric(v) && v>0));
    addParameter(p,'InlierTol',[],@(v) isempty(v) || isnumeric(v));
    addParameter(p,'UseCenterFirst',true,@(v) islogical(v) || isnumeric(v));
    addParameter(p,'CenterFracX',0.45,@(v) isnumeric(v) && v>0 && v<=1);
    addParameter(p,'CenterFracY',0.55,@(v) isnumeric(v) && v>0 && v<=1);
    addParameter(p,'SeedMADmult',2.5,@(v) isnumeric(v) && v>0);
    addParameter(p,'SeedTolScale',0.75,@(v) isnumeric(v) && v>0);
    addParameter(p,'ExpandTolScale',1.0,@(v) isnumeric(v) && v>0);
    addParameter(p,'SeedMinPoints',80,@(v) isnumeric(v) && v>0);
    addParameter(p,'SeedMedfiltKernel',[9 9],@(v) isnumeric(v) && numel(v)==2);
    parse(p,varargin{:});
    ord       = p.Results.PolyOrder;
    maxIter   = p.Results.MaxIter;
    minSamp   = p.Results.MinSamp;
    inlierTol = p.Results.InlierTol;
    useCenterFirst = logical(p.Results.UseCenterFirst);
    centerFracX = p.Results.CenterFracX;
    centerFracY = p.Results.CenterFracY;
    seedMADmult = p.Results.SeedMADmult;
    seedTolScale = p.Results.SeedTolScale;
    expandTolScale = p.Results.ExpandTolScale;
    seedMinPoints = round(p.Results.SeedMinPoints);
    seedMedfiltKernel = max(3, 2*floor(p.Results.SeedMedfiltKernel/2) + 1);

    [W,H] = size(ISOS_pre);
    scanX = scansize_mm(1);  scanY = scansize_mm(2);

    % Full metric grids (for evaluation)
    x_mm_full = linspace(0, scanX, W);
    y_mm_full = linspace(0, scanY, H);

    % Metric-aware subsampling (≈50 samples/mm → floor so 0.75 mm → 37)
    Nx = max(8, floor(scanX * samplesPerMM + eps));
    Ny = max(8, floor(scanY * samplesPerMM + eps));
    ix = unique(round(linspace(1, W, Nx)));
    iy = unique(round(linspace(1, H, Ny)));
    [XI, YI] = ndgrid(ix, iy);

    Xmm = x_mm_full(XI);
    Ymm = y_mm_full(YI);
    Z   = ISOS_pre(sub2ind([W H], XI(:), YI(:)));

    % Loose pre-trim on Z (protect against gross outliers)
    Zmed = median(Z);  Zmad = median(abs(Z - Zmed)) + eps;
    keep = abs(Z - Zmed) <= 6*(1.4826*Zmad);
    Xmm = Xmm(keep);  Ymm = Ymm(keep);  Z = Z(keep);

    sampleXi = XI(keep);
    sampleYi = YI(keep);

    smoothPre = medfilt2(ISOS_pre, seedMedfiltKernel, 'symmetric');
    smoothZ = smoothPre(sub2ind([W H], sampleXi, sampleYi));
    sampleDeviation = abs(Z - smoothZ);

    % Normalize coords to [0,1] for conditioning
    xn = Xmm / max(scanX, eps);
    yn = Ymm / max(scanY, eps);

    % Defaults derived from model size using query mode
    [~, nTerms] = polyfit2d([], [], [], ord);
    if isempty(minSamp),  minSamp  = nTerms + 4; end
    if isempty(inlierTol), inlierTol = max(1.0, 2.5*1.4826*Zmad); end

    centerMask = abs(xn - 0.5) <= centerFracX/2 & abs(yn - 0.5) <= centerFracY/2;
    seedBase = sampleDeviation(centerMask);
    if numel(seedBase) < minSamp
        seedBase = sampleDeviation;
    end
    seedBaseMed = median(seedBase, 'omitnan');
    seedBaseMad = median(abs(seedBase - seedBaseMed), 'omitnan') + eps;
    confidenceTol = max(2.0, seedMADmult * 1.4826 * seedBaseMad);
    highConfMask = sampleDeviation <= confidenceTol;

    seedMask = centerMask & highConfMask;
    minSeedPoints = max(minSamp, seedMinPoints);
    if nnz(seedMask) < minSeedPoints
        seedMask = centerMask;
    end
    if nnz(seedMask) < minSamp
        seedMask = highConfMask;
    end
    if nnz(seedMask) < minSamp
        seedMask = true(size(Z));
    end

    debugInfo = struct();
    debugInfo.sampleXi = sampleXi;
    debugInfo.sampleYi = sampleYi;
    debugInfo.sampleZ = Z;
    debugInfo.sampleDeviation = sampleDeviation;
    debugInfo.highConfMask = highConfMask;
    debugInfo.seedMask = seedMask;
    debugInfo.confidenceTol = confidenceTol;

    if useCenterFirst
        seedTol = max(1.0, seedTolScale * inlierTol);
        [seedCoef, seedInlierMaskLocal] = ransac_polyfit2d(xn(seedMask), yn(seedMask), Z(seedMask), ord, maxIter, minSamp, seedTol);
        seedPredAll = polyval2d(seedCoef, xn, yn, ord);
        expandResidual = abs(seedPredAll - Z);
        expandMask = expandResidual <= expandTolScale * inlierTol & highConfMask;
        expandMask = expandMask | seedMask;
        if nnz(expandMask) < minSamp
            expandMask = expandResidual <= expandTolScale * inlierTol;
            expandMask = expandMask | seedMask;
        end
        if nnz(expandMask) < minSamp
            expandMask = highConfMask | seedMask;
        end
        if nnz(expandMask) < minSamp
            expandMask = true(size(Z));
        end

        [coefLocal, inlierMaskLocal] = ransac_polyfit2d(xn(expandMask), yn(expandMask), Z(expandMask), ord, maxIter, minSamp, inlierTol);

        inlierMask = false(size(Z));
        inlierMask(expandMask) = inlierMaskLocal;
        coef = coefLocal;

        seedInlierMask = false(size(Z));
        seedInlierMask(seedMask) = seedInlierMaskLocal;
        debugInfo.mode = 'center-first-expand';
        debugInfo.seedTol = seedTol;
        debugInfo.seedXi = sampleXi(seedMask);
        debugInfo.seedYi = sampleYi(seedMask);
        debugInfo.seedZ = Z(seedMask);
        debugInfo.seedInlierXi = sampleXi(seedInlierMask);
        debugInfo.seedInlierYi = sampleYi(seedInlierMask);
        debugInfo.seedInlierZ = Z(seedInlierMask);
        debugInfo.expandMask = expandMask;
        debugInfo.expandResidual = expandResidual;
        debugInfo.expandXi = sampleXi(expandMask);
        debugInfo.expandYi = sampleYi(expandMask);
        debugInfo.expandZ = Z(expandMask);
    else
        % --- RANSAC using polyfit2d_ls internally ---
        [coef, inlierMask] = ransac_polyfit2d(xn, yn, Z, ord, maxIter, minSamp, inlierTol);
        debugInfo.mode = 'direct-ransac';
    end

    % --- Evaluate on full-resolution grid ---
    [Xmm_full, Ymm_full] = ndgrid(x_mm_full, y_mm_full);   % W x H
    xn_full = Xmm_full / max(scanX, eps);
    yn_full = Ymm_full / max(scanY, eps);
    ISOS_fit = polyval2d(coef, xn_full, yn_full, ord);

    debugInfo.inlierMask = inlierMask;
    debugInfo.inlierXi = debugInfo.sampleXi(inlierMask);
    debugInfo.inlierYi = debugInfo.sampleYi(inlierMask);
    debugInfo.inlierZ = debugInfo.sampleZ(inlierMask);
    debugInfo.outlierXi = debugInfo.sampleXi(~inlierMask);
    debugInfo.outlierYi = debugInfo.sampleYi(~inlierMask);
    debugInfo.outlierZ = debugInfo.sampleZ(~inlierMask);
    debugInfo.inlierTol = inlierTol;
end

function [coef, bestInlierMask] = ransac_polyfit2d(x, y, z, ord, maxIter, minSamp, inlierTol)
% Pure RANSAC (no robust fallback). If no consensus, returns LS on all points.

    N = numel(z);
    bestIn = 0; bestCoef = [];
    bestInlierMask = true(N,1);

    for it = 1:maxIter
        samp = randperm(N, min(minSamp, N));
        % minimal-set LS fit
        c_try = polyfit2d(x(samp), y(samp), z(samp), ord);

        z_hat = polyval2d(c_try, x, y, ord);
        r     = z_hat - z;
        inl   = find(abs(r) <= inlierTol);

        if numel(inl) > bestIn
            bestIn  = numel(inl);
            bestCoef = polyfit2d(x(inl), y(inl), z(inl), ord); % refit on inliers
            bestInlierMask = false(N,1);
            bestInlierMask(inl) = true;
        end
    end

    if isempty(bestCoef)
        bestCoef = polyfit2d(x, y, z, ord);   % plain LS if no consensus
        bestInlierMask = true(N,1);
    end
    coef = bestCoef;
end

function [c, nTerms] = polyfit2d(x, y, z, ord)
% Least-squares 2D polynomial fit with built-in design + term count.
% Usage:
%   c        = polyfit2d(x, y, z, ord);
%   [c,nT]   = polyfit2d(x, y, z, ord);
%   [~,nT]   = polyfit2d([], [], [], ord);   % query number of terms only
%
% Supported orders:
%   ord=2 (poly22, 9 terms):
%     [1, x, y, x^2, x y, y^2, x^2 y, x y^2, x^2 y^2]
%   ord=3 (poly33,16 terms):
%     [1, x, y, x^2, x y, y^2, x^3, x^2 y, x y^2, y^3, ...
%      x^3 y, x^2 y^2, x y^3, x^3 y^2, x^2 y^3, x^3 y^3]

    switch ord
        case 2
            nTerms = 9;
        case 3
            nTerms = 16;
        otherwise
            error('polyfit2d: Poly order %d not supported. Use 2 or 3.', ord);
    end

    % Query mode: return term count only
    if isempty(x) && isempty(y) && isempty(z)
        c = [];
        return;
    end

    % Build design matrix inline
    switch ord
        case 2  % poly22
            A = [ ...
                ones(size(x)) , ...
                x , y , ...
                x.^2 , x.*y , y.^2 , ...
                x.^2.*y , x.*y.^2 , x.^2.*y.^2 ];
        case 3  % poly33
            A = [ ...
                ones(size(x)) , ...
                x , y , ...
                x.^2 , x.*y , y.^2 , ...
                x.^3 , x.^2.*y , x.*y.^2 , y.^3 , ...
                x.^3.*y , x.^2.*y.^2 , x.*y.^3 , ...
                x.^3.*y.^2 , x.^2.*y.^3 , x.^3.*y.^3 ];
    end

    % LS solve (avoid normal equations for better conditioning)
    c = A \ z;
    if any(~isfinite(c)), c = pinv(A) * z; end
end

function Zfit = polyval2d(c, xGrid, yGrid, ord)
% Evaluate 2D polynomial with coefficients c on arbitrary grid/points.
% xGrid, yGrid can be vectors or arrays; output matches their size.

    x = xGrid(:); y = yGrid(:);

    switch ord
        case 2  % poly22
            A = [ ...
                ones(size(x)) , ...
                x , y , ...
                x.^2 , x.*y , y.^2 , ...
                x.^2.*y , x.*y.^2 , x.^2.*y.^2 ];
        case 3  % poly33
            A = [ ...
                ones(size(x)) , ...
                x , y , ...
                x.^2 , x.*y , y.^2 , ...
                x.^3 , x.^2.*y , x.*y.^2 , y.^3 , ...
                x.^3.*y , x.^2.*y.^2 , x.*y.^3 , ...
                x.^3.*y.^2 , x.^2.*y.^3 , x.^3.*y.^3 ];
        otherwise
            error('polyval2d_grid: Poly order %d not supported. Use 2 or 3.', ord);
    end

    z = A * c;
    Zfit = reshape(z, size(xGrid));
end

function offsets = detectClosestPeaksFromEdges(V, polarity, edgeThr, winHalf)
% Vectorized version: nearest peak search without for loops
%
% V: slabLen x W
% polarity: +1 for ISOS (search +z), -1 for RPE (search -z)
% order: 'first' or 'last' edge (optional)
% edgeThr: signed average gradient threshold (used only for edge anchor)
% winHalf: search half-span in voxel index
% dzLow: base offset (voxel coordinate shift)
% intpeak (optional): true -> find intensity peak (V), false -> gradient peak (G)
%
% Returns: offsets (W x 1)

[slabLen, W] = size(V);

if polarity < 0
    V = flipud(V);
end

% --- gradient & edge anchor prep (unchanged) ---
G = diff(V,1,1);             % (slabLen-1) x W
gAvg = mean(G,2);            % average gradient vs z

% --- locate first edge (by average gradient sign/threshold) ---
edgeIdx = find(gAvg > edgeThr, 1, 'first');
if isempty(edgeIdx)
    edgeIdx = 1;
end

% --- find first peak below first edge
d1Avg = diff(gAvg);                    % first derivative
isPeak1D = [false; d1Avg(1:end-1) > 0 & d1Avg(2:end) < 0; false];

cand = find(isPeak1D & ( (1:numel(gAvg))' > edgeIdx ), 1, 'first');

if isempty(cand)
    anchorZ = max(edgeIdx, 2);         % fallback
else
    anchorZ = cand;
end

% --- search range is in 2..slabLen-2 so that ±1 neighbors exist ---
z1 = max(2, anchorZ - winHalf);
z2 = min(slabLen-2, anchorZ + winHalf);

% --- find all local maxima in the chosen signal S over the segment ---
seg = G(z1:z2, :);               % segment to inspect
d1  = diff(seg,1,1);

% pad ends for logical shift comparison
d1u = [d1; zeros(1,W)];
d1d = [zeros(1,W); d1];
isPeak = (d1d > 0 & d1u < 0);    % s(k-1) < s(k) > s(k+1)

rows = (z1:z2).';                % absolute z indices in 2..slabLen-2

% first peak downward (+z)
[rowIdx, colIdx] = find(isPeak);
[~, firstIdx] = unique(colIdx,'stable');
peakIdx = accumarray(colIdx(firstIdx), rows(rowIdx(firstIdx)), [W,1], @min, NaN);

% --- fallback to argmax if no peak found in a column ---
nanMask = isnan(peakIdx);
if any(nanMask)
    [~, kLocal] = max(seg(:,nanMask), [], 1);
    peakIdx(nanMask) = (z1-1) + kLocal;
end
% keep inside 2..slabLen-1 so neighbors exist for subpixel fit
peakIdx = min(max(peakIdx,2), slabLen-2);

% --- parabolic subpixel refinement on S (intensity or gradient) ---
k0 = peakIdx(:);
km = k0 - 1;  kp = k0 + 1;

lin_m = sub2ind([slabLen-1, W], km, (1:W)');
lin_0 = sub2ind([slabLen-1, W], k0, (1:W)');
lin_p = sub2ind([slabLen-1, W], kp, (1:W)');

y_m = G(lin_m);
y_0 = G(lin_0);
y_p = G(lin_p);

denom = (y_m - 2*y_0 + y_p);
denom(denom == 0) = eps;
delta = 0.5*(y_m - y_p) ./ denom;
delta = max(min(delta,1),-1);

kSub = k0 + delta;

% --- final offsets in voxel coordinates ---
if polarity > 0
    offsets = kSub + 0.5;
else
    offsets = slabLen - kSub + 0.5;
end
end

function savePreISOSDiagnostics(intImg, ILM, NFL, ISOS_pre, ISOS_fit, ISOS, RPE, fastDebugInfo, ransacDebug, Info)
prefix = getStructField(Info, 'segDebugPrefix', '');
if isempty(prefix)
    return;
end

[~, W, H] = size(intImg);

ISOS_pre_smooth = imgaussfilt(ISOS_pre, [2 1]);
curvX = nan(W, H);
if W >= 3
    curvX(2:W-1,:) = ISOS_pre_smooth(3:end,:) - 2*ISOS_pre_smooth(2:end-1,:) + ISOS_pre_smooth(1:end-2,:);
end

signChangeX = false(W, H);
if W >= 5
    signChangeLocal = sign(curvX(2:W-2,:)) .* sign(curvX(3:W-1,:)) < 0;
    signChangeX(3:W-1,:) = signChangeLocal;
end

nearMask = conv2(double(signChangeX), ones(7,1), 'same') > 0;
preFitResidual = ISOS_pre - ISOS_fit;
preFinalResidual = ISOS_pre - ISOS;
absPreFitResidual = abs(preFitResidual);

frameResidualMean = mean(absPreFitResidual, 1, 'omitnan');
frameResidualNear = nan(1,H);
frameResidualFar = nan(1,H);
for f = 1:H
    nearVals = absPreFitResidual(nearMask(:,f), f);
    farVals = absPreFitResidual(~nearMask(:,f), f);
    if ~isempty(nearVals)
        frameResidualNear(f) = mean(nearVals, 'omitnan');
    end
    if ~isempty(farVals)
        frameResidualFar(f) = mean(farVals, 'omitnan');
    end
end
frameSignFrac = mean(signChangeX, 1);
frameScore = frameResidualMean + 2*frameResidualNear + 20*frameSignFrac;
frameIndices = selectSegmentDebugFrames(frameScore, H, Info.preISOSDebugMaxFrames, fastDebugInfo);

globalNearVals = absPreFitResidual(nearMask);
globalFarVals = absPreFitResidual(~nearMask);
globalResidualMean = mean(absPreFitResidual(:), 'omitnan');
globalResidualP95 = prctile(absPreFitResidual(:), 95);
globalNearMean = mean(globalNearVals, 'omitnan');
globalFarMean = mean(globalFarVals, 'omitnan');
nearFarRatio = globalNearMean / max(globalFarMean, eps);

summaryFile = sprintf('%s_preISOS_summary.txt', prefix);
fid = fopen(summaryFile, 'w');
if fid ~= -1
    fprintf(fid, 'preISOS diagnostic summary\n');
    fprintf(fid, 'dataset=%d vol=%d subvol=%d\n', getStructField(Info,'datasetId',-1), getStructField(Info,'currentVol',-1), getStructField(Info,'currentSubvol',-1));
    fprintf(fid, 'mean abs(preISOS-ISOS_fit) = %.4f px\n', globalResidualMean);
    fprintf(fid, '95th percentile abs(preISOS-ISOS_fit) = %.4f px\n', globalResidualP95);
    fprintf(fid, 'mean abs residual near curvature sign changes = %.4f px\n', globalNearMean);
    fprintf(fid, 'mean abs residual away from sign changes = %.4f px\n', globalFarMean);
    fprintf(fid, 'near/far residual ratio = %.4f\n', nearFarRatio);
    fprintf(fid, 'mean curvature sign-change fraction/frame = %.4f\n', mean(frameSignFrac, 'omitnan'));
    fprintf(fid, 'selected frames = %s\n', mat2str(frameIndices));
    if nearFarRatio > 1.2
        fprintf(fid, 'interpretation = residuals are larger near curvature-sign-change regions; hypothesis is supported.\n');
    else
        fprintf(fid, 'interpretation = residuals are not strongly concentrated near curvature-sign-change regions; hypothesis is weak.\n');
    end
    fclose(fid);
end

fprintf('  preISOS diagnostic: mean|pre-fit|=%.3f px, p95=%.3f px, near/far ratio=%.3f\n', ...
    globalResidualMean, globalResidualP95, nearFarRatio);

metricsFile = sprintf('%s_preISOS_metrics.mat', prefix);
save(metricsFile, 'ISOS_pre', 'ISOS_fit', 'ISOS', 'RPE', 'preFitResidual', 'preFinalResidual', ...
    'curvX', 'signChangeX', 'nearMask', 'frameResidualMean', 'frameResidualNear', 'frameResidualFar', ...
    'frameSignFrac', 'frameScore', 'frameIndices', '-v7.3');

savePreISOSMapFigure(prefix, ISOS_pre, ISOS_fit, preFitResidual, curvX, frameResidualMean, frameResidualNear, frameResidualFar, frameSignFrac, nearFarRatio);

for i = 1:numel(frameIndices)
    savePreISOSFrameFigure(prefix, intImg, ILM, NFL, ISOS_pre, ISOS_fit, ISOS, RPE, signChangeX, preFitResidual, ransacDebug, frameIndices(i), Info);
end
end

function savePreISOSMapFigure(prefix, ISOS_pre, ISOS_fit, preFitResidual, curvX, frameResidualMean, frameResidualNear, frameResidualFar, frameSignFrac, nearFarRatio)
[W, H] = size(ISOS_pre);
fig = figure('Visible', 'off', 'Position', [100, 100, 1500, 900]);

subplot(2,3,1);
imagesc(ISOS_pre'); axis image; colorbar;
title('preISOS map'); xlabel('A-scan'); ylabel('Frame');

subplot(2,3,2);
imagesc(ISOS_fit'); axis image; colorbar;
title('RANSAC ISOS fit'); xlabel('A-scan'); ylabel('Frame');

subplot(2,3,3);
imagesc(preFitResidual'); axis image; colorbar;
title('preISOS - ISOS fit'); xlabel('A-scan'); ylabel('Frame');

subplot(2,3,4);
imagesc(curvX'); axis image; colorbar;
title('preISOS curvature d^2/dx^2'); xlabel('A-scan'); ylabel('Frame');

subplot(2,3,5);
plot(1:H, frameResidualMean, 'b-', 'LineWidth', 1.2); hold on;
plot(1:H, frameResidualNear, 'r-', 'LineWidth', 1.2);
plot(1:H, frameResidualFar, 'k--', 'LineWidth', 1.0);
title('Frame-wise residual'); xlabel('Frame'); ylabel('Abs residual (px)');
legend({'all','near sign change','far from sign change'}, 'Location', 'best');
grid on; hold off;

subplot(2,3,6);
plot(1:H, frameSignFrac, 'm-', 'LineWidth', 1.2); hold on;
yline(mean(frameSignFrac, 'omitnan'), 'k--', 'Mean');
title(sprintf('Curvature sign-change fraction | near/far=%.2f', nearFarRatio));
xlabel('Frame'); ylabel('Fraction');
ylim([0 max(0.05, 1.1*max(frameSignFrac))]);
grid on; hold off;

sgtitle(sprintf('preISOS diagnostic maps | size %d x %d', W, H), 'FontWeight', 'bold');
exportgraphics(fig, sprintf('%s_preISOS_maps.png', prefix), 'Resolution', 150);
close(fig);
end

function savePreISOSFrameFigure(prefix, intImg, ILM, NFL, ISOS_pre, ISOS_fit, ISOS, RPE, signChangeX, preFitResidual, ransacDebug, f, Info)
[~, W, H] = size(intImg);
fig = figure('Visible', 'off', 'Position', [100, 100, 1500, 900]);

sampleIdx = [];
inlierIdx = [];
outlierIdx = [];
if isfield(ransacDebug, 'sampleYi')
    sampleIdx = find(ransacDebug.sampleYi == f);
end
if isfield(ransacDebug, 'seedYi')
    seedIdx = find(ransacDebug.seedYi == f);
else
    seedIdx = [];
end
if isfield(ransacDebug, 'inlierYi')
    inlierIdx = find(ransacDebug.inlierYi == f);
end
if isfield(ransacDebug, 'outlierYi')
    outlierIdx = find(ransacDebug.outlierYi == f);
end

subplot(2,2,1);
imagesc(20*log10(intImg(:,:,f) + eps), [getStructField(Info,'noiseFloor',0), getStructField(Info,'noiseFloor',0) + getStructField(Info,'dBRange',40)]);
colormap(gca, 'gray'); hold on;
plot(1:W, ILM(:,f), 'r-', 'LineWidth', 1.0);
plot(1:W, NFL(:,f), 'g-', 'LineWidth', 1.0);
plot(1:W, ISOS_pre(:,f), 'm-', 'LineWidth', 1.0);
plot(1:W, ISOS_fit(:,f), 'b-', 'LineWidth', 1.2);
plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.2);
plot(1:W, RPE(:,f), 'c-', 'LineWidth', 1.2);
if ~isempty(seedIdx)
    plot(ransacDebug.seedXi(seedIdx), ransacDebug.seedZ(seedIdx), 'cd', 'MarkerSize', 5, 'LineWidth', 1.1);
end
if ~isempty(sampleIdx)
    plot(ransacDebug.sampleXi(sampleIdx), ransacDebug.sampleZ(sampleIdx), 'wo', 'MarkerSize', 5, 'LineWidth', 1.2);
end
if ~isempty(inlierIdx)
    plot(ransacDebug.inlierXi(inlierIdx), ransacDebug.inlierZ(inlierIdx), 'gs', 'MarkerSize', 6, 'LineWidth', 1.2);
end
if ~isempty(outlierIdx)
    plot(ransacDebug.outlierXi(outlierIdx), ransacDebug.outlierZ(outlierIdx), 'rx', 'MarkerSize', 7, 'LineWidth', 1.2);
end
title(sprintf('B-scan overlay | frame %d/%d', f, H));
xlabel('A-scan'); ylabel('Depth (px)');
axis tight; hold off;

subplot(2,2,2);
plot(1:W, ISOS_pre(:,f), 'm-', 'LineWidth', 1.1); hold on;
plot(1:W, ISOS_fit(:,f), 'b-', 'LineWidth', 1.2);
plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.2);
signCols = find(signChangeX(:,f));
if ~isempty(signCols)
    plot(signCols, ISOS_pre(signCols,f), 'ko', 'MarkerSize', 4, 'LineWidth', 1.0);
end
title(sprintf('preISOS vs fitted/final | sign changes=%d', nnz(signChangeX(:,f))));
xlabel('A-scan'); ylabel('Depth (px)');
legend({'preISOS','ISOS fit','final ISOS','sign change'}, 'Location', 'best');
grid on; hold off;

subplot(2,2,3);
plot(1:W, preFitResidual(:,f), 'b-', 'LineWidth', 1.1); hold on;
yline(0, 'k--');
if ~isempty(signCols)
    plot(signCols, preFitResidual(signCols,f), 'ro', 'MarkerSize', 4, 'LineWidth', 1.0);
end
title(sprintf('preISOS - ISOS fit | mean abs = %.3f px', mean(abs(preFitResidual(:,f)), 'omitnan')));
xlabel('A-scan'); ylabel('Residual (px)');
grid on; hold off;

subplot(2,2,4);
scatter(double(signChangeX(:,f)), abs(preFitResidual(:,f)), 12, 1:W, 'filled');
title('Residuals at sign-change vs non-sign-change columns');
xlabel('sign-change flag (0/1)'); ylabel('|pre-fit residual| (px)');
grid on;

sgtitle(sprintf('preISOS frame diagnostic | dataset %d | vol %d | subvol %d | frame %d', ...
    getStructField(Info,'datasetId',-1), getStructField(Info,'currentVol',-1), getStructField(Info,'currentSubvol',-1), f), 'FontWeight', 'bold');
exportgraphics(fig, sprintf('%s_preISOS_fit_frame%04d.png', prefix, f), 'Resolution', 150);
close(fig);

savePreISOSOverlayFigure(prefix, intImg(:,:,f), ILM(:,f), NFL(:,f), ISOS_pre(:,f), ISOS_fit(:,f), ISOS(:,f), RPE(:,f), ransacDebug, f, H, Info);
end

function savePreISOSOverlayFigure(prefix, intImgFrame, ILMframe, NFLframe, ISOSpreFrame, ISOSfitFrame, ISOSframe, RPEframe, ransacDebug, f, H, Info)
W = size(intImgFrame, 2);

sampleIdx = [];
inlierIdx = [];
outlierIdx = [];
if isfield(ransacDebug, 'sampleYi')
    sampleIdx = find(ransacDebug.sampleYi == f);
end
if isfield(ransacDebug, 'seedYi')
    seedIdx = find(ransacDebug.seedYi == f);
else
    seedIdx = [];
end
if isfield(ransacDebug, 'inlierYi')
    inlierIdx = find(ransacDebug.inlierYi == f);
end
if isfield(ransacDebug, 'outlierYi')
    outlierIdx = find(ransacDebug.outlierYi == f);
end

fig = figure('Visible', 'off', 'Position', [100, 100, 1400, 500]);
imagesc(20*log10(intImgFrame + eps), [getStructField(Info,'noiseFloor',0), getStructField(Info,'noiseFloor',0) + getStructField(Info,'dBRange',40)]);
colormap(gca, 'gray'); hold on;

plot(1:W, ILMframe, 'r-', 'LineWidth', 1.0, 'DisplayName', 'ILM');
plot(1:W, NFLframe, 'g-', 'LineWidth', 1.0, 'DisplayName', 'NFL');
plot(1:W, ISOSpreFrame, 'm-', 'LineWidth', 1.8, 'DisplayName', 'preISOS');
plot(1:W, ISOSfitFrame, 'b-', 'LineWidth', 1.8, 'DisplayName', 'RANSAC ISOS fit');
plot(1:W, ISOSframe, 'y-', 'LineWidth', 1.4, 'DisplayName', 'final ISOS');
plot(1:W, RPEframe, 'c-', 'LineWidth', 1.4, 'DisplayName', 'RPE');
if ~isempty(seedIdx)
    plot(ransacDebug.seedXi(seedIdx), ransacDebug.seedZ(seedIdx), 'cd', 'MarkerSize', 7, 'LineWidth', 1.3, 'DisplayName', 'center/high-conf seed');
end
if ~isempty(sampleIdx)
    plot(ransacDebug.sampleXi(sampleIdx), ransacDebug.sampleZ(sampleIdx), 'wo', 'MarkerSize', 6, 'LineWidth', 1.3, 'DisplayName', 'RANSAC sample peaks');
end
if ~isempty(inlierIdx)
    plot(ransacDebug.inlierXi(inlierIdx), ransacDebug.inlierZ(inlierIdx), 'gs', 'MarkerSize', 7, 'LineWidth', 1.3, 'DisplayName', 'RANSAC inliers');
end
if ~isempty(outlierIdx)
    plot(ransacDebug.outlierXi(outlierIdx), ransacDebug.outlierZ(outlierIdx), 'rx', 'MarkerSize', 8, 'LineWidth', 1.4, 'DisplayName', 'RANSAC outliers');
end

legend('Location', 'northeastoutside');
title(sprintf('preISOS + RANSAC overlay | frame %d/%d', f, H));
xlabel('A-scan'); ylabel('Depth (px)');
axis tight; hold off;

exportgraphics(fig, sprintf('%s_preISOS_overlay_frame%04d.png', prefix, f), 'Resolution', 180);
close(fig);
end

function frameIndices = selectSegmentDebugFrames(frameScore, H, maxFrames, fastDebugInfo)
frameIndices = [];

if nargin >= 4 && isstruct(fastDebugInfo) && isfield(fastDebugInfo, 'frameIndices')
    frameIndices = fastDebugInfo.frameIndices(:).';
end

[~, order] = sort(frameScore(:), 'descend');
for idx = order(:).'
    if ~ismember(idx, frameIndices)
        frameIndices(end+1) = idx; %#ok<AGROW>
    end
    if numel(frameIndices) >= maxFrames
        break;
    end
end

if isempty(frameIndices)
    frameIndices = unique(max(1, min(H, round([1, H/2, H]))));
end

frameIndices = sort(frameIndices(1:min(numel(frameIndices), maxFrames)));
end

function value = getStructField(s, name, defaultValue)
if isfield(s, name)
    value = s.(name);
else
    value = defaultValue;
end
end