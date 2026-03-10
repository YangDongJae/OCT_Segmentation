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

% Focus compensation (Method N): correct confocal gate roll-off
if ~isfield(Info, 'mN_focusComp'),   Info.mN_focusComp   = false; end  % enable confocal gate correction
if ~isfield(Info, 'mN_zR_mm'),       Info.mN_zR_mm       = 0.15;  end  % Rayleigh range (mm)
if ~isfield(Info, 'mN_compFloor'),   Info.mN_compFloor   = 0.05;  end  % minimum envelope value (avoid /0)

%% 0b) Confocal gate focus compensation
% When the optical focus sits above ISOS (e.g. at GCL), signal drops with
% depth.  Estimating a Gaussian confocal envelope and dividing it out
% gives fastILMISOS a stronger ISOS edge to detect.
L = size(intImg, 1);

if Info.mN_focusComp
    % Estimate focus depth from mean axial intensity profile
    avgProfile = squeeze(mean(mean(intImg, 2), 3));   % L x 1
    [~, zFocus] = max(avgProfile);

    % Gaussian confocal envelope
    zR_px = Info.mN_zR_mm / Info.depthPerPixel;
    zVec = (1:L)';
    confocalEnv = exp(-((zVec - zFocus).^2) / (2 * zR_px^2));
    confocalEnv = max(confocalEnv, Info.mN_compFloor);

    % Compensate (broadcast L x 1 x 1 over L x W x H)
    intImgComp = intImg ./ reshape(confocalEnv, [], 1, 1);

    fprintf('  [FocusComp] zFocus=%d (%.0f um)  zR=%.1f px (%.0f um)  compAtDepth512=%.3f\n', ...
        zFocus, zFocus*Info.depthPerPixel*1e3, ...
        zR_px, Info.mN_zR_mm*1e3, confocalEnv(end));
else
    intImgComp = intImg;
end

%% 1) Initial layers  (use focus-compensated image for better ISOS_pre)
[ILM, NFL, ISOS_pre] = fastILMISOS(intImgComp, [Info.sigmaZ Info.sigmaX Info.sigmaY]);
[L, W, H] = size(intImg);

%%
% Metric-aware RANSAC surface fit
if ~isfield(Info,'scanSize') || numel(Info.scanSize)~=2
    error('Info.scanSize must be [scanX_mm scanY_mm].');
end

% RANSAC sampling density per mm
samplesPerMM = 100;

% Inlier tolerance of 25 um in RANSAC
ISOS_fit = fitISOS_RANSAC_subsample(ISOS_pre, Info.scanSize, samplesPerMM, InlierTol = 25e-3/Info.depthPerPixel);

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
end

% ------------------------- helpers -----------------------------
function ISOS_fit = fitISOS_RANSAC_subsample(ISOS_pre, scansize_mm, samplesPerMM, varargin)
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
    parse(p,varargin{:});
    ord       = p.Results.PolyOrder;
    maxIter   = p.Results.MaxIter;
    minSamp   = p.Results.MinSamp;
    inlierTol = p.Results.InlierTol;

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

    % Normalize coords to [0,1] for conditioning
    xn = Xmm / max(scanX, eps);
    yn = Ymm / max(scanY, eps);

    % Defaults derived from model size using query mode
    [~, nTerms] = polyfit2d([], [], [], ord);
    if isempty(minSamp),  minSamp  = nTerms + 4; end
    if isempty(inlierTol), inlierTol = max(1.0, 2.5*1.4826*Zmad); end

    % --- RANSAC using polyfit2d_ls internally ---
    coef = ransac_polyfit2d(xn, yn, Z, ord, maxIter, minSamp, inlierTol);

    % --- Evaluate on full-resolution grid ---
    [Xmm_full, Ymm_full] = ndgrid(x_mm_full, y_mm_full);   % W x H
    xn_full = Xmm_full / max(scanX, eps);
    yn_full = Ymm_full / max(scanY, eps);
    ISOS_fit = polyval2d(coef, xn_full, yn_full, ord);
end

function coef = ransac_polyfit2d(x, y, z, ord, maxIter, minSamp, inlierTol)
% Pure RANSAC (no robust fallback). If no consensus, returns LS on all points.

    N = numel(z);
    bestIn = 0; bestCoef = [];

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
        end
    end

    if isempty(bestCoef)
        bestCoef = polyfit2d(x, y, z, ord);   % plain LS if no consensus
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

    % LS solve (with pinv fallback)
    c = (A' * A) \ (A' * z);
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