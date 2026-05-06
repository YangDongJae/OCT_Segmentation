function [ILM, NFL, ISOS, RPE, ISOS_fit] = segmentPRLNFL(intImg, Info)
% Inputs:
%   intImg: L x W x H (z, x, frame)
%   Info.sigmaZ/X/Y (for fastILMISOS smoothing)
%   Info.depthPerPixel in mm/pixel
%   (Flattening is used to apply an anisotropic 3D Gaussian)

%% 0) Defaults
if ~isfield(Info, 'thrEdge'),        Info.thrEdge          = 5; end   % + edge on avg grad
if ~isfield(Info, 'thrILM'),         Info.thrILM           = []; end
if ~isfield(Info, 'thrNFL'),         Info.thrNFL           = []; end
if ~isfield(Info, 'thrISOS'),        Info.thrISOS          = []; end
if ~isfield(Info, 'dBRange'),        Info.dBRange          = 40; end
if ~isfield(Info, 'segmentFigureOn'), Info.segmentFigureOn = false; end
if ~isfield(Info, 'preISOSDebugOn'), Info.preISOSDebugOn = false; end
if ~isfield(Info, 'preISOSDebugMaxFrames'), Info.preISOSDebugMaxFrames = 3; end
if ~isfield(Info, 'preISOSClusterReplaceOn'), Info.preISOSClusterReplaceOn = false; end
if ~isfield(Info, 'preISOSTwoLoafReplaceOn'), Info.preISOSTwoLoafReplaceOn = false; end
if ~isfield(Info, 'preISOSClusterNumClusters'), Info.preISOSClusterNumClusters = 4; end
if ~isfield(Info, 'preISOSClusterMinArea'), Info.preISOSClusterMinArea = 150; end
if ~isfield(Info, 'preISOSClusterMorphClose'), Info.preISOSClusterMorphClose = [9 25]; end
if ~isfield(Info, 'preISOSClusterMorphOpen'), Info.preISOSClusterMorphOpen = [5 9]; end
if ~isfield(Info, 'preISOSClusterRansacMaxIter'), Info.preISOSClusterRansacMaxIter = 200; end
if ~isfield(Info, 'preISOSClusterRansacResidualThrPx'), Info.preISOSClusterRansacResidualThrPx = 5; end
if ~isfield(Info, 'preISOSClusterRansacMaxPoints'), Info.preISOSClusterRansacMaxPoints = 30000; end
if ~isfield(Info, 'preISOSTwoLoafMinGapPx'), Info.preISOSTwoLoafMinGapPx = 3; end
if ~isfield(Info, 'preISOSTwoLoafUseUpperForNFL'), Info.preISOSTwoLoafUseUpperForNFL = true; end
if ~isfield(Info, 'preISOSRefineNearFitOn'), Info.preISOSRefineNearFitOn = false; end
if ~isfield(Info, 'preISOSRefineNearFitUpperPx'), Info.preISOSRefineNearFitUpperPx = 2; end
if ~isfield(Info, 'preISOSRefineNearFitLowerPx'), Info.preISOSRefineNearFitLowerPx = 4; end
if ~isfield(Info, 'preISOSRefineNearFitWinPx'), Info.preISOSRefineNearFitWinPx = 4; end
if ~isfield(Info, 'preISOSRefineMode'), Info.preISOSRefineMode = 'parabolic'; end

% Local anchor + adaptive margin peak search (Method N)
if ~isfield(Info, 'mN_localWindowSearch'), Info.mN_localWindowSearch = true; end
if ~isfield(Info, 'mN_anchorKernel'),      Info.mN_anchorKernel      = 31;   end
if ~isfield(Info, 'mN_marginSlopeGain'),   Info.mN_marginSlopeGain   = 1.5;  end
if ~isfield(Info, 'mN_marginCurvGain'),    Info.mN_marginCurvGain    = 2.0;  end
if ~isfield(Info, 'mN_maxWinHalf'),        Info.mN_maxWinHalf        = [];   end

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

% preRPE morphology + anatomical band refinement (Method S)
if ~isfield(Info, 'mS_preRPEMorphOn'),          Info.mS_preRPEMorphOn = false; end
if ~isfield(Info, 'mS_gapMinUm'),               Info.mS_gapMinUm = 20; end
if ~isfield(Info, 'mS_gapExpectedUm'),          Info.mS_gapExpectedUm = 45; end
if ~isfield(Info, 'mS_gapMaxUm'),               Info.mS_gapMaxUm = 80; end
if ~isfield(Info, 'mS_rpeTolUm'),               Info.mS_rpeTolUm = 12; end
if ~isfield(Info, 'mS_rpeRefineWinPx'),         Info.mS_rpeRefineWinPx = []; end
if ~isfield(Info, 'mS_isosRefineWinPx'),        Info.mS_isosRefineWinPx = []; end
if ~isfield(Info, 'mS_preRPEThrScale'),         Info.mS_preRPEThrScale = 0.85; end
if ~isfield(Info, 'mS_preRPEMorphCloseKernel'), Info.mS_preRPEMorphCloseKernel = [3 9 5]; end
if ~isfield(Info, 'mS_preRPEMorphOpenKernel'),  Info.mS_preRPEMorphOpenKernel = [1 5 3]; end
if ~isfield(Info, 'mS_preRPEMinComponent'),     Info.mS_preRPEMinComponent = 200; end

%% 1) Initial layers
debugOpts = buildPreISOSDebugOpts(Info);
[ILM, NFL_fast, ISOS_pre_fast, fastDebugInfo] = fastILMISOS(intImg, [Info.sigmaZ Info.sigmaX Info.sigmaY], Info.thrILM, Info.thrNFL, Info.thrISOS, debugOpts);
[L, W, H] = size(intImg);

%%
% Metric-aware RANSAC surface fit
if ~isfield(Info,'scanSize') || numel(Info.scanSize)~=2
    error('Info.scanSize must be [scanX_mm scanY_mm].');
end

samplesPerMM = 100;
[ISOS_fit_fast, ransacDebug] = fitISOS_RANSAC_subsample(ISOS_pre_fast, Info.scanSize, samplesPerMM, ...
    InlierTol = 25e-3/Info.depthPerPixel, ...
    UseCenterFirst = Info.mM_centerFirstFit, ...
    CenterFracX = Info.mM_centerFracX, ...
    CenterFracY = Info.mM_centerFracY, ...
    SeedMADmult = Info.mM_seedMADmult, ...
    SeedTolScale = Info.mM_seedTolScale, ...
    ExpandTolScale = Info.mM_expandTolScale, ...
    SeedMinPoints = Info.mM_seedMinPoints, ...
    SeedMedfiltKernel = Info.mM_seedMedfiltKernel);

NFL = NFL_fast;
ISOS_pre = ISOS_pre_fast;
ISOS_fit = ISOS_fit_fast;

if Info.preISOSTwoLoafReplaceOn
    [unusedUpperRawTop, upperFit, lowerRawTop, lowerFit, unusedTwoLoafClusterDebugInfo, twoLoafRansacDebug] = clusterTwoLoafRansac(intImg, Info);
    fastDebugInfo.initialISOSFast = ISOS_pre_fast;
    ransacDebug = twoLoafRansacDebug;
    if ~isfield(ransacDebug, 'upperRawMatrix') || isempty(ransacDebug.upperRawMatrix)
        ransacDebug.upperRawMatrix = unusedUpperRawTop;
    end
    if isstruct(unusedTwoLoafClusterDebugInfo) && isfield(unusedTwoLoafClusterDebugInfo, 'frameIndices')
        ransacDebug.frameIndices = unusedTwoLoafClusterDebugInfo.frameIndices;
    end

    lowerValidMask = isfinite(lowerRawTop) & isfinite(lowerFit);
    if nnz(lowerValidMask) > 0
        ISOS_pre(lowerValidMask) = lowerRawTop(lowerValidMask);
        ISOS_fit(lowerValidMask) = lowerFit(lowerValidMask);
    end

    if getStructField(Info, 'preISOSTwoLoafUseUpperForNFL', true)
        upperValidMask = isfinite(upperFit);
        if nnz(upperValidMask) > 0
            NFL(upperValidMask) = upperFit(upperValidMask);
        end

        minGapPx = max(1, round(getStructField(Info, 'preISOSTwoLoafMinGapPx', 3)));
        badNFLMask = ~isfinite(NFL) | (NFL >= ISOS_fit - minGapPx);
        NFL(badNFLMask) = min(NFL_fast(badNFLMask), ISOS_fit(badNFLMask) - minGapPx);
    else
        NFL = NFL_fast;
    end
elseif Info.preISOSClusterReplaceOn
    [ISOS_pre, ISOS_fit, clusterClusterDebugInfo, ransacDebug] = clusterPreISOSRansac(intImg, Info);
    fastDebugInfo.frameIndices = getStructField(clusterClusterDebugInfo, 'frameIndices', []);
    fastDebugInfo.initialISOSFast = ISOS_pre_fast;
else
    ISOS_pre = ISOS_pre_fast;
    ISOS_fit = ISOS_fit_fast;
end

NFL = max(1, min(L, NFL));
ISOS_pre = max(1, min(L, ISOS_pre));
ISOS_fit = max(1, min(L, ISOS_fit));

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

preRPEMorphOffset = [];
if Info.mS_preRPEMorphOn
    preRPEMorphOffset = detectPreRPEMorphologyInSlab(flatSlabFilt, z0, Info);
end

%% 5) Re-segment ISOS and segment RPE in the filtered, flattened slab
%     Both use the same helper: select window near an average edge, then per-column
%     peak picking (polarity-specific) with sub-pixel parabolic refinement.
winHalf = max(1, round(2*Info.sigmaZ));            % half-window in gradient index

peakOpts = struct();
peakOpts.localWindowSearch = Info.mN_localWindowSearch;
peakOpts.anchorKernel = max(5, 2*floor(Info.mN_anchorKernel/2) + 1);
peakOpts.marginSlopeGain = Info.mN_marginSlopeGain;
peakOpts.marginCurvGain = Info.mN_marginCurvGain;
if isempty(Info.mN_maxWinHalf)
    peakOpts.maxWinHalf = max(winHalf + 8, round(4*Info.sigmaZ));
else
    peakOpts.maxWinHalf = max(winHalf, round(Info.mN_maxWinHalf));
end

ISOS_offset = zeros(W, H);                          % offsets in SLAB coordinates
RPE_offset  = zeros(W, H);
isosAnchorDebug = cell(1, H);

for f = 1:H
    V = double(flatSlabFilt(:,:,f));                % slabLen x W

    % ISOS: refine near fitted surface or use legacy first-strong-edge search
    if Info.preISOSRefineNearFitOn
        isosExpected = z0 * ones(W,1);
        isosUpperPx = max(0, round(getStructField(Info, 'preISOSRefineNearFitUpperPx', 2)));
        isosLowerPx = max(0, round(getStructField(Info, 'preISOSRefineNearFitLowerPx', 4)));
        isosWinPx = max(1, round(getStructField(Info, 'preISOSRefineNearFitWinPx', 4)));
        isosLowerBound = isosExpected - isosUpperPx;
        isosUpperBound = isosExpected + isosLowerPx;
        isosOpts = struct('refineMode', getStructField(Info, 'preISOSRefineMode', 'parabolic'), 'candidatePolicy', 'first');
        [ISOS_offset(:,f), isosAnchorDebug{f}] = detectPeakNearExpected(V, +1, Info.thrEdge, isosExpected, isosWinPx, isosLowerBound, isosUpperBound, isosOpts);
    else
        [ISOS_offset(:,f), isosAnchorDebug{f}] = detectClosestPeaksFromEdges(V, +1, Info.thrEdge, winHalf, peakOpts);
    end

    % RPE: *last* strong *negative* edge
    RPE_offset(:,f) = detectClosestPeaksFromEdges(V, -1, Info.thrEdge, winHalf, peakOpts);

    if Info.mS_preRPEMorphOn && ~isempty(preRPEMorphOffset)
        gapMinPx = max(2, round(1e-3 * Info.mS_gapMinUm / Info.depthPerPixel));
        gapExpectedPx = max(gapMinPx + 1, round(1e-3 * Info.mS_gapExpectedUm / Info.depthPerPixel));
        gapMaxPx = max(gapExpectedPx + 1, round(1e-3 * Info.mS_gapMaxUm / Info.depthPerPixel));
        rpeTolPx = max(3, round(1e-3 * Info.mS_rpeTolUm / Info.depthPerPixel));

        if isempty(Info.mS_rpeRefineWinPx)
            rpeWinPx = max(rpeTolPx, winHalf + 4);
        else
            rpeWinPx = max(2, round(Info.mS_rpeRefineWinPx));
        end

        if isempty(Info.mS_isosRefineWinPx)
            isosWinPx = max(4, winHalf + 2);
        else
            isosWinPx = max(2, round(Info.mS_isosRefineWinPx));
        end

        rpeExpected = preRPEMorphOffset(:,f);
        rpeLower = rpeExpected - rpeTolPx;
        rpeUpper = rpeExpected + rpeTolPx;
        RPE_offset(:,f) = detectPeakNearExpected(V, -1, Info.thrEdge, rpeExpected, rpeWinPx, rpeLower, rpeUpper);

        isosExpected = RPE_offset(:,f) - gapExpectedPx;
        isosLower = RPE_offset(:,f) - gapMaxPx;
        isosUpper = RPE_offset(:,f) - gapMinPx;
        ISOS_offset(:,f) = detectPeakNearExpected(V, +1, Info.thrEdge, isosExpected, isosWinPx, isosLower, isosUpper);
    end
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
        if getStructField(Info, 'preISOSTwoLoafReplaceOn', false) && isfield(ransacDebug, 'upperRawMatrix')
            plot(ransacDebug.upperRawMatrix(:,f), '--', 'Color', [0.55 1.0 0.55], 'LineWidth', 1.0); % upper-loaf raw upper boundary
        end
        if getStructField(Info, 'preISOSTwoLoafReplaceOn', false)
            plot(ISOS_pre(:,f), '--', 'Color', [1.0 0.4 1.0], 'LineWidth', 1.0); % lower-loaf raw upper boundary
        end
        plot(ISOS_fit(:,f),'b', 'LineWidth', 1.2); % fitted ISOS in blue
        plot(ISOS(:,f),'y', 'LineWidth', 1.2);     % refined ISOS in yellow
        plot(RPE(:,f), 'c', 'LineWidth', 1.2);     % RPE in cyan

        title(sprintf('Frame %d/%d', f, H));
        hold off; drawnow;
        pause(0.01);
    end
end

if Info.preISOSDebugOn
    savePreISOSDiagnostics(intImg, ILM, NFL, ISOS_pre, ISOS_fit, ISOS, RPE, flatSlabFilt, isosAnchorDebug, dzLow, fastDebugInfo, ransacDebug, Info);
end
end

function debugOpts = buildPreISOSDebugOpts(Info)
debugOpts = struct('enabled', false);

if ~Info.preISOSDebugOn
    return;
end

if getStructField(Info, 'preISOSClusterReplaceOn', false) || getStructField(Info, 'preISOSTwoLoafReplaceOn', false)
    return;
end

debugOpts.enabled = true;
debugOpts.maxFrames = Info.preISOSDebugMaxFrames;
debugOpts.noiseFloor = getStructField(Info, 'noiseFloor', 0);
debugOpts.dBRange = getStructField(Info, 'dBRange', 40);
debugOpts.prefix = getStructField(Info, 'segDebugPrefix', '');
debugOpts.segDebugDir = getStructField(Info, 'segDebugDir', '');
debugOpts.datasetId = getStructField(Info, 'datasetId', -1);
debugOpts.vol = getStructField(Info, 'currentVol', -1);
debugOpts.subvol = getStructField(Info, 'currentSubvol', -1);
debugOpts.signalDumpOn = getStructField(Info, 'preISOSSignalDumpOn', false);
debugOpts.signalDumpMaxFrames = getStructField(Info, 'preISOSSignalDumpMaxFrames', min(debugOpts.maxFrames, 6));
debugOpts.signalDumpPadPx = round(getStructField(Info, 'preISOSSignalDumpPadPx', max(8, 6*Info.sigmaZ)));
debugOpts.searchOffsetSigmaMult = getStructField(Info, 'preISOSSearchOffsetSigmaMult', 4);
debugOpts.normDivisor = getStructField(Info, 'preISOSNormDivisor', 60);
debugOpts.filterOn = getStructField(Info, 'preISOSFilterOn', false);
debugOpts.filterProfileSpan = round(getStructField(Info, 'preISOSFilterProfileSpan', 41));
debugOpts.filterGainCap = getStructField(Info, 'preISOSFilterGainCap', 2.5);
debugOpts.filterLocalSpan = round(getStructField(Info, 'preISOSFilterLocalSpan', 17));
debugOpts.filterEdgeSigma = getStructField(Info, 'preISOSFilterEdgeSigma', 1.2);
debugOpts.filterEdgeMADmult = getStructField(Info, 'preISOSFilterEdgeMADmult', 2.5);
debugOpts.filterMinEdgeThr = getStructField(Info, 'preISOSFilterMinEdgeThr', 0.75);
debugOpts.robustOn = getStructField(Info, 'preISOSRobustOn', false);
debugOpts.robustTopK = round(getStructField(Info, 'preISOSRobustTopK', 4));
debugOpts.robustPriorKernel = round(getStructField(Info, 'preISOSRobustPriorKernel', 31));
debugOpts.robustMaxStepPx = round(getStructField(Info, 'preISOSRobustMaxStepPx', 4));
debugOpts.robustTransitionWeight = getStructField(Info, 'preISOSRobustTransitionWeight', 0.35);
debugOpts.robustPriorWeight = getStructField(Info, 'preISOSRobustPriorWeight', 0.20);
debugOpts.robustDepthBias = getStructField(Info, 'preISOSRobustDepthBias', 0.05);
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

function [offsets, debugInfo] = detectClosestPeaksFromEdges(V, polarity, edgeThr, winHalf, opts)
% Local-anchor version: per-A-line anchor + adaptive margin search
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

if nargin < 5 || isempty(opts)
    opts = struct();
end
if ~isfield(opts, 'localWindowSearch'), opts.localWindowSearch = true; end
if ~isfield(opts, 'anchorKernel'),      opts.anchorKernel = 31; end
if ~isfield(opts, 'marginSlopeGain'),   opts.marginSlopeGain = 1.5; end
if ~isfield(opts, 'marginCurvGain'),    opts.marginCurvGain = 2.0; end
if ~isfield(opts, 'maxWinHalf'),        opts.maxWinHalf = max(winHalf + 8, 2*winHalf); end

if polarity < 0
    V = flipud(V);
end

G = diff(V,1,1);             % (slabLen-1) x W
gAvg = mean(G,2);            % average gradient vs z
% --- global fallback anchor from average gradient ---
edgeIdxGlobal = find(gAvg > edgeThr, 1, 'first');
if isempty(edgeIdxGlobal)
    edgeIdxGlobal = 1;
end

d1Avg = diff(gAvg);
isPeak1D = [false; d1Avg(1:end-1) > 0 & d1Avg(2:end) < 0; false];
globalCand = find(isPeak1D & ((1:numel(gAvg))' > edgeIdxGlobal), 1, 'first');
if isempty(globalCand)
    globalAnchorZ = max(edgeIdxGlobal, 2);
else
    globalAnchorZ = globalCand;
end

anchorKernel = min(max(5, opts.anchorKernel), max(5, W - mod(W + 1, 2)));
anchorKernel = min(anchorKernel, W);
if mod(anchorKernel, 2) == 0
    anchorKernel = max(5, anchorKernel - 1);
end

if opts.localWindowSearch
    Ganchor = conv2(G, ones(1, anchorKernel) / anchorKernel, 'same');
else
    Ganchor = repmat(gAvg, 1, W);
end

anchorZ = nan(W,1);
for x = 1:W
    gCol = Ganchor(:,x);
    edgeIdx = find(gCol > edgeThr, 1, 'first');
    if isempty(edgeIdx)
        edgeIdx = edgeIdxGlobal;
    end

    dCol = diff(gCol);
    peakMask = [false; dCol(1:end-1) > 0 & dCol(2:end) < 0; false];
    cand = find(peakMask & ((1:numel(gCol))' > edgeIdx), 1, 'first');
    if isempty(cand)
        anchorZ(x) = globalAnchorZ;
    else
        anchorZ(x) = cand;
    end
end

anchorZ = fillmissing(anchorZ, 'nearest');
anchorSmooth = movmedian(anchorZ, anchorKernel, 'omitnan', 'Endpoints', 'shrink');

anchorSlope = zeros(W,1);
if W > 1
    anchorSlope(2:end) = abs(diff(anchorSmooth));
end
anchorCurv = zeros(W,1);
if W > 2
    anchorCurv(2:W-1) = abs(anchorSmooth(3:end) - 2*anchorSmooth(2:end-1) + anchorSmooth(1:end-2));
end

adaptiveHalf = round(winHalf + opts.marginSlopeGain * anchorSlope + opts.marginCurvGain * anchorCurv);
adaptiveHalf = min(max(adaptiveHalf, winHalf), opts.maxWinHalf);

peakIdx = nan(W,1);
for x = 1:W
    z1 = max(2, round(anchorSmooth(x) - adaptiveHalf(x)));
    z2 = min(slabLen-2, round(anchorSmooth(x) + adaptiveHalf(x)));
    if z2 < z1
        z1 = max(2, round(anchorSmooth(x) - winHalf));
        z2 = min(slabLen-2, round(anchorSmooth(x) + winHalf));
    end

    segCol = G(z1:z2, x);
    if numel(segCol) >= 3
        d1 = diff(segCol);
        isPeak = [false; d1(1:end-1) > 0 & d1(2:end) < 0; false];
        firstPeak = find(isPeak, 1, 'first');
    else
        firstPeak = [];
    end

    if isempty(firstPeak)
        [~, firstPeak] = max(segCol);
    end
    peakIdx(x) = (z1 - 1) + firstPeak;
end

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

sampleCols = unique(max(1, min(W, round([1, 0.2*W, 0.5*W, 0.8*W, W]))));
[~, maxDiffIdx] = max(abs(anchorSmooth - globalAnchorZ));
sampleCols = unique([sampleCols(:); maxDiffIdx]);

debugInfo = struct();
debugInfo.gAvg = gAvg;
debugInfo.globalAnchorZ = globalAnchorZ;
debugInfo.edgeIdxGlobal = edgeIdxGlobal;
debugInfo.anchorKernel = anchorKernel;
debugInfo.anchorZ = anchorZ;
debugInfo.anchorSmooth = anchorSmooth;
debugInfo.anchorSlope = anchorSlope;
debugInfo.anchorCurv = anchorCurv;
debugInfo.adaptiveHalf = adaptiveHalf;
debugInfo.lowerBound = max(2, round(anchorSmooth - adaptiveHalf));
debugInfo.upperBound = min(slabLen-2, round(anchorSmooth + adaptiveHalf));
debugInfo.peakIdx = peakIdx;
debugInfo.kSub = kSub;
debugInfo.offsets = offsets;
debugInfo.sampleCols = sampleCols(:);
debugInfo.localProfiles = Ganchor(:, sampleCols);
debugInfo.rawProfiles = G(:, sampleCols);
debugInfo.localWindowSearch = opts.localWindowSearch;
debugInfo.marginSlopeGain = opts.marginSlopeGain;
debugInfo.marginCurvGain = opts.marginCurvGain;
debugInfo.maxWinHalf = opts.maxWinHalf;
debugInfo.slabLen = slabLen;
debugInfo.polarity = polarity;
end

function [offsets, debugInfo] = detectPeakNearExpected(V, polarity, edgeThr, expectedIdx, winHalf, lowerBound, upperBound, opts)
[slabLen, W] = size(V);
expectedIdx = expectedIdx(:);
lowerBound = lowerBound(:);
upperBound = upperBound(:);

if nargin < 8 || isempty(opts)
    opts = struct();
end
if ~isfield(opts, 'refineMode'), opts.refineMode = 'parabolic'; end
if ~isfield(opts, 'candidatePolicy'), opts.candidatePolicy = 'max'; end

if polarity > 0
    G = diff(V,1,1);
else
    G = -diff(V,1,1);
end

peakIdx = nan(W,1);
searchLower = nan(W,1);
searchUpper = nan(W,1);
for x = 1:W
    zc = round(expectedIdx(x));
    z1 = max(2, round(max(lowerBound(x), zc - winHalf)));
    z2 = min(slabLen-2, round(min(upperBound(x), zc + winHalf)));
    if ~isfinite(z1) || ~isfinite(z2) || z2 < z1
        z1 = max(2, zc - winHalf);
        z2 = min(slabLen-2, zc + winHalf);
    end
    if z2 < z1
        z1 = max(2, min(slabLen-2, zc));
        z2 = z1;
    end
    searchLower(x) = z1;
    searchUpper(x) = z2;

    segCol = G(z1:z2, x);
    candidateMask = segCol > edgeThr;
    if any(candidateMask)
        if strcmpi(opts.candidatePolicy, 'first')
            loc = find(candidateMask, 1, 'first');
        else
            segUse = segCol;
            segUse(~candidateMask) = -inf;
            [~, loc] = max(segUse);
        end
    else
        [~, loc] = max(segCol);
    end
    peakIdx(x) = z1 - 1 + loc;
end

peakIdx = min(max(peakIdx,2), slabLen-2);
kSub = refineIndexInGradient(G, peakIdx(:), edgeThr, opts.refineMode);
offsets = kSub + 0.5;

debugInfo = struct();
debugInfo.expectedIdx = expectedIdx;
debugInfo.lowerBound = lowerBound;
debugInfo.upperBound = upperBound;
debugInfo.searchLower = searchLower;
debugInfo.searchUpper = searchUpper;
debugInfo.peakIdx = peakIdx;
debugInfo.kSub = kSub;
debugInfo.refineMode = opts.refineMode;
debugInfo.candidatePolicy = opts.candidatePolicy;
debugInfo.edgeThr = edgeThr;
debugInfo.gAvg = mean(G, 2);
debugInfo.globalAnchorZ = median(expectedIdx, 'omitnan');
debugInfo.edgeIdxGlobal = round(debugInfo.globalAnchorZ);
debugInfo.anchorKernel = 1;
debugInfo.anchorZ = expectedIdx;
debugInfo.anchorSmooth = expectedIdx;
debugInfo.anchorSlope = zeros(W,1);
debugInfo.anchorCurv = zeros(W,1);
debugInfo.adaptiveHalf = max(searchUpper - searchLower, 1);
debugInfo.offsets = offsets;
debugInfo.sampleCols = unique(max(1, min(W, round([1, 0.2*W, 0.5*W, 0.8*W, W]))));
debugInfo.localProfiles = G(:, debugInfo.sampleCols);
debugInfo.rawProfiles = G(:, debugInfo.sampleCols);
debugInfo.localWindowSearch = false;
debugInfo.marginSlopeGain = 0;
debugInfo.marginCurvGain = 0;
debugInfo.maxWinHalf = winHalf;
debugInfo.slabLen = slabLen;
debugInfo.polarity = polarity;
end

function kSub = refineIndexInGradient(G, peakIdx, edgeThr, refineMode)
[slabLenMinusOne, W] = size(G);
k0 = min(max(peakIdx(:), 2), slabLenMinusOne-1);

switch lower(refineMode)
    case 'edge-crossing'
        km = k0 - 1;
        lin_m = sub2ind([slabLenMinusOne, W], km, (1:W)');
        lin_0 = sub2ind([slabLenMinusOne, W], k0, (1:W)');
        y_m = G(lin_m);
        y_0 = G(lin_0);
        denom = y_0 - y_m;
        denom(abs(denom) < eps) = eps;
        frac = (edgeThr - y_m) ./ denom;
        frac = max(min(frac, 1), 0);
        kSub = km + frac;
    otherwise
        km = k0 - 1;
        kp = k0 + 1;
        lin_m = sub2ind([slabLenMinusOne, W], km, (1:W)');
        lin_0 = sub2ind([slabLenMinusOne, W], k0, (1:W)');
        lin_p = sub2ind([slabLenMinusOne, W], kp, (1:W)');
        y_m = G(lin_m);
        y_0 = G(lin_0);
        y_p = G(lin_p);
        denom = y_m - 2*y_0 + y_p;
        denom(abs(denom) < eps) = eps;
        delta = 0.5 * (y_m - y_p) ./ denom;
        delta = max(min(delta,1),-1);
        kSub = k0 + delta;
end
end

function preRPEOffset = detectPreRPEMorphologyInSlab(flatSlabFilt, z0, Info)
[slabLen, W, H] = size(flatSlabFilt);
gapMinPx = max(2, round(1e-3 * Info.mS_gapMinUm / Info.depthPerPixel));
gapExpectedPx = max(gapMinPx + 1, round(1e-3 * Info.mS_gapExpectedUm / Info.depthPerPixel));
gapMaxPx = max(gapExpectedPx + 1, round(1e-3 * Info.mS_gapMaxUm / Info.depthPerPixel));

gNeg = max(-diff(double(flatSlabFilt),1,1), 0);
zIdx = reshape(1:(slabLen-1), [], 1, 1);
bandMask = zIdx >= (z0 + gapMinPx - 1) & zIdx <= (z0 + gapMaxPx);

vals = gNeg(bandMask);
vals = vals(isfinite(vals));
if isempty(vals)
    preRPEOffset = repmat(z0 + gapExpectedPx, W, H);
    return;
end

thrBase = median(vals, 'omitnan') + 1.4826 * median(abs(vals - median(vals, 'omitnan')), 'omitnan');
thrRPE = max(Info.thrEdge * Info.mS_preRPEThrScale, thrBase);

mask = gNeg > thrRPE & bandMask;
closeKernel = true(max(1, round(Info.mS_preRPEMorphCloseKernel)));
openKernel = true(max(1, round(Info.mS_preRPEMorphOpenKernel)));
mask = imclose(mask, closeKernel);
mask = imopen(mask, openKernel);
mask = bwareaopen(mask, max(1, round(Info.mS_preRPEMinComponent)), 26);

preRPEOffset = nan(W, H);
for f = 1:H
    for x = 1:W
        colMask = mask(:,x,f);
        colScore = gNeg(:,x,f);
        if any(colMask)
            scoreUse = colScore;
            scoreUse(~colMask) = -inf;
            [~, idx] = max(scoreUse);
        else
            z1 = max(2, z0 + gapMinPx - 1);
            z2 = min(slabLen-1, z0 + gapMaxPx);
            [~, loc] = max(colScore(z1:z2));
            idx = z1 - 1 + loc;
        end
        preRPEOffset(x,f) = idx + 0.5;
    end
end

preRPEOffset = medfilt2(preRPEOffset, [5 5], 'symmetric');
end

function savePreISOSDiagnostics(intImg, ILM, NFL, ISOS_pre, ISOS_fit, ISOS, RPE, flatSlabFilt, isosAnchorDebug, dzLow, fastDebugInfo, ransacDebug, Info)
prefix = getStructField(Info, 'segDebugPrefix', '');
if isempty(prefix)
    return;
end

debugSaveMode = getStructField(Info, 'debugSaveMode', '');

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

if strcmpi(debugSaveMode, 'ransac-only')
    for i = 1:numel(frameIndices)
        savePreISOSOverlayFigure(prefix, intImg(:,:,frameIndices(i)), ILM(:,frameIndices(i)), NFL(:,frameIndices(i)), ...
            ISOS_pre(:,frameIndices(i)), ISOS_fit(:,frameIndices(i)), ISOS(:,frameIndices(i)), RPE(:,frameIndices(i)), ...
            ransacDebug, frameIndices(i), H, Info);
    end
    return;
end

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

saveAnchorZDiagnostics(prefix, intImg, flatSlabFilt, ISOS_fit, ISOS, isosAnchorDebug, frameIndices, dzLow, Info);
end

function saveAnchorZDiagnostics(prefix, intImg, flatSlabFilt, ISOS_fit, ISOS, isosAnchorDebug, frameIndices, dzLow, Info)
segDebugDir = getStructField(Info, 'segDebugDir', '');
if isempty(segDebugDir)
    return;
end

anchorDir = fullfile(segDebugDir, 'anchorZ');
if ~exist(anchorDir, 'dir')
    mkdir(anchorDir);
end

[~, prefixName] = fileparts(prefix);
anchorPrefix = fullfile(anchorDir, prefixName);
summaryFile = sprintf('%s_anchorZ_summary.txt', anchorPrefix);
fid = fopen(summaryFile, 'w');
if fid ~= -1
    fprintf(fid, 'anchorZ diagnostic summary\n');
    fprintf(fid, 'dataset=%d vol=%d subvol=%d\n', getStructField(Info,'datasetId',-1), getStructField(Info,'currentVol',-1), getStructField(Info,'currentSubvol',-1));
    fprintf(fid, 'frames=%s\n\n', mat2str(frameIndices));
end

for i = 1:numel(frameIndices)
    f = frameIndices(i);
    if f < 1 || f > numel(isosAnchorDebug) || isempty(isosAnchorDebug{f})
        continue;
    end
    stats = saveAnchorZFrameFigures(anchorPrefix, intImg(:,:,f), flatSlabFilt(:,:,f), ISOS_fit(:,f), ISOS(:,f), isosAnchorDebug{f}, dzLow, f, size(intImg,3), Info);
    if fid ~= -1
        fprintf(fid, 'frame %4d | globalZ=%.2f | med|local-global|=%.2f px | med|peak-global|=%.2f px | med|peak-local|=%.2f px | max|local-global|=%.2f px\n', ...
            f, stats.globalAnchorZ, stats.medianLocalShift, stats.medianPeakVsGlobal, stats.medianPeakVsLocal, stats.maxLocalShift);
    end
end

if fid ~= -1
    fclose(fid);
end
end

function stats = saveAnchorZFrameFigures(anchorPrefix, intImgFrame, flatSlabFrame, ISOSfitFrame, ISOSframe, anchorDebug, dzLow, f, H, Info)
W = size(intImgFrame, 2);
x = 1:W;

globalLine = ISOSfitFrame + dzLow + anchorDebug.globalAnchorZ + 0.5;
localLine = ISOSfitFrame + dzLow + anchorDebug.anchorSmooth(:) + 0.5;
localRawLine = ISOSfitFrame + dzLow + anchorDebug.anchorZ(:) + 0.5;
lowerLine = ISOSfitFrame + dzLow + anchorDebug.lowerBound(:) + 0.5;
upperLine = ISOSfitFrame + dzLow + anchorDebug.upperBound(:) + 0.5;
peakLine = ISOSfitFrame + dzLow + anchorDebug.kSub(:) + 0.5;

stats = struct();
stats.globalAnchorZ = anchorDebug.globalAnchorZ;
stats.medianLocalShift = median(abs(anchorDebug.anchorSmooth(:) - anchorDebug.globalAnchorZ), 'omitnan');
stats.maxLocalShift = max(abs(anchorDebug.anchorSmooth(:) - anchorDebug.globalAnchorZ));
stats.medianPeakVsGlobal = median(abs(anchorDebug.kSub(:) - anchorDebug.globalAnchorZ), 'omitnan');
stats.medianPeakVsLocal = median(abs(anchorDebug.kSub(:) - anchorDebug.anchorSmooth(:)), 'omitnan');

fig = figure('Visible', 'off', 'Position', [100, 100, 1500, 520]);
imagesc(20*log10(intImgFrame + eps), [getStructField(Info,'noiseFloor',0), getStructField(Info,'noiseFloor',0) + getStructField(Info,'dBRange',40)]);
colormap(gca, 'gray'); hold on;
plot(x, globalLine, '--', 'Color', [1.0 0.45 0.0], 'LineWidth', 1.8, 'DisplayName', 'global/common anchorZ');
title(sprintf('Global common anchorZ overlay | frame %d/%d', f, H));
xlabel('A-scan'); ylabel('Depth (px)');
legend('Location', 'northeastoutside');
axis tight; hold off;
exportgraphics(fig, sprintf('%s_anchorZ_global_frame%04d.png', anchorPrefix, f), 'Resolution', 180);
close(fig);

fig = figure('Visible', 'off', 'Position', [100, 100, 1500, 520]);
imagesc(20*log10(intImgFrame + eps), [getStructField(Info,'noiseFloor',0), getStructField(Info,'noiseFloor',0) + getStructField(Info,'dBRange',40)]);
colormap(gca, 'gray'); hold on;
plot(x, localRawLine, '-', 'Color', [0.95 0.55 0.95], 'LineWidth', 0.9, 'DisplayName', 'local raw anchorZ');
plot(x, localLine, '-', 'Color', [0.85 0.0 0.85], 'LineWidth', 1.8, 'DisplayName', 'local smoothed anchorZ');
plot(x, lowerLine, '--', 'Color', [0.1 0.7 0.2], 'LineWidth', 1.0, 'DisplayName', 'local search lower');
plot(x, upperLine, '--', 'Color', [0.1 0.4 0.9], 'LineWidth', 1.0, 'DisplayName', 'local search upper');
title(sprintf('Local anchor/profile overlay | frame %d/%d', f, H));
xlabel('A-scan'); ylabel('Depth (px)');
legend('Location', 'northeastoutside');
axis tight; hold off;
exportgraphics(fig, sprintf('%s_anchorZ_local_frame%04d.png', anchorPrefix, f), 'Resolution', 180);
close(fig);

fig = figure('Visible', 'off', 'Position', [100, 100, 1500, 520]);
imagesc(20*log10(intImgFrame + eps), [getStructField(Info,'noiseFloor',0), getStructField(Info,'noiseFloor',0) + getStructField(Info,'dBRange',40)]);
colormap(gca, 'gray'); hold on;
plot(x, globalLine, '--', 'Color', [1.0 0.45 0.0], 'LineWidth', 1.6, 'DisplayName', 'global/common anchorZ');
plot(x, localLine, '-', 'Color', [0.85 0.0 0.85], 'LineWidth', 1.8, 'DisplayName', 'local anchorZ');
plot(x, peakLine, '-', 'Color', [0.1 0.95 0.95], 'LineWidth', 1.4, 'DisplayName', 'detected peak from local window');
plot(x, ISOSframe, '-', 'Color', [1.0 1.0 0.0], 'LineWidth', 1.8, 'DisplayName', 'final ISOS boundary');
plot(x, ISOSfitFrame, '-', 'Color', [0.2 0.55 1.0], 'LineWidth', 1.0, 'DisplayName', 'RANSAC ISOS fit');
title(sprintf('Boundary impact overlay | frame %d/%d', f, H));
xlabel('A-scan'); ylabel('Depth (px)');
legend('Location', 'northeastoutside');
axis tight; hold off;
exportgraphics(fig, sprintf('%s_anchorZ_boundary_frame%04d.png', anchorPrefix, f), 'Resolution', 180);
close(fig);

fig = figure('Visible', 'off', 'Position', [100, 100, 1500, 900]);
sampleCols = anchorDebug.sampleCols(:).';
colors = lines(numel(sampleCols));

subplot(2,2,1);
imagesc(20*log10(double(flatSlabFrame) + eps));
colormap(gca, 'gray'); hold on;
plot(x, anchorDebug.globalAnchorZ * ones(size(x)), '--', 'Color', [1.0 0.45 0.0], 'LineWidth', 1.6, 'DisplayName', 'global/common anchorZ');
plot(x, anchorDebug.anchorSmooth, '-', 'Color', [0.85 0.0 0.85], 'LineWidth', 1.8, 'DisplayName', 'local anchorZ');
plot(x, anchorDebug.lowerBound, '--', 'Color', [0.1 0.7 0.2], 'LineWidth', 1.0, 'DisplayName', 'lower bound');
plot(x, anchorDebug.upperBound, '--', 'Color', [0.1 0.4 0.9], 'LineWidth', 1.0, 'DisplayName', 'upper bound');
plot(x, anchorDebug.kSub, '-', 'Color', [0.1 0.95 0.95], 'LineWidth', 1.3, 'DisplayName', 'detected peak');
title('Flattened slab anchor decision'); xlabel('A-scan'); ylabel('Slab z');
legend('Location', 'northeastoutside'); axis tight; hold off;

subplot(2,2,2);
zAxis = 1:numel(anchorDebug.gAvg);
plot(anchorDebug.gAvg, zAxis, 'k-', 'LineWidth', 1.8, 'DisplayName', 'frame-average gradient'); hold on;
for i = 1:numel(sampleCols)
    plot(anchorDebug.localProfiles(:,i), zAxis, '-', 'Color', colors(i,:), 'LineWidth', 1.2, 'DisplayName', sprintf('local profile x=%d', sampleCols(i)));
end
xline(getStructField(Info, 'thrEdge', 5), 'k--', 'thrEdge', 'LabelHorizontalAlignment', 'left');
title('Global vs local-area gradient profiles'); xlabel('Gradient'); ylabel('Slab z');
set(gca, 'YDir', 'reverse'); grid on; hold off;

subplot(2,2,3);
plot(x, anchorDebug.globalAnchorZ * ones(size(x)), '--', 'Color', [1.0 0.45 0.0], 'LineWidth', 1.6, 'DisplayName', 'global/common anchorZ'); hold on;
plot(x, anchorDebug.anchorZ, '-', 'Color', [0.95 0.55 0.95], 'LineWidth', 0.9, 'DisplayName', 'local raw anchorZ');
plot(x, anchorDebug.anchorSmooth, '-', 'Color', [0.85 0.0 0.85], 'LineWidth', 1.8, 'DisplayName', 'local smoothed anchorZ');
plot(x, anchorDebug.kSub, '-', 'Color', [0.1 0.95 0.95], 'LineWidth', 1.3, 'DisplayName', 'detected peak');
title(sprintf('Anchor profile shift | med|local-global|=%.2f px', stats.medianLocalShift));
xlabel('A-scan'); ylabel('Slab z'); grid on; legend('Location', 'best'); hold off;

subplot(2,2,4);
plot(x, anchorDebug.anchorSmooth - anchorDebug.globalAnchorZ, '-', 'Color', [0.75 0.1 0.75], 'LineWidth', 1.6, 'DisplayName', 'local - global'); hold on;
plot(x, anchorDebug.kSub - anchorDebug.anchorSmooth, '-', 'Color', [0.1 0.8 0.8], 'LineWidth', 1.2, 'DisplayName', 'peak - local');
yline(0, 'k--');
title(sprintf('Boundary effect | med|peak-local|=%.2f px', stats.medianPeakVsLocal));
xlabel('A-scan'); ylabel('Delta z (px)'); grid on; legend('Location', 'best'); hold off;

sgtitle(sprintf('anchorZ diagnostic | dataset %d | vol %d | subvol %d | frame %d', ...
    getStructField(Info,'datasetId',-1), getStructField(Info,'currentVol',-1), getStructField(Info,'currentSubvol',-1), f), 'FontWeight', 'bold');
exportgraphics(fig, sprintf('%s_anchorZ_profiles_frame%04d.png', anchorPrefix, f), 'Resolution', 180);
close(fig);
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
if isfield(ransacDebug, 'upperRawMatrix') && size(ransacDebug.upperRawMatrix,2) >= f
    plot(1:W, ransacDebug.upperRawMatrix(:,f), '--', 'Color', [0.55 1.0 0.55], 'LineWidth', 1.0);
end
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
legendLabels = {'lower raw upper boundary'};
if isfield(ransacDebug, 'upperRawMatrix') && size(ransacDebug.upperRawMatrix,2) >= f
    plot(1:W, ransacDebug.upperRawMatrix(:,f), '-', 'Color', [0.25 0.9 0.25], 'LineWidth', 1.1);
    legendLabels{end+1} = 'upper raw upper boundary'; %#ok<AGROW>
end
plot(1:W, ISOS_fit(:,f), 'b-', 'LineWidth', 1.2);
legendLabels{end+1} = 'lower poly33 fit'; %#ok<AGROW>
if isfield(ransacDebug, 'upperFitMatrix') && size(ransacDebug.upperFitMatrix,2) >= f
    plot(1:W, ransacDebug.upperFitMatrix(:,f), '--', 'Color', [0.0 0.75 0.0], 'LineWidth', 1.2);
    legendLabels{end+1} = 'upper poly33 fit'; %#ok<AGROW>
end
plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.2);
legendLabels{end+1} = 'final ISOS'; %#ok<AGROW>
signCols = find(signChangeX(:,f));
if ~isempty(signCols)
    plot(signCols, ISOS_pre(signCols,f), 'ko', 'MarkerSize', 4, 'LineWidth', 1.0);
    legendLabels{end+1} = 'sign change'; %#ok<AGROW>
end
title(sprintf('preISOS vs fitted/final | sign changes=%d', nnz(signChangeX(:,f))));
xlabel('A-scan'); ylabel('Depth (px)');
legend(legendLabels, 'Location', 'best');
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
if isfield(ransacDebug, 'upperRawMatrix') && size(ransacDebug.upperRawMatrix,2) >= f
    plot(1:W, ransacDebug.upperRawMatrix(:,f), '--', 'Color', [0.55 1.0 0.55], 'LineWidth', 1.3, 'DisplayName', 'upper-loaf raw upper boundary');
end
plot(1:W, ISOSpreFrame, 'm-', 'LineWidth', 1.8, 'DisplayName', 'preISOS');
plot(1:W, ISOSfitFrame, 'b-', 'LineWidth', 1.8, 'DisplayName', 'RANSAC ISOS fit');
if isfield(ransacDebug, 'upperFitMatrix') && size(ransacDebug.upperFitMatrix,2) >= f
    plot(1:W, ransacDebug.upperFitMatrix(:,f), '--', 'Color', [0.0 0.75 0.0], 'LineWidth', 1.6, 'DisplayName', 'upper-loaf poly33 fit');
end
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

function frameIndices = selectSegmentDebugFrames(varargin)
H = varargin{2};
maxFrames = varargin{3};
frameIndices = unique(max(1, min(H, round(linspace(1, H, maxFrames)))));

if isempty(frameIndices)
    frameIndices = unique(max(1, min(H, round([1, H/2, H]))));
end

frameIndices = sort(frameIndices(:).');
end

function value = getStructField(s, name, defaultValue)
if isfield(s, name)
    value = s.(name);
else
    value = defaultValue;
end
end