function [ILM, NFL, ISOS, debugInfo] = fastILMISOS(intImg, sigma, thrILM, thrNFL, thrISOS, debugOpts)
% FAST, LOOP-FREE (ACROSS A-SCANS) VERSION OF YOUR ILM/NFL/ISOS FINDER
% intImg: L x W x H intensity volume (z,x,frame)
% sigma : scalar or 3-vector for imgaussfilt3
% thrILM, thrNFL, thrISOS: thresholds (defaults similar to your code)

if nargin < 3 || isempty(thrILM),  thrILM  = 0.1; end
if nargin < 4 || isempty(thrNFL),  thrNFL  = 10; end
if nargin < 5 || isempty(thrISOS), thrISOS = 10; end
if nargin < 6 || isempty(debugOpts), debugOpts = struct(); end

debugInfo = struct();

[L, W, H] = size(intImg);
intImgRaw = intImg;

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
searchOffsetSigmaMult = getDebugField(debugOpts, 'searchOffsetSigmaMult', 4);
searchMask3 = z > reshape(NFL + searchOffsetSigmaMult*sigma(1), 1,W,H); 
intImg3 = intImg .* searchMask3;

%% Normalize per A-scan (avoid divide-by-zero)
normDivisor = max(getDebugField(debugOpts, 'normDivisor', 60), eps);
maxA = min(max(intImg3,[],1)/normDivisor,1); % 1 x W x H
intImg3 = intImg3 ./ max(maxA,eps); % implicit expansion

%% ISOS = first positive edge > thrISOS below NFL + shift
[isosSignal, zgrad3, thrISOSUsed, filterInfo] = buildPreISOSFilteredSignal(intImg3, searchMask3, sigma, thrISOS, debugOpts);
if getDebugField(debugOpts, 'robustOn', false)
    [ISOS, robustInfo] = detectPreISOSRobust(zgrad3, NFL, sigma, thrISOSUsed, debugOpts);
    filterInfo.robustInfo = robustInfo;
else
    maskISOS = (zgrad3 > thrISOSUsed);

    z = repmat(reshape(1:(L-1), [],1,1), [1 W H]);
    z(~maskISOS) = Inf;
    ISOS = squeeze(min(z,[],1));
    filterInfo.robustInfo = struct('enabled', false);
end

ISOS = subpixelEdgeCrossing(ISOS, zgrad3, thrISOSUsed, 'up') + sigma(1);

% Fill any missing ISOS (Inf/NaN) smoothly so the plot never breaks
badISOS = ~isfinite(ISOS);
if any(badISOS,'all')
    ISOS = fillMissingSmooth(ISOS, badISOS);
end

if isfield(debugOpts, 'enabled') && debugOpts.enabled
    debugInfo = saveFastILMISOSDebug(intImgRaw, intImg, intImg3, isosSignal, zgrad3, thrISOSUsed, filterInfo, ILM, NFL, ISOS, sigma, debugOpts);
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

function debugInfo = saveFastILMISOSDebug(intImgRaw, intImg, intImg3, isosSignal, zgrad3, thrISOSUsed, filterInfo, ILM, NFL, ISOS, sigma, debugOpts)
[L, W, H] = size(intImg);

if ~isfield(debugOpts, 'maxFrames') || isempty(debugOpts.maxFrames)
    debugOpts.maxFrames = 3;
end
if ~isfield(debugOpts, 'prefix') || isempty(debugOpts.prefix)
    return;
end
if ~isfield(debugOpts, 'noiseFloor') || isempty(debugOpts.noiseFloor)
    debugOpts.noiseFloor = 0;
end
if ~isfield(debugOpts, 'dBRange') || isempty(debugOpts.dBRange)
    debugOpts.dBRange = 40;
end

curvX = nan(W, H);
if W >= 3
    curvX(2:W-1,:) = ISOS(3:end,:) - 2*ISOS(2:end-1,:) + ISOS(1:end-2,:);
end

signChangeX = false(W, H);
if W >= 5
    signChangeLocal = sign(curvX(2:W-2,:)) .* sign(curvX(3:W-1,:)) < 0;
    signChangeX(3:W-1,:) = signChangeLocal;
end

isosDx = [zeros(1,H); diff(ISOS,1,1)];
frameCurv = mean(abs(curvX), 1, 'omitnan');
frameSlope = mean(abs(isosDx), 1, 'omitnan');
frameSignFrac = mean(signChangeX, 1);
frameScore = frameCurv + frameSlope + 25*frameSignFrac;

frameIndices = selectDebugFrames(frameScore, H, debugOpts.maxFrames);

summaryFile = sprintf('%s_preISOS_internal_summary.txt', debugOpts.prefix);
fid = fopen(summaryFile, 'w');
if fid ~= -1
    fprintf(fid, 'fastILMISOS internal summary\n');
    fprintf(fid, 'size(L,W,H) = (%d,%d,%d)\n', L, W, H);
    fprintf(fid, 'robust preISOS path = %d\n', getDebugField(debugOpts, 'robustOn', false));
    fprintf(fid, 'mean|dISOS/dx| = %.4f px\n', mean(frameSlope, 'omitnan'));
    fprintf(fid, 'mean|d2ISOS/dx2| = %.4f px\n', mean(frameCurv, 'omitnan'));
    fprintf(fid, 'mean sign-change fraction = %.4f\n', mean(frameSignFrac, 'omitnan'));
    fprintf(fid, 'selected debug frames = %s\n', mat2str(frameIndices));
    fclose(fid);
end

fprintf('  preISOS internal debug: mean|dISOS/dx|=%.3f px, mean|d2ISOS/dx2|=%.3f px, sign-change frac=%.4f\n', ...
    mean(frameSlope, 'omitnan'), mean(frameCurv, 'omitnan'), mean(frameSignFrac, 'omitnan'));

signalDump = savePreISOSSignalDump(intImgRaw, intImg, intImg3, isosSignal, zgrad3, NFL, ISOS, sigma, frameIndices, debugOpts);

for i = 1:numel(frameIndices)
    f = frameIndices(i);
    fig = figure('Visible', 'off', 'Position', [100, 100, 1400, 900]);

    subplot(2,2,1);
    imagesc(20*log10(intImg(:,:,f) + eps), [debugOpts.noiseFloor, debugOpts.noiseFloor + debugOpts.dBRange]);
    colormap(gca, 'gray'); hold on;
    plot(1:W, ILM(:,f), 'r-', 'LineWidth', 1.2);
    plot(1:W, NFL(:,f), 'g-', 'LineWidth', 1.2);
    plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.4);
    title(sprintf('Denoised intensity | frame %d/%d', f, H));
    xlabel('A-scan'); ylabel('Depth (px)');
    axis tight; hold off;

    subplot(2,2,2);
    imagesc(isosSignal(:,:,f));
    colormap(gca, 'gray'); hold on;
    plot(1:W, NFL(:,f), 'g-', 'LineWidth', 1.2);
    plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.4);
    title('Filtered preISOS search signal below NFL');
    xlabel('A-scan'); ylabel('Depth (px)');
    axis tight; hold off;

    subplot(2,2,3);
    imagesc(zgrad3(:,:,f), [0 max(thrISOSUsed, prctile(zgrad3(:,:,f), 99, 'all'))]);
    colormap(gca, 'gray'); hold on;
    plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.4);
    signCols = find(signChangeX(:,f));
    if ~isempty(signCols)
        plot(signCols, ISOS(signCols,f), 'mo', 'MarkerSize', 4, 'LineWidth', 1.0);
    end
    title(sprintf('Positive-edge map used for preISOS | thr=%.2f', thrISOSUsed));
    xlabel('A-scan'); ylabel('Depth (px)');
    axis tight; hold off;

    subplot(2,2,4);
    yyaxis left;
    plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.5); hold on;
    plot(1:W, isosDx(:,f), 'b-', 'LineWidth', 1.0);
    yyaxis right;
    plot(1:W, curvX(:,f), 'm-', 'LineWidth', 1.0);
    if ~isempty(signCols)
        plot(signCols, curvX(signCols,f), 'ko', 'MarkerSize', 4, 'LineWidth', 1.0);
    end
    title(sprintf('ISOS trace / slope / curvature | sign changes=%d', nnz(signChangeX(:,f))));
    xlabel('A-scan');
    grid on; hold off;

    sgtitle(sprintf('preISOS internal debug | dataset %d | vol %d | subvol %d | frame %d', ...
        getDebugField(debugOpts, 'datasetId', -1), getDebugField(debugOpts, 'vol', -1), ...
        getDebugField(debugOpts, 'subvol', -1), f), 'FontWeight', 'bold');

    outputFile = sprintf('%s_preISOS_internal_frame%04d.png', debugOpts.prefix, f);
    exportgraphics(fig, outputFile, 'Resolution', 150);
    close(fig);
end

debugInfo = struct();
debugInfo.frameIndices = frameIndices;
debugInfo.frameScore = frameScore;
debugInfo.frameSlope = frameSlope;
debugInfo.frameCurv = frameCurv;
debugInfo.frameSignFrac = frameSignFrac;
debugInfo.curvX = curvX;
debugInfo.signChangeX = signChangeX;
debugInfo.filterInfo = filterInfo;
debugInfo.thrISOSUsed = thrISOSUsed;
debugInfo.signalDump = signalDump;
end

function signalDump = savePreISOSSignalDump(intImgRaw, intImgDenoised, intImg3, isosSignal, zgrad3, NFL, ISOS, sigma, frameIndices, debugOpts)
signalDump = struct();

if ~getDebugField(debugOpts, 'signalDumpOn', false)
    return;
end

if isempty(frameIndices)
    return;
end

dumpFrameCount = min(numel(frameIndices), max(1, getDebugField(debugOpts, 'signalDumpMaxFrames', min(numel(frameIndices), 6))));
dumpFrames = frameIndices(1:dumpFrameCount);
dumpPadPx = max(4, round(getDebugField(debugOpts, 'signalDumpPadPx', max(8, 6*sigma(1)))));

segDebugDir = getDebugField(debugOpts, 'segDebugDir', '');
prefix = getDebugField(debugOpts, 'prefix', '');
if isempty(segDebugDir)
    segDebugDir = fileparts(prefix);
end
if isempty(segDebugDir)
    return;
end

dumpDir = fullfile(segDebugDir, 'preISOS_signal_dump');
if ~exist(dumpDir, 'dir')
    mkdir(dumpDir);
end

[~, prefixName] = fileparts(prefix);
if isempty(prefixName)
    prefixName = 'preISOS';
end

[L, W, ~] = size(intImgDenoised);
nflBase = max(1, floor(NFL(:, dumpFrames)));
searchStart = max(1, ceil(NFL(:, dumpFrames) + 4*sigma(1)));
searchEnd = min(L, ceil(max(ISOS(:, dumpFrames), NFL(:, dumpFrames) + 4*sigma(1)) + dumpPadPx));
maxRelDepth = max(searchEnd(:) - nflBase(:), [], 'omitnan');
if ~isfinite(maxRelDepth) || isempty(maxRelDepth)
    maxRelDepth = dumpPadPx;
end
relZ = (0:maxRelDepth).';

frameDumps = repmat(struct( ...
    'frameIndex', [], ...
    'relZ', [], ...
    'rawIntensity', [], ...
    'denoisedIntensity', [], ...
    'searchIntensity', [], ...
    'filteredSignal', [], ...
    'positiveEdgeMetric', [], ...
    'searchMask', [], ...
    'nflAbs', [], ...
    'isosAbs', [], ...
    'isosRel', [], ...
    'searchStartAbs', [], ...
    'searchEndAbs', []), 1, dumpFrameCount);

for i = 1:dumpFrameCount
    f = dumpFrames(i);
    nflAbs = nflBase(:, i);
    isosAbs = ISOS(:, f);
    searchStartAbs = searchStart(:, i);
    searchEndAbs = searchEnd(:, i);

    rawAligned = nan(numel(relZ), W);
    denoisedAligned = nan(numel(relZ), W);
    searchAligned = nan(numel(relZ), W);
    filteredAligned = nan(numel(relZ), W);
    gradAligned = nan(numel(relZ), W);
    searchMask = false(numel(relZ), W);

    for x = 1:W
        zAbs = nflAbs(x) + relZ;
        valid = zAbs >= 1 & zAbs <= L & zAbs <= searchEndAbs(x);
        if any(valid)
            rawAligned(valid, x) = intImgRaw(zAbs(valid), x, f);
            denoisedAligned(valid, x) = intImgDenoised(zAbs(valid), x, f);
            searchAligned(valid, x) = intImg3(zAbs(valid), x, f);
            filteredAligned(valid, x) = isosSignal(zAbs(valid), x, f);
            searchMask(valid, x) = zAbs(valid) >= searchStartAbs(x);
        end

        validGrad = zAbs >= 1 & zAbs <= (L-1) & zAbs <= searchEndAbs(x);
        if any(validGrad)
            gradAligned(validGrad, x) = zgrad3(zAbs(validGrad), x, f);
        end
    end

    frameDumps(i).frameIndex = f;
    frameDumps(i).relZ = relZ;
    frameDumps(i).rawIntensity = rawAligned;
    frameDumps(i).denoisedIntensity = denoisedAligned;
    frameDumps(i).searchIntensity = searchAligned;
    frameDumps(i).filteredSignal = filteredAligned;
    frameDumps(i).positiveEdgeMetric = gradAligned;
    frameDumps(i).searchMask = searchMask;
    frameDumps(i).nflAbs = nflAbs;
    frameDumps(i).isosAbs = isosAbs;
    frameDumps(i).isosRel = isosAbs - nflAbs;
    frameDumps(i).searchStartAbs = searchStartAbs;
    frameDumps(i).searchEndAbs = searchEndAbs;
end

signalDump = struct();
signalDump.datasetId = getDebugField(debugOpts, 'datasetId', -1);
signalDump.vol = getDebugField(debugOpts, 'vol', -1);
signalDump.subvol = getDebugField(debugOpts, 'subvol', -1);
signalDump.frames = dumpFrames;
signalDump.relZ = relZ;
signalDump.dumpPadPx = dumpPadPx;
signalDump.sigma = sigma;
signalDump.frameDumps = frameDumps;

matFile = fullfile(dumpDir, sprintf('%s_preISOS_signal_dump.mat', prefixName));
save(matFile, 'signalDump', '-v7.3');

summaryFile = fullfile(dumpDir, sprintf('%s_preISOS_signal_dump_summary.txt', prefixName));
fid = fopen(summaryFile, 'w');
if fid ~= -1
    fprintf(fid, 'preISOS targeted signal dump\n');
    fprintf(fid, 'dataset=%d vol=%d subvol=%d\n', signalDump.datasetId, signalDump.vol, signalDump.subvol);
    fprintf(fid, 'frames=%s\n', mat2str(signalDump.frames));
    fprintf(fid, 'relZ range = [%d, %d] px from NFL posterior boundary\n', relZ(1), relZ(end));
    fprintf(fid, 'search start = NFL + 4*sigmaZ, dump end = max(ISOS, search start) + %d px\n\n', dumpPadPx);
    for i = 1:numel(frameDumps)
        fd = frameDumps(i);
        rawColMax = max(fd.rawIntensity, [], 1);
        denColMax = max(fd.denoisedIntensity, [], 1);
        searchColMax = max(fd.searchIntensity, [], 1);
        filtColMax = max(fd.filteredSignal, [], 1);
        rawColMax(~isfinite(rawColMax)) = NaN;
        denColMax(~isfinite(denColMax)) = NaN;
        searchColMax(~isfinite(searchColMax)) = NaN;
        filtColMax(~isfinite(filtColMax)) = NaN;
        fprintf(fid, 'frame %4d | median(ISOS-NFL)=%.2f px | p95(ISOS-NFL)=%.2f px | median raw max=%.2f | median denoised max=%.2f | median search max=%.2f | median filtered max=%.2f\n', ...
            fd.frameIndex, median(fd.isosRel, 'omitnan'), prctile(fd.isosRel, 95), ...
            median(rawColMax, 'omitnan'), ...
            median(denColMax, 'omitnan'), ...
            median(searchColMax, 'omitnan'), ...
            median(filtColMax, 'omitnan'));
    end
    fclose(fid);
end

fprintf('  preISOS signal dump saved: %s (%d frames)\n', matFile, numel(dumpFrames));
end

function [isosSignal, zgrad3, thrISOSUsed, filterInfo] = buildPreISOSFilteredSignal(intImg3, searchMask3, sigma, thrISOS, debugOpts)
[L, ~, ~] = size(intImg3);

filterInfo = struct('filterOn', false, 'depthProfile', [], 'equalizationGain', [], 'thrISOSUsed', thrISOS);
isosSignal = intImg3;

if ~getDebugField(debugOpts, 'filterOn', false)
    zgrad3 = diff(intImg3,1,1) .* intImg3(1:L-1,:,:);
    thrISOSUsed = thrISOS;
    return;
end

profileSpan = max(5, 2*floor(getDebugField(debugOpts, 'filterProfileSpan', 41)/2) + 1);
localSpan = max(5, 2*floor(getDebugField(debugOpts, 'filterLocalSpan', 17)/2) + 1);
gainCap = max(1, getDebugField(debugOpts, 'filterGainCap', 2.5));
edgeSigma = max(0.5, getDebugField(debugOpts, 'filterEdgeSigma', max(0.8, sigma(1)/2)));
edgeMADmult = max(0.5, getDebugField(debugOpts, 'filterEdgeMADmult', 2.5));
minEdgeThr = getDebugField(debugOpts, 'filterMinEdgeThr', 0.75);

searchData = intImg3;
searchData(~searchMask3) = NaN;

depthProfile = mean(searchData, [2 3], 'omitnan');
depthProfile = reshape(depthProfile, [L 1]);
if any(isfinite(depthProfile))
    depthProfile = fillmissing(depthProfile, 'nearest');
    depthProfile = movmean(depthProfile, profileSpan, 'omitnan', 'Endpoints', 'shrink');
else
    depthProfile = ones(L, 1);
end

targetLevel = median(depthProfile(isfinite(depthProfile) & depthProfile > 0), 'omitnan');
if ~isfinite(targetLevel) || targetLevel <= 0
    targetLevel = 1;
end

equalizationGain = targetLevel ./ max(depthProfile, eps);
equalizationGain = min(max(equalizationGain, 1/gainCap), gainCap);

equalized = intImg3 .* reshape(equalizationGain, [L 1 1]);
localMean = movmean(equalized, localSpan, 1, 'omitnan', 'Endpoints', 'shrink');
localVar = movmean((equalized - localMean).^2, localSpan, 1, 'omitnan', 'Endpoints', 'shrink');
localStd = sqrt(max(localVar, eps));

isosSignal = (equalized - localMean) ./ (localStd + eps);
isosSignal(~searchMask3) = 0;
isosSignal = convn(isosSignal, reshape(gaussianKernel1D(edgeSigma), [], 1, 1), 'same');
isosSignal(~searchMask3) = 0;

zgrad3 = max(diff(isosSignal,1,1), 0);
validGradMask = searchMask3(1:end-1,:,:) & searchMask3(2:end,:,:);
gradVals = zgrad3(validGradMask);
gradVals = gradVals(isfinite(gradVals));
if isempty(gradVals)
    thrISOSUsed = thrISOS;
else
    gradMed = median(gradVals, 'omitnan');
    gradMad = 1.4826 * median(abs(gradVals - gradMed), 'omitnan');
    thrISOSUsed = max(minEdgeThr, gradMed + edgeMADmult * max(gradMad, eps));
end

filterInfo.filterOn = true;
filterInfo.profileSpan = profileSpan;
filterInfo.localSpan = localSpan;
filterInfo.gainCap = gainCap;
filterInfo.edgeSigma = edgeSigma;
filterInfo.edgeMADmult = edgeMADmult;
filterInfo.minEdgeThr = minEdgeThr;
filterInfo.depthProfile = depthProfile;
filterInfo.equalizationGain = equalizationGain;
filterInfo.thrISOSUsed = thrISOSUsed;
end

function k = gaussianKernel1D(sigma)
radius = max(1, ceil(3*sigma));
t = (-radius:radius).';
k = exp(-(t.^2) / (2*sigma^2));
k = k / sum(k);
end

function [ISOS, robustInfo] = detectPreISOSRobust(zgrad3, NFL, sigma, thrISOSUsed, debugOpts)
[Lg, W, H] = size(zgrad3);

topK = max(2, round(getDebugField(debugOpts, 'robustTopK', 4)));
priorKernel = max(5, 2*floor(getDebugField(debugOpts, 'robustPriorKernel', 31)/2) + 1);
maxStep = max(1, round(getDebugField(debugOpts, 'robustMaxStepPx', 4)));
lambdaTrans = getDebugField(debugOpts, 'robustTransitionWeight', 0.35);
lambdaPrior = getDebugField(debugOpts, 'robustPriorWeight', 0.20);
lambdaDepth = getDebugField(debugOpts, 'robustDepthBias', 0.05);

ISOS = nan(W, H);
framePrior = nan(W, H);
frameRaw = nan(W, H);
frameScore = nan(W, H);

for f = 1:H
    scoreFrame = double(zgrad3(:,:,f));
    scoreScale = prctile(scoreFrame(scoreFrame > 0), 99);
    if ~isfinite(scoreScale) || scoreScale <= 0
        scoreScale = max(scoreFrame(:));
    end
    if ~isfinite(scoreScale) || scoreScale <= 0
        scoreScale = 1;
    end

    candidateZ = cell(1, W);
    candidateScore = cell(1, W);
    priorRaw = nan(W, 1);

    startZ = max(2, ceil(NFL(:,f) + 4*sigma(1)));
    startZ = min(startZ, Lg-1);

    for x = 1:W
        seg = scoreFrame(startZ(x):Lg-1, x);
        if isempty(seg)
            seg = scoreFrame(max(2, Lg-1), x);
        end

        if numel(seg) >= 3
            d1 = diff(seg);
            peakMask = [false; d1(1:end-1) > 0 & d1(2:end) < 0; false];
            locs = find(peakMask);
        else
            locs = [];
        end

        if isempty(locs)
            [mx, imx] = max(seg);
            locs = imx;
            vals = mx;
        else
            vals = seg(locs);
        end

        firstStrong = find(seg > thrISOSUsed, 1, 'first');
        if isempty(firstStrong)
            firstStrong = locs(1);
        end

        [~, ord] = sort(vals, 'descend');
        locs = locs(ord);
        locs = unique([firstStrong; locs(:)], 'stable');
        locs = locs(1:min(topK, numel(locs)));

        zCand = startZ(x) - 1 + locs;
        zCand = min(max(zCand(:), 2), Lg-1);
        sCand = scoreFrame(zCand, x);

        candidateZ{x} = zCand;
        candidateScore{x} = sCand(:);
        priorRaw(x) = zCand(1);
    end

    priorRaw = fillmissing(priorRaw, 'nearest');
    priorSmooth = movmedian(priorRaw, priorKernel, 'omitnan', 'Endpoints', 'shrink');

    dp = cell(1, W);
    back = cell(1, W);
    unary = cell(1, W);

    for x = 1:W
        zCand = candidateZ{x};
        sCand = candidateScore{x} / scoreScale;
        depthPenalty = lambdaDepth * max(0, zCand - startZ(x)) / max(4*sigma(1), eps);
        priorPenalty = lambdaPrior * abs(zCand - priorSmooth(x)) / max(maxStep, 1);
        unary{x} = -sCand + depthPenalty + priorPenalty;

        if x == 1
            dp{x} = unary{x};
            back{x} = ones(size(unary{x}));
            continue;
        end

        prevZ = candidateZ{x-1};
        prevDp = dp{x-1};
        curDp = inf(size(unary{x}));
        curBack = ones(size(unary{x}));

        for i = 1:numel(zCand)
            trans = lambdaTrans * abs(zCand(i) - prevZ);
            trans(abs(zCand(i) - prevZ) > maxStep) = inf;
            [bestCost, bestIdx] = min(prevDp + trans);
            if ~isfinite(bestCost)
                trans = lambdaTrans * abs(zCand(i) - prevZ);
                [bestCost, bestIdx] = min(prevDp + trans);
            end
            curDp(i) = unary{x}(i) + bestCost;
            curBack(i) = bestIdx;
        end

        dp{x} = curDp;
        back{x} = curBack;
    end

    pathIdx = ones(W, 1);
    [~, pathIdx(W)] = min(dp{W});
    for x = W-1:-1:1
        pathIdx(x) = back{x+1}(pathIdx(x+1));
    end

    zPath = nan(W, 1);
    sPath = nan(W, 1);
    for x = 1:W
        zPath(x) = candidateZ{x}(pathIdx(x));
        sPath(x) = candidateScore{x}(pathIdx(x));
    end

    zPath = movmedian(zPath, 5, 'omitnan', 'Endpoints', 'shrink');
    ISOS(:,f) = zPath;
    framePrior(:,f) = priorSmooth;
    frameRaw(:,f) = priorRaw;
    frameScore(:,f) = sPath;
end

robustInfo = struct();
robustInfo.enabled = true;
robustInfo.topK = topK;
robustInfo.priorKernel = priorKernel;
robustInfo.maxStep = maxStep;
robustInfo.transitionWeight = lambdaTrans;
robustInfo.priorWeight = lambdaPrior;
robustInfo.depthBias = lambdaDepth;
robustInfo.priorRaw = frameRaw;
robustInfo.priorSmooth = framePrior;
robustInfo.pathScore = frameScore;
end

function frameIndices = selectDebugFrames(frameScore, H, maxFrames)
if H <= 0
    frameIndices = [];
    return;
end

baseFrames = unique(max(1, min(H, round([1, H/2, H]))));
[~, order] = sort(frameScore(:), 'descend');
rankedFrames = order(:).';

frameIndices = [];
for idx = [rankedFrames, baseFrames]
    if isempty(idx) || ~isfinite(idx)
        continue;
    end
    if ~ismember(idx, frameIndices)
        frameIndices(end+1) = idx; %#ok<AGROW>
    end
    if numel(frameIndices) >= maxFrames
        break;
    end
end

if isempty(frameIndices)
    frameIndices = baseFrames(1:min(numel(baseFrames), maxFrames));
end

frameIndices = sort(frameIndices);
end

function value = getDebugField(s, name, defaultValue)
if isfield(s, name)
    value = s.(name);
else
    value = defaultValue;
end
end