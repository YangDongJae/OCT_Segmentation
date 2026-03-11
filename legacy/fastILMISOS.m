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

if isfield(debugOpts, 'enabled') && debugOpts.enabled
    debugInfo = saveFastILMISOSDebug(intImg, intImg3, zgrad3, ILM, NFL, ISOS, debugOpts);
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

function debugInfo = saveFastILMISOSDebug(intImg, intImg3, zgrad3, ILM, NFL, ISOS, debugOpts)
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
    fprintf(fid, 'mean|dISOS/dx| = %.4f px\n', mean(frameSlope, 'omitnan'));
    fprintf(fid, 'mean|d2ISOS/dx2| = %.4f px\n', mean(frameCurv, 'omitnan'));
    fprintf(fid, 'mean sign-change fraction = %.4f\n', mean(frameSignFrac, 'omitnan'));
    fprintf(fid, 'selected debug frames = %s\n', mat2str(frameIndices));
    fclose(fid);
end

fprintf('  preISOS internal debug: mean|dISOS/dx|=%.3f px, mean|d2ISOS/dx2|=%.3f px, sign-change frac=%.4f\n', ...
    mean(frameSlope, 'omitnan'), mean(frameCurv, 'omitnan'), mean(frameSignFrac, 'omitnan'));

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
    imagesc(20*log10(intImg3(:,:,f) + eps), [debugOpts.noiseFloor, debugOpts.noiseFloor + debugOpts.dBRange]);
    colormap(gca, 'gray'); hold on;
    plot(1:W, NFL(:,f), 'g-', 'LineWidth', 1.2);
    plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.4);
    title('ISOS search volume below NFL');
    xlabel('A-scan'); ylabel('Depth (px)');
    axis tight; hold off;

    subplot(2,2,3);
    imagesc(zgrad3(:,:,f), [0 max(10, prctile(zgrad3(:,:,f), 99, 'all'))]);
    colormap(gca, 'gray'); hold on;
    plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.4);
    signCols = find(signChangeX(:,f));
    if ~isempty(signCols)
        plot(signCols, ISOS(signCols,f), 'mo', 'MarkerSize', 4, 'LineWidth', 1.0);
    end
    title('Positive-edge map used for preISOS');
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