function [upperRawTop, upperFit, lowerRawTop, lowerFit, clusterDebugInfo, ransacDebug] = clusterTwoLoafRansac(intImg, Info)
%CLUSTERTWOLOAFRANSAC Extract upper/lower loaf top boundaries and fit poly33 surfaces.
%   The brightest k-means cluster is split into upper/lower loaf masks per
%   frame. Each loaf's upper boundary is then fit with a poly33 RANSAC
%   surface across the full subvolume.

[~, W, H] = size(intImg);
numClusters = getStructField(Info, 'preISOSClusterNumClusters', 4);
minArea = max(1, round(getStructField(Info, 'preISOSClusterMinArea', 150)));
closeKernel = sanitizeKernel(getStructField(Info, 'preISOSClusterMorphClose', [9 25]));
openKernel = sanitizeKernel(getStructField(Info, 'preISOSClusterMorphOpen', [5 9]));

upperRawTopMatrix = nan(H, W);
lowerRawTopMatrix = nan(H, W);
upperRawBottomMatrix = nan(H, W);
lowerRawBottomMatrix = nan(H, W);
upperValidMatrix = false(H, W);
lowerValidMatrix = false(H, W);
frameLabels = cell(1, H);
frameCentroids = cell(1, H);
frameTargetLabel = nan(1, H);
frameSplitInfo = cell(1, H);

for f = 1:H
    imgLog = 10 * log10(double(intImg(:,:,f)) + eps);
    imgNorm = normalizeBscanForCluster(imgLog);
    [clusterMask, labelMap, centroids, targetLabel] = clusterBrightRegion(imgNorm, numClusters);
    clusterMask = refineClusterMask(clusterMask, minArea, closeKernel, openKernel);
    [upperMask, lowerMask, splitInfo] = splitTwoLoafMask(clusterMask);
    [upperRawTopCurve, upperRawBottomCurve, upperValidCols] = extractBoundaryExtents(upperMask, W);
    [lowerRawTopCurve, lowerRawBottomCurve, lowerValidCols] = extractBoundaryExtents(lowerMask, W);

    upperRawTopMatrix(f,:) = upperRawTopCurve;
    lowerRawTopMatrix(f,:) = lowerRawTopCurve;
    upperRawBottomMatrix(f,:) = upperRawBottomCurve;
    lowerRawBottomMatrix(f,:) = lowerRawBottomCurve;
    upperValidMatrix(f,:) = upperValidCols;
    lowerValidMatrix(f,:) = lowerValidCols;
    frameLabels{f} = labelMap;
    frameCentroids{f} = centroids;
    frameTargetLabel(f) = targetLabel;
    frameSplitInfo{f} = splitInfo;
end

[upperModel, upperDebug] = fitTopBoundaryRansacPoly33(upperRawTopMatrix, upperValidMatrix, Info, 'upper-loaf');
[lowerModel, lowerDebug] = fitTopBoundaryRansacPoly33(lowerRawTopMatrix, lowerValidMatrix, Info, 'lower-loaf');

upperFit = nan(W, H);
lowerFit = nan(W, H);
if upperModel.isValid
    for f = 1:H
        upperFit(:,f) = evaluateTopBoundaryModel(upperModel, W, f, H).';
    end
end
if lowerModel.isValid
    for f = 1:H
        lowerFit(:,f) = evaluateTopBoundaryModel(lowerModel, W, f, H).';
    end
end

upperRawTop = upperRawTopMatrix.';
lowerRawTop = lowerRawTopMatrix.';
upperResidualMap = abs(upperRawTop - upperFit);
lowerResidualMap = abs(lowerRawTop - lowerFit);
frameScore = mean(lowerResidualMap, 1, 'omitnan') + 0.25 * mean(upperResidualMap, 1, 'omitnan');
frameIndices = selectRepresentativeFrames(frameScore, H, getStructField(Info, 'preISOSDebugMaxFrames', 3));

clusterDebugInfo = struct();
clusterDebugInfo.method = 'cluster4-intensity-two-loaf-ransac-poly33';
clusterDebugInfo.upperRawTop = upperRawTop;
clusterDebugInfo.upperFit = upperFit;
clusterDebugInfo.lowerRawTop = lowerRawTop;
clusterDebugInfo.lowerFit = lowerFit;
clusterDebugInfo.upperRawBottom = upperRawBottomMatrix.';
clusterDebugInfo.lowerRawBottom = lowerRawBottomMatrix.';
clusterDebugInfo.upperValidMask = upperValidMatrix.';
clusterDebugInfo.lowerValidMask = lowerValidMatrix.';
clusterDebugInfo.upperResidualMap = upperResidualMap;
clusterDebugInfo.lowerResidualMap = lowerResidualMap;
clusterDebugInfo.frameLabels = {frameLabels};
clusterDebugInfo.frameCentroids = {frameCentroids};
clusterDebugInfo.frameTargetLabel = frameTargetLabel;
clusterDebugInfo.frameSplitInfo = {frameSplitInfo};
clusterDebugInfo.frameIndices = frameIndices;
clusterDebugInfo.upperModel = upperModel;
clusterDebugInfo.lowerModel = lowerModel;

ransacDebug = lowerDebug;
ransacDebug.mode = 'two-loaf-ransac-poly33';
ransacDebug.upper = upperDebug;
ransacDebug.lower = lowerDebug;
ransacDebug.upperRawMatrix = upperRawTop;
ransacDebug.upperFitMatrix = upperFit;
ransacDebug.lowerRawMatrix = lowerRawTop;
ransacDebug.lowerFitMatrix = lowerFit;
ransacDebug.upperResidualMap = upperResidualMap;
ransacDebug.lowerResidualMap = lowerResidualMap;
end

function imgNorm = normalizeBscanForCluster(imgLog)
lo = prctile(imgLog(:), 5);
hi = prctile(imgLog(:), 99.5);
if hi <= lo
    hi = lo + 1;
end
imgNorm = (imgLog - lo) / (hi - lo);
imgNorm = min(max(imgNorm, 0), 1);
imgNorm = smoothdata(imgNorm, 1, 'gaussian', 7);
imgNorm = smoothdata(imgNorm, 2, 'gaussian', 9);
end

function [clusterMask, labelMap, centroids, targetLabel] = clusterBrightRegion(imgNorm, numClusters)
pixels = imgNorm(:);
features = pixels;

if exist('kmeans', 'file') == 2
    [labels, centroids] = kmeans(features, numClusters, ...
        'Replicates', 4, 'MaxIter', 300, 'Start', 'plus', 'Display', 'off');
else
    edges = quantile(pixels, linspace(0, 1, numClusters + 1));
    edges(1) = -inf;
    edges(end) = inf;
    labels = discretize(pixels, edges);
    centroids = zeros(numClusters, 1);
    for i = 1:numClusters
        centroids(i,1) = mean(pixels(labels == i), 'omitnan');
    end
end

labelMap = reshape(labels, size(imgNorm));
targetLabel = argmax(centroids(:,1));
clusterMask = labelMap == targetLabel;
end

function mask = refineClusterMask(mask, minArea, closeKernel, openKernel)
mask = bwareaopen(mask, minArea);
mask = imclose(mask, strel('rectangle', closeKernel));
mask = imfill(mask, 'holes');
mask = imopen(mask, strel('rectangle', openKernel));
mask = imfill(mask, 'holes');
end

function [upperMask, lowerMask, splitInfo] = splitTwoLoafMask(clusterMask)
upperMask = false(size(clusterMask));
lowerMask = false(size(clusterMask));

cc = bwconncomp(clusterMask);
splitInfo = struct('mode', 'empty', 'separatorRow', nan, 'componentAreas', [], 'componentCentroidsY', []);
if cc.NumObjects == 0
    return;
end

stats = regionprops(cc, 'Area', 'Centroid');
areas = [stats.Area];
centroidsY = arrayfun(@(s) s.Centroid(2), stats);
splitInfo.componentAreas = areas;
splitInfo.componentCentroidsY = centroidsY;

if cc.NumObjects >= 2
    [~, order] = sort(areas, 'descend');
    topIdx = order(1:min(2, numel(order)));
    [~, depthOrder] = sort(centroidsY(topIdx), 'ascend');
    upperComponent = topIdx(depthOrder(1));
    lowerComponent = topIdx(depthOrder(end));
    upperMask(cc.PixelIdxList{upperComponent}) = true;
    lowerMask(cc.PixelIdxList{lowerComponent}) = true;
    splitInfo.mode = 'components';
    return;
end

rowProfile = sum(clusterMask, 2);
rowProfileSmooth = smoothdata(rowProfile, 'gaussian', pickProfileWindow(numel(rowProfile)));
peakRows = localPeakRows(rowProfileSmooth);
if numel(peakRows) >= 2
    peakRows = sort(peakRows(:));
    [~, peakStrengthOrder] = sort(rowProfileSmooth(peakRows), 'descend');
    peakRows = sort(peakRows(peakStrengthOrder(1:2)));
    separatorCandidates = peakRows(1):peakRows(2);
    [~, localMinIdx] = min(rowProfileSmooth(separatorCandidates));
    separatorRow = separatorCandidates(localMinIdx);
else
    rowIdx = find(any(clusterMask, 2));
    separatorRow = round(mean(rowIdx));
end

upperMask(1:separatorRow, :) = clusterMask(1:separatorRow, :);
lowerMask(separatorRow+1:end, :) = clusterMask(separatorRow+1:end, :);
upperMask = bwareaopen(upperMask, 50);
lowerMask = bwareaopen(lowerMask, 50);
splitInfo.mode = 'profile-split';
splitInfo.separatorRow = separatorRow;
end

function [topCurve, bottomCurve, validCols] = extractBoundaryExtents(mask, numCols)
topCurve = nan(1, numCols);
bottomCurve = nan(1, numCols);
validCols = false(1, numCols);
for x = 1:numCols
    rows = find(mask(:,x));
    if ~isempty(rows)
        topCurve(x) = rows(1);
        bottomCurve(x) = rows(end);
        validCols(x) = true;
    end
end
end

function [ransacModel, debugInfo] = fitTopBoundaryRansacPoly33(rawTopMatrix, validMaskMatrix, Info, label)
[numFrames, numCols] = size(rawTopMatrix);
[frameGrid, colGrid] = ndgrid(1:numFrames, 1:numCols);
valid = validMaskMatrix & isfinite(rawTopMatrix);

x = normalizeCoordinate(colGrid(valid), numCols);
y = normalizeCoordinate(frameGrid(valid), numFrames);
z = rawTopMatrix(valid);

sampleCol = colGrid(valid);
sampleFrame = frameGrid(valid);

sampleSize = size(poly33DesignMatrix(zeros(10,1), zeros(10,1)), 2);
ransacModel = struct( ...
    'coefficients', [], ...
    'residualThreshold', getStructField(Info, 'preISOSClusterRansacResidualThrPx', 5), ...
    'sampleSize', sampleSize, ...
    'iterations', round(getStructField(Info, 'preISOSClusterRansacMaxIter', 200)), ...
    'fitPointCount', 0, ...
    'totalPointCount', numel(z), ...
    'inlierCount', 0, ...
    'inlierRatio', 0, ...
    'medianResidual', nan, ...
    'numFrames', numFrames, ...
    'numCols', numCols, ...
    'isValid', false, ...
    'label', label);

debugInfo = struct();
debugInfo.mode = sprintf('%s-ransac-poly33', label);
debugInfo.sampleXi = [];
debugInfo.sampleYi = [];
debugInfo.sampleZ = [];
debugInfo.seedXi = [];
debugInfo.seedYi = [];
debugInfo.seedZ = [];
debugInfo.inlierXi = [];
debugInfo.inlierYi = [];
debugInfo.inlierZ = [];
debugInfo.outlierXi = [];
debugInfo.outlierYi = [];
debugInfo.outlierZ = [];
debugInfo.inlierTol = ransacModel.residualThreshold;
debugInfo.model = ransacModel;

if numel(z) < sampleSize
    return;
end

maxPoints = min(round(getStructField(Info, 'preISOSClusterRansacMaxPoints', 30000)), numel(z));
if numel(z) > maxPoints
    sampleIdx = randperm(numel(z), maxPoints);
    xFit = x(sampleIdx);
    yFit = y(sampleIdx);
    zFit = z(sampleIdx);
else
    sampleIdx = (1:numel(z)).';
    xFit = x;
    yFit = y;
    zFit = z;
end

A = poly33DesignMatrix(xFit, yFit);
iterations = ransacModel.iterations;
residualThreshold = ransacModel.residualThreshold;

bestInlierMask = false(size(zFit));
bestScore = -inf;
bestMedianResidual = inf;

for iter = 1:iterations
    if numel(zFit) < sampleSize
        break;
    end
    idx = randperm(numel(zFit), sampleSize);
    As = A(idx, :);
    zs = zFit(idx);
    if rank(As) < sampleSize
        continue;
    end
    coeffs = As \ zs;
    residuals = abs(A * coeffs - zFit);
    inlierMask = residuals < residualThreshold;
    inlierCount = nnz(inlierMask);
    if inlierCount == 0
        continue;
    end
    medianResidual = median(residuals(inlierMask), 'omitnan');
    if inlierCount > bestScore || (inlierCount == bestScore && medianResidual < bestMedianResidual)
        bestScore = inlierCount;
        bestMedianResidual = medianResidual;
        bestInlierMask = inlierMask;
    end
end

if nnz(bestInlierMask) < sampleSize
    bestInlierMask = true(size(zFit));
end

finalCoeffs = A(bestInlierMask, :) \ zFit(bestInlierMask);
fullA = poly33DesignMatrix(x, y);
fullResiduals = abs(fullA * finalCoeffs - z);
fullInlierMask = fullResiduals < residualThreshold;

ransacModel.coefficients = finalCoeffs;
ransacModel.fitPointCount = numel(zFit);
ransacModel.inlierCount = nnz(fullInlierMask);
ransacModel.inlierRatio = ransacModel.inlierCount / max(numel(z), 1);
ransacModel.medianResidual = median(fullResiduals, 'omitnan');
ransacModel.isValid = true;

debugInfo.sampleXi = sampleCol(sampleIdx);
debugInfo.sampleYi = sampleFrame(sampleIdx);
debugInfo.sampleZ = zFit;
debugInfo.inlierXi = sampleCol(fullInlierMask);
debugInfo.inlierYi = sampleFrame(fullInlierMask);
debugInfo.inlierZ = z(fullInlierMask);
debugInfo.outlierXi = sampleCol(~fullInlierMask);
debugInfo.outlierYi = sampleFrame(~fullInlierMask);
debugInfo.outlierZ = z(~fullInlierMask);
debugInfo.model = ransacModel;
end

function topCurve = evaluateTopBoundaryModel(ransacModel, numCols, frameIdx, numFrames)
x = normalizeCoordinate((1:numCols).', numCols);
y = normalizeCoordinate(frameIdx * ones(numCols,1), numFrames);
A = poly33DesignMatrix(x, y);
topCurve = (A * ransacModel.coefficients).';
end

function coord = normalizeCoordinate(indexValues, maxValue)
if maxValue <= 1
    coord = zeros(size(indexValues));
else
    coord = (double(indexValues) - 1) / (double(maxValue) - 1);
end
end

function A = poly33DesignMatrix(x, y)
A = [ ...
    ones(size(x)), ...
    x, y, ...
    x.^2, x .* y, y.^2, ...
    x.^3, (x.^2) .* y, x .* (y.^2), y.^3];
end

function kernel = sanitizeKernel(kernel)
kernel = round(kernel(:).');
if numel(kernel) ~= 2
    kernel = [5 5];
end
kernel = max(kernel, 1);
end

function frameIndices = selectRepresentativeFrames(frameScore, H, maxFrames)
if isempty(frameScore) || all(~isfinite(frameScore))
    frameIndices = unique(max(1, min(H, round([1, H/2, H]))));
    return;
end
[~, order] = sort(frameScore(:), 'descend', 'MissingPlacement', 'last');
frameIndices = unique(max(1, min(H, round([1, H/2, H]))));
for idx = order(:).'
    if isfinite(frameScore(idx)) && ~ismember(idx, frameIndices)
        frameIndices(end+1) = idx; %#ok<AGROW>
    end
    if numel(frameIndices) >= maxFrames
        break;
    end
end
frameIndices = sort(frameIndices(1:min(numel(frameIndices), maxFrames)));
end

function peakRows = localPeakRows(signal)
if numel(signal) < 3
    peakRows = [];
    return;
end
d1 = diff(signal);
isPeak = [false; d1(1:end-1) > 0 & d1(2:end) < 0; false];
peakRows = find(isPeak);
end

function win = pickProfileWindow(n)
win = min(31, n);
if mod(win, 2) == 0
    win = win - 1;
end
win = max(win, 5);
if win > n
    win = max(3, n - mod(n + 1, 2));
end
end

function value = getStructField(s, name, defaultValue)
if isfield(s, name)
    value = s.(name);
else
    value = defaultValue;
end
end

function idx = argmax(values)
[~, idx] = max(values);
end
