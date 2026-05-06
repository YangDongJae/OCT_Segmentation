function [ISOS_pre, ISOS_fit, clusterDebugInfo, ransacDebug] = clusterPreISOSRansac(intImg, Info)
%CLUSTERPREISOSRANSAC Replace preISOS + surface fitting with clustering.
%   Uses 4-cluster intensity-only segmentation per frame to extract a raw
%   top boundary, then fits a poly33 surface with RANSAC across the full
%   subvolume. Returns the raw preISOS map (`ISOS_pre`) and fitted surface
%   (`ISOS_fit`) in W x H coordinates.

[~, W, H] = size(intImg);
numClusters = getStructField(Info, 'preISOSClusterNumClusters', 4);
minArea = max(1, round(getStructField(Info, 'preISOSClusterMinArea', 150)));
closeKernel = sanitizeKernel(getStructField(Info, 'preISOSClusterMorphClose', [9 25]));
openKernel = sanitizeKernel(getStructField(Info, 'preISOSClusterMorphOpen', [5 9]));

rawTopMatrix = nan(H, W);
rawBottomMatrix = nan(H, W);
validMaskMatrix = false(H, W);
frameLabels = cell(1, H);
frameCentroids = cell(1, H);
frameTargetLabel = nan(1, H);

for f = 1:H
    imgLog = 10 * log10(double(intImg(:,:,f)) + eps);
    imgNorm = normalizeBscanForCluster(imgLog);
    [clusterMask, labelMap, centroids, targetLabel] = clusterBrightRegion(imgNorm, numClusters);
    clusterMask = refineClusterMask(clusterMask, minArea, closeKernel, openKernel);
    [rawTopCurve, rawBottomCurve, rawValidCols] = extractBoundaryExtents(clusterMask, W);

    rawTopMatrix(f,:) = rawTopCurve;
    rawBottomMatrix(f,:) = rawBottomCurve;
    validMaskMatrix(f,:) = rawValidCols;
    frameLabels{f} = labelMap;
    frameCentroids{f} = centroids;
    frameTargetLabel(f) = targetLabel;
end

[ransacModel, ransacDebug] = fitTopBoundaryRansacPoly33(rawTopMatrix, validMaskMatrix, Info);
ISOS_fit = nan(W, H);
for f = 1:H
    ISOS_fit(:,f) = evaluateTopBoundaryModel(ransacModel, W, f, H).';
end
ISOS_pre = rawTopMatrix.';

residualMap = abs(ISOS_pre - ISOS_fit);
frameScore = mean(residualMap, 1, 'omitnan');
frameIndices = selectRepresentativeFrames(frameScore, H, getStructField(Info, 'preISOSDebugMaxFrames', 3));

clusterDebugInfo = struct();
clusterDebugInfo.rawTopMatrix = rawTopMatrix;
clusterDebugInfo.rawBottomMatrix = rawBottomMatrix;
clusterDebugInfo.validMaskMatrix = validMaskMatrix;
clusterDebugInfo.frameLabels = {frameLabels};
clusterDebugInfo.frameCentroids = {frameCentroids};
clusterDebugInfo.frameTargetLabel = frameTargetLabel;
clusterDebugInfo.residualMap = residualMap;
clusterDebugInfo.frameIndices = frameIndices;
clusterDebugInfo.ransacModel = ransacModel;
clusterDebugInfo.method = 'cluster4-intensity-ransac-poly33';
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
mask = keepLargestComponent(mask);
mask = imfill(mask, 'holes');
end

function mask = keepLargestComponent(mask)
cc = bwconncomp(mask);
if cc.NumObjects == 0
    return;
end
areas = cellfun(@numel, cc.PixelIdxList);
[~, idx] = max(areas);
mask = false(size(mask));
mask(cc.PixelIdxList{idx}) = true;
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

function [ransacModel, debugInfo] = fitTopBoundaryRansacPoly33(rawTopMatrix, validMaskMatrix, Info)
[numFrames, numCols] = size(rawTopMatrix);
[frameGrid, colGrid] = ndgrid(1:numFrames, 1:numCols);
valid = validMaskMatrix & isfinite(rawTopMatrix);

x = normalizeCoordinate(colGrid(valid), numCols);
y = normalizeCoordinate(frameGrid(valid), numFrames);
z = rawTopMatrix(valid);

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
sampleSize = size(A, 2);
iterations = round(getStructField(Info, 'preISOSClusterRansacMaxIter', 200));
residualThreshold = getStructField(Info, 'preISOSClusterRansacResidualThrPx', 5);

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

ransacModel = struct();
ransacModel.coefficients = finalCoeffs;
ransacModel.residualThreshold = residualThreshold;
ransacModel.sampleSize = sampleSize;
ransacModel.iterations = iterations;
ransacModel.fitPointCount = numel(zFit);
ransacModel.totalPointCount = numel(z);
ransacModel.inlierCount = nnz(fullInlierMask);
ransacModel.inlierRatio = ransacModel.inlierCount / max(numel(z), 1);
ransacModel.medianResidual = median(fullResiduals, 'omitnan');
ransacModel.numFrames = numFrames;
ransacModel.numCols = numCols;

sampleCol = colGrid(valid);
sampleFrame = frameGrid(valid);

debugInfo = struct();
debugInfo.mode = 'cluster-ransac-poly33';
debugInfo.sampleXi = sampleCol(sampleIdx);
debugInfo.sampleYi = sampleFrame(sampleIdx);
debugInfo.sampleZ = zFit;
debugInfo.seedXi = [];
debugInfo.seedYi = [];
debugInfo.seedZ = [];
debugInfo.inlierXi = sampleCol(fullInlierMask);
debugInfo.inlierYi = sampleFrame(fullInlierMask);
debugInfo.inlierZ = z(fullInlierMask);
debugInfo.outlierXi = sampleCol(~fullInlierMask);
debugInfo.outlierYi = sampleFrame(~fullInlierMask);
debugInfo.outlierZ = z(~fullInlierMask);
debugInfo.inlierTol = residualThreshold;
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
