function visualize_intensity_cluster_d2_subvol1()
%VISUALIZE_INTENSITY_CLUSTER_D2_SUBVOL1
% Run bright-region intensity clustering for all configured datasets,
% volumes, subvolumes, and frames, then save curved top/bottom boundary
% visualizations for each frame.
%
% Outputs are saved under:
%   D:\260122\data\experiments\intensity_cluster_curved_rect\debug\dX\dX_volYY_subZZ\cluster_curved_rect
%
% This is a standalone exploratory visualization script. It does not modify
% the main segmentation pipeline.

close all;
clc;

root = 'D:\260122';
infoPath = fullfile(root, 'cal', 'info.mat');
load(infoPath, 'Info');

Info.experimentName = 'intensity_cluster_curved_rect_k4_intensity_only_ransac_poly33_top';
Info.datasetId = 2;
Info.imgPixelsStart = 67;
Info.numImgPixels = 512;
Info.numImgLines = 1112;
Info.numImgFrames = 1112;
Info.noiseFloor = 0;
Info.dBRange = 40;
Info.numVolumes = 1;
Info.subdivFactors = [2 2];

datasetIds = [2 4 5];
vols = 1:Info.numVolumes;
subvols = 1:prod(Info.subdivFactors);
runSummary = repmat(struct( ...
    'datasetId', [], ...
    'vol', [], ...
    'subvol', [], ...
    'outputDir', '', ...
    'summaryPath', '', ...
    'notesPath', '', ...
    'frameCount', [], ...
    'sourceFringes', ''), 1, numel(datasetIds) * numel(vols) * numel(subvols));
runCounter = 0;

for datasetId = datasetIds
    Info.datasetId = datasetId;
    for vol = vols
        for subvol = subvols
            paths = createDataPaths(root, Info.datasetId, vol, subvol, Info.experimentName);
            outputDir = fullfile(paths.seg_debug_dir, 'cluster_curved_rect');
            if ~exist(outputDir, 'dir')
                mkdir(outputDir);
            end

            source = load(paths.fringes, 'fringes');
            fringes = source.fringes;
            frameIndices = 1:size(fringes, 3);
            zStart = Info.imgPixelsStart;
            zEnd = min(size(fringes, 1), zStart + Info.numImgPixels - 1);
            datasetPrefix = sprintf('d%d_vol%02d_sub%02d', datasetId, vol, subvol);

            fprintf('Clustering dataset d%d | vol %d | subvol %d | frames %d...\n', ...
                datasetId, vol, subvol, numel(frameIndices));

            rawTopMatrix = nan(numel(frameIndices), size(fringes, 2));
            rawBottomMatrix = nan(numel(frameIndices), size(fringes, 2));
            validMaskMatrix = false(numel(frameIndices), size(fringes, 2));

            results = repmat(struct( ...
                'frame', [], ...
                'rawTopCurve', [], ...
                'topCurve', [], ...
                'bottomCurve', [], ...
                'topCurveCurvature', [], ...
                'validColumns', [], ...
                'clusterCentroids', [], ...
                'clusterPixelCount', [], ...
                'clusterMaskArea', [], ...
                'targetLabel', [], ...
                'figurePath', '', ...
                'dataPath', ''), 1, numel(frameIndices));

            for k = 1:numel(frameIndices)
                frameIdx = frameIndices(k);
                complexBscan = ifft(fringes(:, :, frameIdx), [], 1);
                complexBscan = complexBscan(zStart:zEnd, 1:min(Info.numImgLines, size(fringes, 2)));
                amp = abs(complexBscan);
                imgLog = 20 * log10(amp + eps);
                imgNorm = normalizeBscan(imgLog);

                [clusterMask, labelMap, centroids, targetLabel] = clusterBrightRegion(imgNorm);
                clusterMask = refineClusterMask(clusterMask);
                [rawTopCurve, rawBottomCurve, rawValidCols] = extractBoundaryExtents(clusterMask, size(imgNorm, 2));

                rawTopMatrix(k, 1:numel(rawTopCurve)) = rawTopCurve;
                rawBottomMatrix(k, 1:numel(rawBottomCurve)) = rawBottomCurve;
                validMaskMatrix(k, 1:numel(rawValidCols)) = rawValidCols;

                frameResult = struct();
                frameResult.frame = frameIdx;
                frameResult.rawTopCurve = rawTopCurve;
                frameResult.topCurve = [];
                frameResult.bottomCurve = [];
                frameResult.topCurveCurvature = [];
                frameResult.validColumns = rawValidCols;
                frameResult.clusterCentroids = centroids;
                frameResult.clusterPixelCount = nnz(labelMap == targetLabel);
                frameResult.clusterMaskArea = nnz(clusterMask);
                frameResult.targetLabel = targetLabel;
                frameResult.figurePath = '';
                frameResult.dataPath = '';
                results(k) = frameResult;
            end

            ransacModel = fitTopBoundaryRansacPoly33(rawTopMatrix, validMaskMatrix);

            for k = 1:numel(frameIndices)
                frameIdx = frameIndices(k);
                complexBscan = ifft(fringes(:, :, frameIdx), [], 1);
                complexBscan = complexBscan(zStart:zEnd, 1:min(Info.numImgLines, size(fringes, 2)));
                amp = abs(complexBscan);
                imgLog = 20 * log10(amp + eps);
                imgNorm = normalizeBscan(imgLog);

                [clusterMask, labelMap, centroids, targetLabel] = clusterBrightRegion(imgNorm);
                clusterMask = refineClusterMask(clusterMask);

                rawTopCurve = rawTopMatrix(k, 1:size(imgNorm, 2));
                rawBottomCurve = rawBottomMatrix(k, 1:size(imgNorm, 2));
                rawValidCols = validMaskMatrix(k, 1:size(imgNorm, 2));
                fittedTopCurve = evaluateTopBoundaryModel(ransacModel, size(imgNorm, 2), frameIdx, numel(frameIndices));
                [topCurve, bottomCurve, validCols, curvatureCurve] = fitCurvedRectangle(rawBottomCurve, rawValidCols, fittedTopCurve);

                figPath = fullfile(outputDir, sprintf('%s_cluster_frame_%04d.png', datasetPrefix, frameIdx));
                dataPath = fullfile(outputDir, sprintf('%s_cluster_frame_%04d.mat', datasetPrefix, frameIdx));
                saveClusterFigure(imgLog, imgNorm, labelMap, clusterMask, rawTopCurve, topCurve, bottomCurve, validCols, curvatureCurve, ...
                    datasetId, vol, subvol, frameIdx, figPath, Info, ransacModel);

                results(k).topCurve = topCurve;
                results(k).bottomCurve = bottomCurve;
                results(k).topCurveCurvature = curvatureCurve;
                results(k).validColumns = validCols;
                results(k).clusterCentroids = centroids;
                results(k).clusterPixelCount = nnz(labelMap == targetLabel);
                results(k).clusterMaskArea = nnz(clusterMask);
                results(k).targetLabel = targetLabel;
                results(k).figurePath = figPath;
                results(k).dataPath = dataPath;

                save(dataPath, 'datasetId', 'vol', 'subvol', 'frameIdx', 'imgLog', 'imgNorm', ...
                    'labelMap', 'clusterMask', 'rawTopCurve', 'rawBottomCurve', 'topCurve', 'bottomCurve', ...
                    'validCols', 'curvatureCurve', 'centroids', 'targetLabel', 'ransacModel', '-v7.3');
            end

            summaryPath = fullfile(outputDir, sprintf('%s_cluster_summary.mat', datasetPrefix));
            notesPath = fullfile(outputDir, sprintf('README_%s_cluster_curved_rect.txt', datasetPrefix));
            save(summaryPath, 'root', 'paths', 'datasetId', 'vol', 'subvol', 'frameIndices', 'results', 'zStart', 'zEnd', 'ransacModel', '-v7.3');
            writeSummary(notesPath, outputDir, paths.fringes, datasetId, vol, subvol, frameIndices, summaryPath);

            runCounter = runCounter + 1;
            runSummary(runCounter).datasetId = datasetId;
            runSummary(runCounter).vol = vol;
            runSummary(runCounter).subvol = subvol;
            runSummary(runCounter).outputDir = outputDir;
            runSummary(runCounter).summaryPath = summaryPath;
            runSummary(runCounter).notesPath = notesPath;
            runSummary(runCounter).frameCount = numel(frameIndices);
            runSummary(runCounter).sourceFringes = paths.fringes;

            fprintf('Saved clustering outputs to:\n%s\n', outputDir);
            clear fringes source results;
        end
    end
end

runSummary = runSummary(1:runCounter);
masterSummaryPath = fullfile(root, 'data', 'experiments', Info.experimentName, 'cluster_run_summary.mat');
save(masterSummaryPath, 'runSummary', 'datasetIds', 'vols', 'subvols', '-v7.3');
fprintf('Saved master clustering summary to:\n%s\n', masterSummaryPath);
end

function imgNorm = normalizeBscan(imgLog)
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

function [clusterMask, labelMap, centroids, targetLabel] = clusterBrightRegion(imgNorm)
pixels = imgNorm(:);
features = pixels;
numClusters = 4;

if exist('kmeans', 'file') == 2
    [labels, centroids] = kmeans(features, numClusters, ...
        'Replicates', 4, 'MaxIter', 300, 'Start', 'plus', 'Display', 'off');
else
    edges = quantile(pixels, linspace(0, 1, numClusters + 1));
    edges(1) = -inf;
    edges(end) = inf;
    labels = discretize(pixels, edges);
    centroids = zeros(numClusters, size(features, 2));
    for i = 1:numClusters
        centroids(i, 1) = mean(pixels(labels == i), 'omitnan');
    end
end

labelMap = reshape(labels, size(imgNorm));
targetLabel = selectTargetCluster(centroids);
clusterMask = labelMap == targetLabel;
end

function targetLabel = selectTargetCluster(centroids)
intensityScore = normalizeFeature(centroids(:, 1));
clusterScore = intensityScore;
targetLabel = argmax(clusterScore);
end

function values = normalizeFeature(values)
vMin = min(values(:), [], 'omitnan');
vMax = max(values(:), [], 'omitnan');
if ~isfinite(vMin) || ~isfinite(vMax) || vMax <= vMin
    values = zeros(size(values));
    return;
end
values = (values - vMin) ./ (vMax - vMin);
values = min(max(values, 0), 1);
end

function mask = refineClusterMask(mask)
mask = bwareaopen(mask, 150);
mask = imclose(mask, strel('rectangle', [9 25]));
mask = imfill(mask, 'holes');
mask = imopen(mask, strel('rectangle', [5 9]));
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
    rows = find(mask(:, x));
    if ~isempty(rows)
        topCurve(x) = rows(1);
        bottomCurve(x) = rows(end);
        validCols(x) = true;
    end
end
end

function [topCurve, bottomCurve, validCols, curvatureCurve] = fitCurvedRectangle(rawBottomCurve, rawValidCols, fittedTopCurve)
numCols = numel(rawBottomCurve);
topCurve = nan(1, numCols);
bottomCurve = nan(1, numCols);
validCols = false(1, numCols);
curvatureCurve = nan(1, numCols);

validIdx = find(rawValidCols & isfinite(rawBottomCurve));
if numel(validIdx) < 4
    return;
end

support = validIdx(1):validIdx(end);
bottomSupport = interp1(validIdx, rawBottomCurve(validIdx), support, 'pchip');
bottomSupport = smoothdata(bottomSupport, 'sgolay', pickOddWindow(numel(support), 41));

topSupport = fittedTopCurve(support);
topSupport = smoothdata(topSupport, 'sgolay', pickOddWindow(numel(support), 41));

thickness = max(bottomSupport - topSupport, 6);
thickness = smoothdata(thickness, 'sgolay', pickOddWindow(numel(support), 51));
thickness = max(thickness, 6);

topCurve(support) = topSupport;
bottomCurve(support) = topSupport + thickness;
curvatureCurve(support) = computeCurveCurvature(topSupport);
validCols(:) = false;
validCols(support) = true;
end

function curvatureCurve = computeCurveCurvature(curve)
dzdx = gradient(curve);
d2zdx2 = gradient(dzdx);
curvatureCurve = abs(d2zdx2) ./ max((1 + dzdx.^2) .^ 1.5, eps);
end

function ransacModel = fitTopBoundaryRansacPoly33(rawTopMatrix, validMaskMatrix)
[numFrames, numCols] = size(rawTopMatrix);
[frameGrid, colGrid] = ndgrid(1:numFrames, 1:numCols);
valid = validMaskMatrix & isfinite(rawTopMatrix);

x = normalizeCoordinate(colGrid(valid), numCols);
y = normalizeCoordinate(frameGrid(valid), numFrames);
z = rawTopMatrix(valid);

maxPoints = min(30000, numel(z));
if numel(z) > maxPoints
    sampleIdx = randperm(numel(z), maxPoints);
    xFit = x(sampleIdx);
    yFit = y(sampleIdx);
    zFit = z(sampleIdx);
else
    xFit = x;
    yFit = y;
    zFit = z;
end

A = poly33DesignMatrix(xFit, yFit);
sampleSize = size(A, 2);
iterations = 200;
residualThreshold = 5;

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
    medianResidual = median(residuals(inlierMask));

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

ransacModel = struct();
ransacModel.coefficients = finalCoeffs;
ransacModel.residualThreshold = residualThreshold;
ransacModel.sampleSize = sampleSize;
ransacModel.iterations = iterations;
ransacModel.fitPointCount = numel(zFit);
ransacModel.totalPointCount = numel(z);
ransacModel.inlierCount = nnz(fullResiduals < residualThreshold);
ransacModel.inlierRatio = ransacModel.inlierCount / max(numel(z), 1);
ransacModel.medianResidual = median(fullResiduals, 'omitnan');
ransacModel.numFrames = numFrames;
ransacModel.numCols = numCols;
end

function topCurve = evaluateTopBoundaryModel(ransacModel, numCols, frameIdx, numFrames)
x = normalizeCoordinate((1:numCols).', numCols);
y = normalizeCoordinate(frameIdx * ones(numCols, 1), numFrames);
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

function win = pickOddWindow(n, preferred)
win = min(preferred, n);
if mod(win, 2) == 0
    win = win - 1;
end
win = max(win, 3);
if win > n
    win = max(1, n - mod(n + 1, 2));
end
if mod(win, 2) == 0
    win = max(3, win - 1);
end
end

function saveClusterFigure(imgLog, imgNorm, labelMap, clusterMask, rawTopCurve, topCurve, bottomCurve, validCols, curvatureCurve, datasetId, vol, subvol, frameIdx, figPath, Info, ransacModel)
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1500 900]);
settingsText = buildExperimentSettingsText(Info);

subplot(2, 2, 1);
imagesc(imgLog, [Info.noiseFloor, Info.noiseFloor + Info.dBRange]);
colormap(gca, 'gray');
axis image;
axis tight;
title(sprintf('Log-intensity B-scan | frame %d', frameIdx));
xlabel('A-scan');
ylabel('Depth (cropped px)');

subplot(2, 2, 2);
imagesc(labelMap);
axis image;
axis tight;
colormap(gca, parula(max(labelMap(:))));
colorbar;
hold on;
rawSupport = find(isfinite(rawTopCurve));
fitSupport = find(validCols);
if ~isempty(rawSupport)
    plot(rawSupport, rawTopCurve(rawSupport), 'wo', 'MarkerSize', 3, 'LineWidth', 0.8);
end
if ~isempty(fitSupport)
    plot(fitSupport, topCurve(fitSupport), 'm-', 'LineWidth', 1.8);
end
hold off;
title(sprintf('Labels + top fit | inlier ratio %.2f', ransacModel.inlierRatio));
xlabel('A-scan');
ylabel('Depth (cropped px)');

subplot(2, 2, [3 4]);
imagesc(imgNorm, [0 1]);
colormap(gca, 'gray');
axis image;
axis tight;
hold on;
hBoundary = [];
boundaryHandles = visboundaries(clusterMask, 'Color', 'y', 'LineWidth', 0.6);
if ~isempty(boundaryHandles)
    hBoundary = boundaryHandles(1);
end

support = find(validCols);
hPatch = [];
hTop = [];
hBottom = [];
hRawTop = [];
if ~isempty(support)
    xPatch = [support, fliplr(support)];
    yPatch = [topCurve(support), fliplr(bottomCurve(support))];
    hPatch = patch(xPatch, yPatch, [0 0.8 1], ...
        'FaceAlpha', 0.18, 'EdgeColor', 'none');
    hTop = plot(support, topCurve(support), 'r-', 'LineWidth', 2);
    hBottom = plot(support, bottomCurve(support), 'c-', 'LineWidth', 2);
end
rawSupport = find(isfinite(rawTopCurve));
if ~isempty(rawSupport)
    hRawTop = plot(rawSupport, rawTopCurve(rawSupport), 'm.', 'MarkerSize', 7);
end

legendHandles = gobjects(0);
legendLabels = {};
if ~isempty(hBoundary) && isgraphics(hBoundary)
    legendHandles(end+1) = hBoundary;
    legendLabels{end+1} = 'Cluster outline';
end
if ~isempty(hPatch) && isgraphics(hPatch)
    legendHandles(end+1) = hPatch;
    legendLabels{end+1} = 'Curved region';
end
if ~isempty(hRawTop) && isgraphics(hRawTop)
    legendHandles(end+1) = hRawTop;
    legendLabels{end+1} = 'Raw top points';
end
if ~isempty(hTop) && isgraphics(hTop)
    legendHandles(end+1) = hTop;
    legendLabels{end+1} = 'RANSAC poly33 top';
end
if ~isempty(hBottom) && isgraphics(hBottom)
    legendHandles(end+1) = hBottom;
    legendLabels{end+1} = 'Bottom boundary';
end
if ~isempty(legendHandles)
    legend(legendHandles, legendLabels, ...
        'Location', 'southoutside', 'Orientation', 'horizontal');
end
curvMean = mean(curvatureCurve(validCols), 'omitnan');
curvMax = max(curvatureCurve(validCols), [], 'omitnan');
title({sprintf('Bright-cluster curved-rectangle interpolation | curvature mean %.4f max %.4f', curvMean, curvMax), settingsText});
xlabel('A-scan');
ylabel('Depth (cropped px)');
hold off;

sgtitle({sprintf('d%d vol%02d sub%02d | intensity clustering prototype | frame %d', ...
    datasetId, vol, subvol, frameIdx), settingsText}, ...
    'FontWeight', 'bold');

exportgraphics(fig, figPath, 'Resolution', 180);
close(fig);
end

function settingsText = buildExperimentSettingsText(Info)
experimentName = 'unknown';
if isfield(Info, 'experimentName') && ~isempty(Info.experimentName)
    experimentName = Info.experimentName;
end

if contains(experimentName, 'k4_intensity_only_ransac_poly33_top')
    settingsText = 'settings: k=4 | feature=intensity only | top interp=RANSAC poly33 surface';
elseif contains(experimentName, 'k4_intensity_only')
    settingsText = 'settings: k=4 | feature=intensity only | target score=intensity only';
elseif contains(experimentName, 'k4_density_080_020')
    settingsText = 'settings: k=4 | features=intensity+density | target score=0.80I + 0.20D';
elseif contains(experimentName, 'k3_density_065_035')
    settingsText = 'settings: k=3 | features=intensity+density | target score=0.65I + 0.35D';
elseif contains(experimentName, 'k4_density')
    settingsText = 'settings: k=4 | features=intensity+density';
else
    settingsText = sprintf('settings: %s', experimentName);
end
end

function writeSummary(notesPath, outputDir, fringesPath, datasetId, vol, subvol, frameIndices, summaryPath)
fid = fopen(notesPath, 'w');
if fid < 0
    error('Could not create summary note: %s', notesPath);
end
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'Intensity clustering experiment for d%d vol%02d sub%02d\n', datasetId, vol, subvol);
fprintf(fid, '================================================\n');
fprintf(fid, 'Source fringes: %s\n', fringesPath);
fprintf(fid, 'Output directory: %s\n', outputDir);
fprintf(fid, 'Summary MAT: %s\n', summaryPath);
fprintf(fid, 'Frames processed: %s\n', mat2str(frameIndices));
fprintf(fid, '\nPer-frame files:\n');
for i = 1:numel(frameIndices)
    fprintf(fid, '  - d%d_vol%02d_sub%02d_cluster_frame_%04d.png\n', datasetId, vol, subvol, frameIndices(i));
    fprintf(fid, '  - d%d_vol%02d_sub%02d_cluster_frame_%04d.mat\n', datasetId, vol, subvol, frameIndices(i));
end
end

function idx = argmax(values)
[~, idx] = max(values);
end
