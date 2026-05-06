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

Info.experimentName = 'intensity_cluster_two_loaf_d2_subvol1to4_k4_intensity_only';
Info.datasetId = 2;
Info.imgPixelsStart = 67;
Info.numImgPixels = 512;
Info.numImgLines = 1112;
Info.numImgFrames = 1112;
Info.noiseFloor = 0;
Info.dBRange = 40;
Info.numVolumes = 1;
Info.subdivFactors = [2 2];

fprintf('Experiment: %s\n', Info.experimentName);
fprintf('Experiments dir: %s\n', fullfile(root, 'data', 'experiments', Info.experimentName));

datasetIds = 2;
vols = 1;
subvols = 1:4;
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

            results = repmat(struct( ...
                'frame', [], ...
                'upperRawTopCurve', [], ...
                'upperRawBottomCurve', [], ...
                'lowerRawTopCurve', [], ...
                'lowerRawBottomCurve', [], ...
                'upperTopCurve', [], ...
                'upperBottomCurve', [], ...
                'lowerTopCurve', [], ...
                'lowerBottomCurve', [], ...
                'upperCurvature', [], ...
                'lowerCurvature', [], ...
                'validColumns', [], ...
                'clusterCentroids', [], ...
                'clusterPixelCount', [], ...
                'clusterMaskArea', [], ...
                'upperMaskArea', [], ...
                'lowerMaskArea', [], ...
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
                [upperMask, lowerMask, splitInfo] = splitTwoLoafMask(clusterMask);
                [upperRawTop, upperRawBottom, upperValid] = extractBoundaryExtents(upperMask, size(imgNorm, 2));
                [lowerRawTop, lowerRawBottom, lowerValid] = extractBoundaryExtents(lowerMask, size(imgNorm, 2));
                [upperTop, upperBottom, upperFitValid, upperCurvature] = fitCurvedRectangle(upperRawTop, upperRawBottom, upperValid);
                [lowerTop, lowerBottom, lowerFitValid, lowerCurvature] = fitCurvedRectangle(lowerRawTop, lowerRawBottom, lowerValid);
                validCols = upperFitValid | lowerFitValid;

                figPath = fullfile(outputDir, sprintf('%s_cluster_frame_%04d.png', datasetPrefix, frameIdx));
                dataPath = fullfile(outputDir, sprintf('%s_cluster_frame_%04d.mat', datasetPrefix, frameIdx));
                saveClusterFigure(imgLog, imgNorm, labelMap, clusterMask, ...
                    upperRawTop, upperTop, upperBottom, upperFitValid, upperCurvature, ...
                    lowerTop, lowerBottom, lowerFitValid, lowerCurvature, ...
                    datasetId, vol, subvol, frameIdx, figPath, Info, splitInfo);

                frameResult = struct();
                frameResult.frame = frameIdx;
                frameResult.upperRawTopCurve = upperRawTop;
                frameResult.upperRawBottomCurve = upperRawBottom;
                frameResult.lowerRawTopCurve = lowerRawTop;
                frameResult.lowerRawBottomCurve = lowerRawBottom;
                frameResult.upperTopCurve = upperTop;
                frameResult.upperBottomCurve = upperBottom;
                frameResult.lowerTopCurve = lowerTop;
                frameResult.lowerBottomCurve = lowerBottom;
                frameResult.upperCurvature = upperCurvature;
                frameResult.lowerCurvature = lowerCurvature;
                frameResult.validColumns = validCols;
                frameResult.clusterCentroids = centroids;
                frameResult.clusterPixelCount = nnz(labelMap == targetLabel);
                frameResult.clusterMaskArea = nnz(clusterMask);
                frameResult.upperMaskArea = nnz(upperMask);
                frameResult.lowerMaskArea = nnz(lowerMask);
                frameResult.targetLabel = targetLabel;
                frameResult.figurePath = figPath;
                frameResult.dataPath = dataPath;
                results(k) = frameResult;

                save(dataPath, 'datasetId', 'vol', 'subvol', 'frameIdx', 'imgLog', 'imgNorm', ...
                    'labelMap', 'clusterMask', 'upperMask', 'lowerMask', ...
                    'upperRawTop', 'upperRawBottom', 'lowerRawTop', 'lowerRawBottom', ...
                    'upperTop', 'upperBottom', 'lowerTop', 'lowerBottom', ...
                    'upperFitValid', 'lowerFitValid', 'upperCurvature', 'lowerCurvature', ...
                    'validCols', 'centroids', 'targetLabel', 'splitInfo', '-v7.3');
            end

            summaryPath = fullfile(outputDir, sprintf('%s_cluster_summary.mat', datasetPrefix));
            notesPath = fullfile(outputDir, sprintf('README_%s_cluster_curved_rect.txt', datasetPrefix));
            save(summaryPath, 'root', 'paths', 'datasetId', 'vol', 'subvol', 'frameIndices', 'results', 'zStart', 'zEnd', '-v7.3');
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
mask = imfill(mask, 'holes');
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

function [topCurve, bottomCurve, validCols, curvatureCurve] = fitCurvedRectangle(rawTopCurve, rawBottomCurve, rawValidCols)
numCols = numel(rawTopCurve);
topCurve = nan(1, numCols);
bottomCurve = nan(1, numCols);
validCols = false(1, numCols);
curvatureCurve = nan(1, numCols);

validIdx = find(rawValidCols & isfinite(rawTopCurve) & isfinite(rawBottomCurve));
if numel(validIdx) < 4
    return;
end

support = validIdx(1):validIdx(end);
topSupport = interp1(validIdx, rawTopCurve(validIdx), support, 'pchip');
topSupport = smoothdata(topSupport, 'sgolay', pickOddWindow(numel(support), 41));
bottomSupport = interp1(validIdx, rawBottomCurve(validIdx), support, 'pchip');
bottomSupport = smoothdata(bottomSupport, 'sgolay', pickOddWindow(numel(support), 41));

centerCurve = (topSupport + bottomSupport) / 2;
halfThickness = max((bottomSupport - topSupport) / 2, 2);
halfThickness = smoothdata(halfThickness, 'sgolay', pickOddWindow(numel(support), 51));
halfThickness = max(halfThickness, 3);

topCurve(support) = centerCurve - halfThickness;
bottomCurve(support) = centerCurve + halfThickness;
curvatureCurve(support) = computeCurveCurvature(topSupport);
validCols(:) = false;
validCols(support) = true;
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
rowProfileSmooth = smoothdata(rowProfile, 'gaussian', min(31, max(5, numel(rowProfile) - mod(numel(rowProfile) + 1, 2))));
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

function peakRows = localPeakRows(signal)
if numel(signal) < 3
    peakRows = [];
    return;
end
d1 = diff(signal);
isPeak = [false; d1(1:end-1) > 0 & d1(2:end) < 0; false];
peakRows = find(isPeak);
end

function curvatureCurve = computeCurveCurvature(curve)
dzdx = gradient(curve);
d2zdx2 = gradient(dzdx);
curvatureCurve = abs(d2zdx2) ./ max((1 + dzdx.^2) .^ 1.5, eps);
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

function saveClusterFigure(imgLog, imgNorm, labelMap, clusterMask, upperRawTop, upperTop, upperBottom, upperValid, upperCurvature, lowerTop, lowerBottom, lowerValid, lowerCurvature, datasetId, vol, subvol, frameIdx, figPath, Info, splitInfo)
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
upperRawSupport = find(isfinite(upperRawTop));
upperSupport = find(upperValid);
lowerSupport = find(lowerValid);
if ~isempty(upperRawSupport)
    plot(upperRawSupport, upperRawTop(upperRawSupport), 'wo', 'MarkerSize', 3, 'LineWidth', 0.8);
end
if ~isempty(upperSupport)
    plot(upperSupport, upperTop(upperSupport), 'm-', 'LineWidth', 1.6);
    plot(upperSupport, upperBottom(upperSupport), 'y-', 'LineWidth', 1.3);
end
if ~isempty(lowerSupport)
    plot(lowerSupport, lowerTop(lowerSupport), 'c-', 'LineWidth', 1.6);
    plot(lowerSupport, lowerBottom(lowerSupport), 'g-', 'LineWidth', 1.3);
end
hold off;
title(sprintf('Labels + two-loaf boundaries | mode=%s', splitInfo.mode));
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

hUpperPatch = [];
hLowerPatch = [];
hUpperTop = [];
hUpperBottom = [];
hLowerTop = [];
hLowerBottom = [];
hUpperRawTop = [];
upperSupport = find(upperValid);
lowerSupport = find(lowerValid);
if ~isempty(upperSupport)
    xPatch = [upperSupport, fliplr(upperSupport)];
    yPatch = [upperTop(upperSupport), fliplr(upperBottom(upperSupport))];
    hUpperPatch = patch(xPatch, yPatch, [1 0.85 0], ...
        'FaceAlpha', 0.18, 'EdgeColor', 'none');
    hUpperTop = plot(upperSupport, upperTop(upperSupport), 'r-', 'LineWidth', 2);
    hUpperBottom = plot(upperSupport, upperBottom(upperSupport), 'm-', 'LineWidth', 1.8);
end
if ~isempty(lowerSupport)
    xPatch = [lowerSupport, fliplr(lowerSupport)];
    yPatch = [lowerTop(lowerSupport), fliplr(lowerBottom(lowerSupport))];
    hLowerPatch = patch(xPatch, yPatch, [0 0.8 1], ...
        'FaceAlpha', 0.18, 'EdgeColor', 'none');
    hLowerTop = plot(lowerSupport, lowerTop(lowerSupport), 'c-', 'LineWidth', 2);
    hLowerBottom = plot(lowerSupport, lowerBottom(lowerSupport), 'b-', 'LineWidth', 1.8);
end
if ~isempty(upperRawSupport)
    hUpperRawTop = plot(upperRawSupport, upperRawTop(upperRawSupport), 'w.', 'MarkerSize', 7);
end

legendHandles = gobjects(0);
legendLabels = {};
if ~isempty(hBoundary) && isgraphics(hBoundary)
    legendHandles(end+1) = hBoundary;
    legendLabels{end+1} = 'Cluster outline';
end
if ~isempty(hUpperPatch) && isgraphics(hUpperPatch)
    legendHandles(end+1) = hUpperPatch;
    legendLabels{end+1} = 'Upper loaf';
end
if ~isempty(hLowerPatch) && isgraphics(hLowerPatch)
    legendHandles(end+1) = hLowerPatch;
    legendLabels{end+1} = 'Lower loaf';
end
if ~isempty(hUpperRawTop) && isgraphics(hUpperRawTop)
    legendHandles(end+1) = hUpperRawTop;
    legendLabels{end+1} = 'Upper raw top';
end
if ~isempty(hUpperTop) && isgraphics(hUpperTop)
    legendHandles(end+1) = hUpperTop;
    legendLabels{end+1} = 'Upper top';
end
if ~isempty(hUpperBottom) && isgraphics(hUpperBottom)
    legendHandles(end+1) = hUpperBottom;
    legendLabels{end+1} = 'Upper bottom';
end
if ~isempty(hLowerTop) && isgraphics(hLowerTop)
    legendHandles(end+1) = hLowerTop;
    legendLabels{end+1} = 'Lower top';
end
if ~isempty(hLowerBottom) && isgraphics(hLowerBottom)
    legendHandles(end+1) = hLowerBottom;
    legendLabels{end+1} = 'Lower bottom';
end
if ~isempty(legendHandles)
    legend(legendHandles, legendLabels, ...
        'Location', 'southoutside', 'Orientation', 'horizontal');
end
upperMean = mean(upperCurvature(upperValid), 'omitnan');
lowerMean = mean(lowerCurvature(lowerValid), 'omitnan');
title({sprintf('Two-loaf boundary interpolation | upper mean %.4f | lower mean %.4f', upperMean, lowerMean), settingsText});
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

if contains(experimentName, 'two_loaf_d2_subvol1to4_k4_intensity_only')
    settingsText = 'settings: d2 subvol1-4 | k=4 | feature=intensity only | split two loaves';
elseif contains(experimentName, 'd2_subvol2_k4_intensity_only')
    settingsText = 'settings: d2 subvol2 | k=4 | feature=intensity only';
elseif contains(experimentName, 'k4_intensity_only_ransac_poly33_top')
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
