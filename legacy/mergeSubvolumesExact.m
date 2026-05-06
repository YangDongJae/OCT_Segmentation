root = 'D:\260122';
datasetIds = [2 4 5];
vol = 1;
experimentName = 'preISOS_lower_loaf_poly33_narrowband_edgecross_refine';
debug = true;

load(fullfile(root, 'cal', 'info.mat'), 'Info');
Info.numResampLines = 2000;
Info.numScanFrames = 2000;
Info.numImgLines = 1112;
Info.numImgFrames = 1112;
Info.subdivFactors = [2 2];
Info.numSubvolumes = prod(Info.subdivFactors);
Info.centerX = round(linspace(Info.numImgLines/2, Info.numResampLines-Info.numImgLines/2, Info.subdivFactors(1)));
Info.centerY = round(linspace(Info.numImgFrames/2, Info.numScanFrames-Info.numImgFrames/2, Info.subdivFactors(2)));

for datasetId = datasetIds
    fprintf('\n=== Merging dataset d%d | vol %02d ===\n', datasetId, vol);
    mergeInfo = mergeSubvolumesExact_impl(root, datasetId, vol, experimentName, Info);

    if debug
        visualizeMergedISOSDebug(mergeInfo, datasetId, vol, experimentName);
    end
end

function mergeInfo = mergeSubvolumesExact_impl(root, datasetId, vol, experimentName, Info)
Info = ensureMergeGeometry(Info);
numSubvols = prod(Info.subdivFactors);
subvols = 1:numSubvols;

mergedDir = fullfile(root, 'data', 'experiments', experimentName, 'merged', sprintf('d%d', datasetId));
if ~exist(mergedDir, 'dir')
    mkdir(mergedDir);
end

[ownerMap, overlapCount, subvolMeta] = buildOwnershipMap(Info, subvols);
layerFieldCandidates = {'ILM', 'NFL', 'ISOS', 'ISOS_fit', 'ISOS_refined', 'ISOS_output', 'RPE'};
mergedLayers = struct();
layerFieldsPresent = {};
sourcePaths = repmat(struct('subvol', [], 'fringes', '', 'layers', ''), 1, numSubvols);

mergedFringes = [];
fringesLoaded = false;

for subvol = subvols
    paths = createDataPaths(root, datasetId, vol, subvol, experimentName);
    sourcePaths(subvol).subvol = subvol;
    sourcePaths(subvol).fringes = paths.fringes;
    sourcePaths(subvol).layers = paths.layers;

    if exist(paths.fringes, 'file') == 2
        Sfr = load(paths.fringes, 'fringes');
        if isfield(Sfr, 'fringes')
            fringes = Sfr.fringes;
            if ~fringesLoaded
                mergedFringes = complex(zeros(size(fringes, 1), Info.numResampLines, Info.numScanFrames, class(fringes)));
                fringesLoaded = true;
            end
            mergedFringes = copyOwnedVolumeData(mergedFringes, fringes, ownerMap, subvolMeta(subvol));
        end
    end

    if exist(paths.layers, 'file') ~= 2
        warning('Layers file not found for dataset d%d vol %d subvol %d: %s', datasetId, vol, subvol, paths.layers);
        continue;
    end

    Sly = load(paths.layers);
    presentThisSubvol = intersect(fieldnames(Sly), layerFieldCandidates, 'stable');
    layerFieldsPresent = union(layerFieldsPresent, presentThisSubvol, 'stable');

    for i = 1:numel(presentThisSubvol)
        fieldName = presentThisSubvol{i};
        if ~isfield(mergedLayers, fieldName)
            mergedLayers.(fieldName) = nan(Info.numResampLines, Info.numScanFrames);
        end
        mergedLayers.(fieldName) = copyOwnedSurfaceData(mergedLayers.(fieldName), Sly.(fieldName), ownerMap, subvolMeta(subvol));
    end
end

mergedFringesPath = fullfile(mergedDir, sprintf('d%d_Fringes_vol%02d_merged_exact.mat', datasetId, vol));
mergedLayersPath = fullfile(mergedDir, sprintf('d%d_Layers_vol%02d_merged_exact.mat', datasetId, vol));
mergeMetaPath = fullfile(mergedDir, sprintf('d%d_MergeMeta_vol%02d_merged_exact.mat', datasetId, vol));

mergeMeta = struct();
mergeMeta.datasetId = datasetId;
mergeMeta.vol = vol;
mergeMeta.experimentName = experimentName;
mergeMeta.ownerMap = ownerMap;
mergeMeta.overlapCount = overlapCount;
mergeMeta.subvolMeta = subvolMeta;
mergeMeta.sourcePaths = sourcePaths;
mergeMeta.layerFieldsPresent = layerFieldsPresent;
mergeMeta.timestamp = datestr(now, 30);
mergeMeta.Info = Info;

if fringesLoaded
    save(mergedFringesPath, 'mergedFringes', '-v7.3');
else
    mergedFringesPath = '';
end
save(mergedLayersPath, '-struct', 'mergedLayers', '-v7.3');
save(mergeMetaPath, 'mergeMeta', '-v7.3');

mergeInfo = struct();
mergeInfo.mergedDir = mergedDir;
mergeInfo.mergedFringesPath = mergedFringesPath;
mergeInfo.mergedLayersPath = mergedLayersPath;
mergeInfo.mergeMetaPath = mergeMetaPath;
mergeInfo.ownerMap = ownerMap;
mergeInfo.overlapCount = overlapCount;
mergeInfo.subvolMeta = subvolMeta;

fprintf('Merged subvolumes saved to:\n');
fprintf('  Layers: %s\n', mergedLayersPath);
if ~isempty(mergedFringesPath)
    fprintf('  Fringes: %s\n', mergedFringesPath);
else
    fprintf('  Fringes: not saved (source fringe MAT files not found)\n');
end
fprintf('  Meta: %s\n', mergeMetaPath);
end

function visualizeMergedISOSDebug(mergeInfo, datasetId, vol, experimentName)
if isempty(mergeInfo.mergedLayersPath) || exist(mergeInfo.mergedLayersPath, 'file') ~= 2
    warning('Merged layers file not found for debug visualization.');
    return;
end

S = load(mergeInfo.mergedLayersPath);
surfaceField = pickMergedISOSField(S);
if isempty(surfaceField)
    warning('No ISOS-related field found in merged layers file.');
    return;
end

isosMap = S.(surfaceField);
fig = figure('Color', 'w', 'Position', [100, 100, 1400, 900]);
imagesc(isosMap.');
axis image;
axis tight;
set(gca, 'YDir', 'normal');
colormap(gca, turbo);
colorbar;
hold on;

for i = 1:numel(mergeInfo.subvolMeta)
    meta = mergeInfo.subvolMeta(i);
    rectangle('Position', [meta.xRange(1), meta.yRange(1), numel(meta.xRange)-1, numel(meta.yRange)-1], ...
        'EdgeColor', 'w', 'LineWidth', 1.4, 'LineStyle', '--');
    text(meta.centerX, meta.centerY, sprintf('sub%d', meta.subvol), ...
        'Color', 'w', 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end

overlapMask = mergeInfo.overlapCount > 1;
if any(overlapMask(:))
    contour(overlapMask.', [1 1], 'k-', 'LineWidth', 1.0);
end

title(sprintf('Merged ISOS map | %s | d%d vol%02d | field=%s', experimentName, datasetId, vol, surfaceField), 'Interpreter', 'none');
xlabel('A-scan X');
ylabel('Frame Y');
hold off;

debugPath = fullfile(mergeInfo.mergedDir, sprintf('d%d_ISOS_merge_debug_vol%02d.png', datasetId, vol));
exportgraphics(fig, debugPath, 'Resolution', 180);
close(fig);

fprintf('  Debug ISOS merge visualization: %s\n', debugPath);
end

function fieldName = pickMergedISOSField(S)
candidates = {'ISOS_output', 'ISOS', 'ISOS_fit', 'ISOS_refined'};
fieldName = '';
for i = 1:numel(candidates)
    if isfield(S, candidates{i})
        fieldName = candidates{i};
        return;
    end
end
end

function Info = ensureMergeGeometry(Info)
if ~isfield(Info, 'subdivFactors') || isempty(Info.subdivFactors)
    Info.subdivFactors = [2 2];
end
if ~isfield(Info, 'numSubvolumes') || isempty(Info.numSubvolumes)
    Info.numSubvolumes = prod(Info.subdivFactors);
end
if ~isfield(Info, 'centerX') || isempty(Info.centerX)
    Info.centerX = round(linspace(Info.numImgLines/2, Info.numResampLines-Info.numImgLines/2, Info.subdivFactors(1)));
end
if ~isfield(Info, 'centerY') || isempty(Info.centerY)
    Info.centerY = round(linspace(Info.numImgFrames/2, Info.numScanFrames-Info.numImgFrames/2, Info.subdivFactors(2)));
end
end

function [ownerMap, overlapCount, subvolMeta] = buildOwnershipMap(Info, subvols)
fullW = Info.numResampLines;
fullH = Info.numScanFrames;
numSubvols = numel(subvols);

ownerMap = zeros(fullW, fullH, 'uint8');
overlapCount = zeros(fullW, fullH, 'uint8');
subvolMeta = repmat(struct( ...
    'subvol', [], ...
    'm', [], ...
    'n', [], ...
    'centerX', [], ...
    'centerY', [], ...
    'xRange', [], ...
    'yRange', [], ...
    'xStart', [], ...
    'xEnd', [], ...
    'yStart', [], ...
    'yEnd', []), 1, numSubvols);

for idx = 1:numSubvols
    subvol = subvols(idx);
    [m, n] = ind2sub(Info.subdivFactors, subvol);
    xStart = Info.centerX(m) - round(Info.numImgLines/2) + 1;
    yStart = Info.centerY(n) - round(Info.numImgFrames/2) + 1;
    xEnd = xStart + Info.numImgLines - 1;
    yEnd = yStart + Info.numImgFrames - 1;
    xRange = max(1, xStart):min(fullW, xEnd);
    yRange = max(1, yStart):min(fullH, yEnd);

    subvolMeta(idx).subvol = subvol;
    subvolMeta(idx).m = m;
    subvolMeta(idx).n = n;
    subvolMeta(idx).centerX = Info.centerX(m);
    subvolMeta(idx).centerY = Info.centerY(n);
    subvolMeta(idx).xRange = xRange;
    subvolMeta(idx).yRange = yRange;
    subvolMeta(idx).xStart = xStart;
    subvolMeta(idx).xEnd = xEnd;
    subvolMeta(idx).yStart = yStart;
    subvolMeta(idx).yEnd = yEnd;
end

[Xg, Yg] = ndgrid(1:fullW, 1:fullH);
bestDist = inf(fullW, fullH);

for idx = 1:numSubvols
    meta = subvolMeta(idx);
    coverMask = false(fullW, fullH);
    coverMask(meta.xRange, meta.yRange) = true;
    overlapCount = overlapCount + uint8(coverMask);

    dist2 = (Xg - meta.centerX).^2 + (Yg - meta.centerY).^2;
    assignMask = coverMask & (dist2 < bestDist);
    ownerMap(assignMask) = uint8(meta.subvol);
    bestDist(assignMask) = dist2(assignMask);
end
end

function mergedVol = copyOwnedVolumeData(mergedVol, localVol, ownerMap, subvolMeta)
xRange = subvolMeta.xRange;
yRange = subvolMeta.yRange;
localOwner = ownerMap(xRange, yRange) == subvolMeta.subvol;

for j = 1:numel(yRange)
    xMask = localOwner(:, j);
    if ~any(xMask)
        continue;
    end
    globalX = xRange(xMask);
    mergedVol(:, globalX, yRange(j)) = localVol(:, xMask, j);
end
end

function mergedSurf = copyOwnedSurfaceData(mergedSurf, localSurf, ownerMap, subvolMeta)
xRange = subvolMeta.xRange;
yRange = subvolMeta.yRange;
localOwner = ownerMap(xRange, yRange) == subvolMeta.subvol;

for j = 1:numel(yRange)
    xMask = localOwner(:, j);
    if ~any(xMask)
        continue;
    end
    globalX = xRange(xMask);
    mergedSurf(globalX, yRange(j)) = localSurf(xMask, j);
end
end
