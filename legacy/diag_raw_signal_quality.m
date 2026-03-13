clear;
close all;
clc;

root = 'D:\260122';
outDir = fullfile(root, 'data', 'experiments', 'raw_signal_quality');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

Info = loadMainInfo(root);
datasets = {'d2', 'd4', 'd5'};
frameIndices = unique(max(1, min(Info.numScanFrames, round([1, Info.numScanFrames/2, Info.numScanFrames]))));
centerRawStart = max(1, round((Info.numScanLines - Info.numImgLines)/2) + 1);
numRawLines = min(Info.numImgLines, Info.numScanLines - centerRawStart + 1);
histEdges = linspace(0, 65535, 257);
histCenters = (histEdges(1:end-1) + histEdges(2:end)) / 2;

results = struct([]);

for i = 1:numel(datasets)
    datasetName = datasets{i};
    fprintf('Analyzing %s raw signal quality...\n', datasetName);
    dFileName = fullfile(root, 'data', 'raw', 'config', datasetName);

    InfoLocal = Info;
    [InfoLocal.bgMean, InfoLocal.bgOsc, InfoLocal.trigDelay, InfoLocal.bgMeanFull] = computeBGSilent(dFileName, InfoLocal);
    InfoLocal.invNoiseProfile = 1 ./ computeNoiseSilent(dFileName, InfoLocal);
    kDisp = linspace(-1 + 2/InfoLocal.numUsedSamples, 1, InfoLocal.numUsedSamples).';
    InfoLocal.dispComp = InfoLocal.dispComp .* exp(-1i * (InfoLocal.dispCompParam(1) * kDisp.^2 + InfoLocal.dispCompParam(2) * kDisp.^3));
    InfoLocal.calib = InfoLocal.dispComp .* InfoLocal.spectralWindow;

    fid = fopen([dFileName '.data'], 'r', 'l');
    if fid == -1
        error('Could not open %s.data', dFileName);
    end

    rawHist = zeros(1, numel(histCenters));
    usedHist = zeros(1, numel(histCenters));
    rawProfiles = zeros(InfoLocal.numSamples, numel(frameIndices));
    usedProfiles = zeros(InfoLocal.numUsedSamples, numel(frameIndices));
    bsProfiles = zeros(InfoLocal.numUsedSamples, numel(frameIndices));
    depthProfiles = zeros(numel(InfoLocal.invNoiseProfile), numel(frameIndices));
    scaleFactors = zeros(numRawLines, numel(frameIndices));
    frameStats = struct([]);

    for k = 1:numel(frameIndices)
        frame = frameIndices(k);
        rawFrame = readRawFrameChunk(fid, frame, centerRawStart, numRawLines, InfoLocal);
        usedFrame = rawFrame(InfoLocal.usedSamples, :);
        [bgSubFrame, scaleA] = subtractBackground(usedFrame, InfoLocal);
        calibFrame = bgSubFrame .* InfoLocal.calib;
        imgCalib = ifft(calibFrame) .* InfoLocal.invNoiseProfile;

        rawHist = rawHist + histcounts(rawFrame(:), histEdges);
        usedHist = usedHist + histcounts(usedFrame(:), histEdges);
        rawProfiles(:, k) = mean(rawFrame, 2);
        usedProfiles(:, k) = mean(usedFrame, 2);
        bsProfiles(:, k) = std(bgSubFrame, 0, 2);
        depthProfiles(:, k) = mean(abs(imgCalib), 2);
        scaleFactors(:, k) = scaleA(:);

        frameStats(k).frame = frame;
        frameStats(k).rawMean = mean(rawFrame(:));
        frameStats(k).rawStd = std(rawFrame(:));
        frameStats(k).usedMean = mean(usedFrame(:));
        frameStats(k).usedStd = std(usedFrame(:));
        frameStats(k).bgSubStd = std(bgSubFrame(:));
        frameStats(k).imgP99 = prctile(abs(imgCalib(:)), 99);
        frameStats(k).imgMax = max(abs(imgCalib(:)));
        frameStats(k).scaleMedian = median(scaleA);
    end

    fclose(fid);

    avgRawProfile = mean(rawProfiles, 2);
    avgUsedProfile = mean(usedProfiles, 2);
    avgBSProfile = mean(bsProfiles, 2);
    avgDepthProfile = mean(depthProfiles, 2);
    shallowBand = 1:max(5, round(0.10 * numel(avgDepthProfile)));
    deepBand = max(1, round(0.60 * numel(avgDepthProfile))):max(1, round(0.85 * numel(avgDepthProfile)));
    depthDecayRatio = mean(avgDepthProfile(deepBand)) / max(mean(avgDepthProfile(shallowBand)), eps);

    results(i).dataset = datasetName;
    results(i).frameIndices = frameIndices;
    results(i).rawHist = rawHist;
    results(i).usedHist = usedHist;
    results(i).rawProfiles = rawProfiles;
    results(i).usedProfiles = usedProfiles;
    results(i).bsProfiles = bsProfiles;
    results(i).depthProfiles = depthProfiles;
    results(i).avgRawProfile = avgRawProfile;
    results(i).avgUsedProfile = avgUsedProfile;
    results(i).avgBSProfile = avgBSProfile;
    results(i).avgDepthProfile = avgDepthProfile;
    results(i).frameStats = frameStats;
    results(i).scaleFactors = scaleFactors;
    results(i).depthDecayRatio = depthDecayRatio;
    results(i).rawStdMean = mean([frameStats.rawStd]);
    results(i).bgSubStdMean = mean([frameStats.bgSubStd]);
    results(i).imgP99Mean = mean([frameStats.imgP99]);
    results(i).imgMaxMean = mean([frameStats.imgMax]);
end

save(fullfile(outDir, 'raw_signal_quality_metrics.mat'), 'results', 'histCenters', 'histEdges', 'frameIndices', '-v7.3');
writeSummary(outDir, results);
makeSummaryFigure(outDir, results, histCenters);

fprintf('Saved raw signal diagnostics to %s\n', outDir);

function Info = loadMainInfo(root)
load(fullfile(root, 'cal\info.mat'), 'Info');
Info.numScanLines = 168*16;
Info.numFlybackLines = (272-168)*16;
Info.numScanFrames = 2000;
Info.numFlybackFrames = 3;
Info.numVolumes = 1;
Info.scanSize = [2.4 2.4];
Info.initLineShift = 272*16*5 + 56*16;
Info.bgLineShift = 272*16*0 + 56*16;
Info.bgLines = 272*16*2;
Info.bgUseRef = true;
Info.trigDelay = 478;
Info.imgPixelsStart = 67;
Info.numImgPixels = 512;
Info.numImgLines = 1112;
Info.numImgFrames = 1112;
Info.bgBW = 10;
Info.adaptiveBG = true;
Info.adaptiveBGOsc = true;
Info.doResampleA = false;
Info.doResampleB = true;
Info.noiseFloor = 0;
Info.dBRange = 40;
Info.dispCompParam = [1.44, -0.77];
Info.autoDisp = false;
end

function [bgMean, bgOsc, trigDelay, bgMeanFull] = computeBGSilent(dFileName, Info)
fid = fopen([dFileName '.data'], 'r', 'l');
if fid == -1
    error('Could not open %s.data', dFileName);
end

fseek(fid, 2*(Info.trigDelay + Info.numSamples*Info.bgLineShift), 'bof');
bgFrame = fread(fid, [Info.numSamples, Info.bgLines], 'uint16=>double');

if Info.bgUseRef && any(Info.bgRef ~= 0)
    bgRef = Info.bgRef - 2^15;
    bgMeanTmp = mean(bgFrame, 2) - 2^15;
    [~, shift] = alignFringe(bgMeanTmp, bgRef, 32);
    trigDelay = Info.trigDelay - shift;
    fseek(fid, 2*(trigDelay + Info.numSamples*Info.bgLineShift), 'bof');
    bgFrame = fread(fid, [Info.numSamples, Info.bgLines], 'uint16=>double');
else
    trigDelay = Info.trigDelay;
end

bgMeanFull = mean(bgFrame, 2);
bgMean = bgMeanFull(Info.usedSamples);
bgFrame = bgFrame(Info.usedSamples, :);

bgFrameRes = imfilter(bgFrame - repmat(bgMean, [1 Info.bgLines]), 1/501 * ones(1, 501), 'conv', 'same');
bgFrameResSum = sum(abs(bgFrameRes), 1);
[pxx, f] = plomb(bgFrameResSum, 1:Info.bgLines);
[val, loc] = max(pxx);
if val > 2 * pxx(1)
    T = round(1 / f(loc));
    L = T * floor(Info.bgLines / T);
    BgFrameRes = fft(bgFrameRes(:,1:L), [], 2);
    bgOsc = BgFrameRes(:,1 + L / T);
    amp = max(abs(bgOsc));
    theta = sum(bgOsc) / abs(sum(bgOsc));
    bgOsc = real(bgOsc / amp / theta);
else
    bgOsc = zeros(size(bgMean));
end

fclose(fid);
end

function noiseProfile = computeNoiseSilent(dFileName, Info)
fid = fopen([dFileName '.data'], 'r', 'l');
if fid == -1
    error('Could not open %s.data', dFileName);
end
fseek(fid, 2*(Info.trigDelay + Info.numSamples*Info.bgLineShift), 'bof');
bgFrame = fread(fid, [Info.numSamples, Info.bgLines], 'uint16=>double');
bgFrame = bgFrame(Info.usedSamples, :);

if Info.adaptiveBG
    denom = sum((Info.bgMean - 2^15).^2, 1);
    for line = 1:Info.bgLines
        a = sum((bgFrame(:,line) - 2^15) .* (Info.bgMean - 2^15)) / denom;
        bgFrame(:,line) = (bgFrame(:,line) - 2^15) / a - Info.bgMean + 2^15;
    end
else
    bgFrame = bgFrame - repmat(Info.bgMean, [1 size(bgFrame, 2)]);
end

if Info.adaptiveBGOsc && any(Info.bgOsc ~= 0)
    denomOsc = sum(Info.bgOsc.^2);
    for line = 1:Info.bgLines
        a = sum(bgFrame(:,line) .* Info.bgOsc) / denomOsc;
        bgFrame(:,line) = bgFrame(:,line) - a * Info.bgOsc;
    end
end

if Info.doResampleA
    bgFrame = interp1(Info.resampTraceA, bgFrame, linspace(0,1,Info.numUsedSamples).', 'spline');
end

bgFrameCalib = bgFrame .* repmat(Info.dispComp .* Info.spectralWindow, [1, Info.bgLines]);
noiseProfile = Info.numUsedSamples / Info.numFTSamples / 0.9265 * sgolayfilt(std(abs(ifft(bgFrameCalib)), 0, 2), 3, 51) * 10^(Info.noiseFloor/20);

fclose(fid);
end

function rawFrame = readRawFrameChunk(fid, frame, firstRawLine, numRawLines, Info)
lineIdx = Info.initLineShift + (frame - 1) * (Info.numScanLines + Info.numFlybackLines) + firstRawLine - 1;
fseek(fid, 2*(Info.trigDelay + Info.numSamples * (lineIdx - 1)), 'bof');
rawFrame = fread(fid, [Info.numSamples, numRawLines], 'uint16=>double');
end

function [fringesBS, a] = subtractBackground(fringes, Info)
if Info.adaptiveBG
    denom = sum((Info.bgMean - 2^15).^2, 1);
    a = sum((fringes - 2^15) .* (Info.bgMean - 2^15), 1) ./ denom;
    fringesBS = (fringes - 2^15) ./ a - (Info.bgMean - 2^15);
else
    a = ones(1, size(fringes, 2));
    fringesBS = fringes - Info.bgMean;
end

if Info.adaptiveBGOsc && any(Info.bgOsc ~= 0)
    denomOsc = sum(Info.bgOsc.^2);
    oscA = sum(fringesBS .* Info.bgOsc, 1) ./ denomOsc;
    fringesBS = fringesBS - oscA .* Info.bgOsc;
end
end

function writeSummary(outDir, results)
summaryFile = fullfile(outDir, 'raw_signal_quality_summary.txt');
fid = fopen(summaryFile, 'w');
for i = 1:numel(results)
    r = results(i);
    fprintf(fid, '%s\n', upper(r.dataset));
    fprintf(fid, '  frames = %s\n', mat2str(r.frameIndices));
    fprintf(fid, '  mean raw std = %.2f\n', r.rawStdMean);
    fprintf(fid, '  mean bg-sub std = %.2f\n', r.bgSubStdMean);
    fprintf(fid, '  mean img p99 = %.2f\n', r.imgP99Mean);
    fprintf(fid, '  mean img max = %.2f\n', r.imgMaxMean);
    fprintf(fid, '  depth decay ratio (deep/shallow) = %.4f\n', r.depthDecayRatio);
    for k = 1:numel(r.frameStats)
        fs = r.frameStats(k);
        fprintf(fid, '    frame %4d | rawStd=%.2f usedStd=%.2f bgSubStd=%.2f imgP99=%.2f imgMax=%.2f scaleMed=%.3f\n', ...
            fs.frame, fs.rawStd, fs.usedStd, fs.bgSubStd, fs.imgP99, fs.imgMax, fs.scaleMedian);
    end
    fprintf(fid, '\n');
end
fclose(fid);
end

function makeSummaryFigure(outDir, results, histCenters)
fig = figure('Visible', 'off', 'Position', [100, 100, 1600, 1000]);
colors = lines(numel(results));

subplot(2,2,1); hold on;
for i = 1:numel(results)
    plot(histCenters, results(i).usedHist / max(sum(results(i).usedHist), eps), 'LineWidth', 1.3, 'Color', colors(i,:));
end
xlabel('Raw used-sample value'); ylabel('Normalized histogram'); title('Raw signal histogram'); grid on;
legend({results.dataset}, 'Location', 'best');

subplot(2,2,2); hold on;
for i = 1:numel(results)
    plot(results(i).avgUsedProfile, 'LineWidth', 1.3, 'Color', colors(i,:));
end
xlabel('Sample index'); ylabel('Mean raw value'); title('Mean raw sample profile'); grid on;
legend({results.dataset}, 'Location', 'best');

subplot(2,2,3); hold on;
for i = 1:numel(results)
    plot(results(i).avgBSProfile, 'LineWidth', 1.3, 'Color', colors(i,:));
end
xlabel('Sample index'); ylabel('STD after BG subtraction'); title('BG-subtracted fluctuation profile'); grid on;
legend({results.dataset}, 'Location', 'best');

subplot(2,2,4); hold on;
for i = 1:numel(results)
    plot(20*log10(results(i).avgDepthProfile + eps), 'LineWidth', 1.3, 'Color', colors(i,:));
end
xlabel('Depth index'); ylabel('Mean calibrated magnitude (dB)'); title('Depth profile after calibration'); grid on;
legend({results.dataset}, 'Location', 'best');

sgtitle('Raw signal quality comparison: d2 vs d4 vs d5', 'FontWeight', 'bold');
exportgraphics(fig, fullfile(outDir, 'raw_signal_quality_summary.png'), 'Resolution', 180);
close(fig);
end
