clear;
close all;
clc;

root = 'D:\260122';
load(fullfile(root, 'cal\info.mat'), 'Info');
fileNames = {'d2.data','d4.data','d5.data'};
dataConfigDir = fullfile(root, 'data', 'raw', 'config');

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
Info.numEnFacePixels = 512;
Info.bgBW = 10;
Info.adaptiveBG = true;
Info.adaptiveBGOsc = true;
Info.doResampleA = false;
Info.doResampleB = true;
Info.doResampleBFilt = false;
Info.numResampLines = 2000;
Info.subdivFactors = [2 2];
Info.numImgLines = 1112;
Info.numImgFrames = 1112;
Info.noiseFloor = 0;
Info.dBRange = 40;
Info.dispCompParam = [1.44, -0.77];
Info.autoDisp = false;

Info.segmentFigureOn = false;
Info.debugDumpOn = true;
Info.debugDumpMaxFrames = 3;
Info.preISOSDebugOn = true;
Info.preISOSDebugMaxFrames = 100;
Info.preISOSSignalDumpOn = true;
Info.preISOSSignalDumpMaxFrames = 100;
Info.preISOSSignalDumpPadPx = 24;
Info.segmentSigma = [20e-3 20e-3 10e-3];
Info.GCLprct = [80 100];
Info.segmentOnly = true;

Info.mL_isosOffsetClip = false;
Info.mM_centerFirstFit = false;
Info.mN_localWindowSearch = false;
Info.preISOSFilterOn = false;
Info.preISOSRobustOn = false;
Info.mS_preRPEMorphOn = false;

Info.thrILM = 0.1;
Info.thrNFL = 10;
Info.thrISOS = 10;
Info.preISOSSearchOffsetSigmaMult = 4;
Info.preISOSNormDivisor = 60;

Info.CAOenable = false;
Info.CAOzMaxOrder = 4;
Info.CAOautoconv = true;
Info.CAOsaveProgress = false;
Info.ISAMenable = false;
Info.ISAMscanFactor = 1.254;
Info.ISAMautoOpt = false;
Info.ISAMscanFactorLB = 1;
Info.ISAMscanFactorUB = 2;
Info.ISAMsaveProgress = false;
Info.saveOriginal = false;
Info.saveIntensity = false;
Info.saveFlattened = false;
Info.saveRPELin = false;
Info.RPErange = [-40 9];
Info.savePhase = false;

Info.figurePos11 = getFigurePositions(1, [1,1]);
Info.figurePos12 = getFigurePositions(1, [1,2]);
Info.figurePos14 = getFigurePositions(1, [1,4]);
Info.figurePos21 = getFigurePositions(1, [2,1]);
Info.figurePos22 = getFigurePositions(1, [2,2]);
Info.figurePos24 = getFigurePositions(1, [2,4]);

if ~Info.doResampleB
    Info.numResampLines = Info.numScanLines;
else
    Info.resampBuniform = true;
    Info.resampTraceB = linspace(1,Info.numResampLines,Info.numScanLines);
end

Info.numSubvolumes = prod(Info.subdivFactors);
Info.centerX = round(linspace(Info.numImgLines/2, Info.numResampLines-Info.numImgLines/2, Info.subdivFactors(1)));
Info.centerY = round(linspace(Info.numImgFrames/2, Info.numScanFrames-Info.numImgFrames/2, Info.subdivFactors(2)));
Info.sigmaX = Info.segmentSigma(1)/Info.scanSize(1)*Info.numResampLines;
Info.sigmaY = Info.segmentSigma(2)/Info.scanSize(2)*Info.numScanFrames;
Info.sigmaZ = Info.segmentSigma(3)/Info.depthPerPixel;

configs = [
    struct('tag','t08_off3_n50','thrISOS',8,'offsetMult',3,'normDiv',50), ...
    struct('tag','t08_off4_n60','thrISOS',8,'offsetMult',4,'normDiv',60), ...
    struct('tag','t10_off3_n60','thrISOS',10,'offsetMult',3,'normDiv',60), ...
    struct('tag','t10_off4_n60','thrISOS',10,'offsetMult',4,'normDiv',60), ...
    struct('tag','t12_off4_n60','thrISOS',12,'offsetMult',4,'normDiv',60), ...
    struct('tag','t12_off5_n70','thrISOS',12,'offsetMult',5,'normDiv',70) ...
];

summary = repmat(struct('tag', '', 'experimentName', '', 'thrISOS', [], 'offsetMult', [], 'normDiv', []), 1, numel(configs));

vols = 1:Info.numVolumes;
subvols = 1:prod(Info.subdivFactors);

for c = 1:numel(configs)
    cfg = configs(c);
    InfoRun = Info;
    InfoRun.thrISOS = cfg.thrISOS;
    InfoRun.preISOSSearchOffsetSigmaMult = cfg.offsetMult;
    InfoRun.preISOSNormDivisor = cfg.normDiv;
    InfoRun.experimentName = ['baseline_' cfg.tag];

    fprintf('\n=== Running %s ===\n', InfoRun.experimentName);
    fprintf('  thrISOS=%g, offsetSigmaMult=%g, normDiv=%g\n', InfoRun.thrISOS, InfoRun.preISOSSearchOffsetSigmaMult, InfoRun.preISOSNormDivisor);

    for ii = 1:length(fileNames)
        if length(fileNames{ii}) > 5 && strcmp(fileNames{ii}(end-4:end), '.data')
            if exist(dataConfigDir, 'dir')
                dataFilePath = fullfile(dataConfigDir, fileNames{ii}(1:end-5));
            else
                dataFilePath = fullfile(root, fileNames{ii}(1:end-5));
            end
            MHzISAM_1050_ProcessWiderVolumes(dataFilePath, vols, subvols, InfoRun);
        end
    end

    summary(c).tag = cfg.tag;
    summary(c).experimentName = InfoRun.experimentName;
    summary(c).thrISOS = cfg.thrISOS;
    summary(c).offsetMult = cfg.offsetMult;
    summary(c).normDiv = cfg.normDiv;
end

outDir = fullfile(root, 'data', 'experiments', 'baseline_tuning');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
save(fullfile(outDir, 'baseline_tuning_configs.mat'), 'configs', 'summary');

fid = fopen(fullfile(outDir, 'baseline_tuning_configs.txt'), 'w');
if fid ~= -1
    fprintf(fid, 'Baseline preISOS tuning configurations\n\n');
    for c = 1:numel(summary)
        fprintf(fid, '%s\n', summary(c).experimentName);
        fprintf(fid, '  thrISOS = %g\n', summary(c).thrISOS);
        fprintf(fid, '  preISOSSearchOffsetSigmaMult = %g\n', summary(c).offsetMult);
        fprintf(fid, '  preISOSNormDivisor = %g\n\n', summary(c).normDiv);
    end
    fclose(fid);
end

fprintf('\nSaved baseline tuning config summary to %s\n', outDir);
