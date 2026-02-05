clear;
close all;
clc;

%% Settings

root = 'E:\KAIST-DGIST\1_Oversampled_Noise_Shaping';
load(fullfile(root, 'cal\info.mat'),'Info');
fileNames = {};

% Scan Pattern Parameters
Info.numScanLines = 1260*16;
Info.numFlybackLines = 740*16;
Info.numScanFrames = 418;
Info.numFlybackFrames = 0;
Info.numVolumes = 1;
Info.scanSize = [1.5 0.5];

% Line and Frame Shift Settings
Info.initLineShift = 2000*16*5 + 84*16;
Info.bgLineShift = 2000*16*0 + 84*16;
Info.bgLines = 237*16*2;
Info.bgUseRef = false;
Info.trigDelay = 444;

% Processing Settings
Info.imgPixelsStart = 1;
Info.numImgPixels = 512;
Info.numEnFacePixels = 512;
Info.bgBW = 10;
Info.adaptiveBG = true;
Info.adaptiveBGOsc = true;
Info.doResampleA = false;
Info.doResampleB = true;
Info.doResampleBFilt = false;
Info.numResampLines = 1254;
Info.subdivFactors = [3 1];
Info.numImgLines = 418;
Info.numImgFrames = 418;

% Signal Window Parameters
Info.noiseFloor = 3;
Info.dBRange = 40;

% Dispersion Compensation Settings
Info.dispCompParam = [2.87, -1.50];
Info.autoDisp = false;

% Segmentation Parameters
Info.segmentFigureOn = false;
Info.segmentSigma = [20e-3 20e-3 10e-3]; % [sx sy sz] in mm
Info.GCLprct = [80 100];
Info.segmentOnly = false;

% Computational Adaptive Optics Settings
Info.CAOenable = false;
Info.CAOzMaxOrder = 4;
Info.CAOautoconv = true;
Info.CAOsaveProgress = true;

% ISAM Settings
Info.ISAMenable = false;
Info.ISAMscanFactor = 1.254;
Info.ISAMautoOpt = false;
Info.ISAMscanFactorLB = 1;
Info.ISAMscanFactorUB = 2;
Info.ISAMsaveProgress = true;

% Saving Option
Info.saveOriginal = false;
Info.saveIntensity = true;
Info.saveFlattened = false;
Info.saveRPELin = false;
Info.RPErange = [-40 9];
Info.savePhase = false;  

%% Process Loop
% Figure Positions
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

% Subvolume Parameters
Info.numSubvolumes = Info.subdivFactors(1)*Info.subdivFactors(2);
Info.centerX = round(linspace(Info.numImgLines/2, Info.numResampLines-Info.numImgLines/2, Info.subdivFactors(1)));
Info.centerY = round(linspace(Info.numImgFrames/2, Info.numScanFrames-Info.numImgFrames/2, Info.subdivFactors(2)));

% Segmentation Filter Size
Info.sigmaX = Info.segmentSigma(1)/Info.scanSize(1)*Info.numResampLines;
Info.sigmaY = Info.segmentSigma(2)/Info.scanSize(2)*Info.numScanFrames;
Info.sigmaZ = Info.segmentSigma(3)/Info.depthPerPixel;

rootdir = dir(root);
vols = 1:Info.numVolumes;
subvols = 1:prod(Info.subdivFactors);

if isempty(fileNames)
    for ii = 1:length(rootdir)
        if ~rootdir(ii).isdir && length(rootdir(ii).name) > 5 && strcmp(rootdir(ii).name(end-4:end), '.data')
            fileNames{end+1} = rootdir(ii).name;
        end
    end
end

for ii = 1:length(fileNames)
    if length(fileNames{ii}) > 5 && strcmp(fileNames{ii}(end-4:end), '.data')
        MHzISAM_1050_ProcessWiderVolumes(fullfile(root,fileNames{ii}(1:end-5)),vols,subvols,Info);
    end
end