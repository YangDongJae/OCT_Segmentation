clear;
close all;
clc;

%% Settings

root = 'D:\260122';
% Info 파일을 calibration 폴더에서 로드
load(fullfile(root, 'cal\info.mat'),'Info');
fileNames = {'d2.data','d4.data','d5.data'};

% 데이터 파일이 있는 디렉토리 (새 구조)
dataConfigDir = fullfile(root, 'data', 'raw', 'config');

% Scan Pattern Parameters
Info.numScanLines = 168*16;
Info.numFlybackLines = (272-168)*16;
Info.numScanFrames = 2000;
Info.numFlybackFrames = 3;
Info.numVolumes = 1;            % d2/d4/d5.data는 각 1볼륨만 포함
Info.scanSize = [2.4 2.4]; %scan size in mm 

% Line and Frame Shift Settings
Info.initLineShift = 272*16*5 + 56*16;
Info.bgLineShift = 272*16*0 + 56*16;
Info.bgLines = 237*16*2;
Info.bgUseRef = true;
Info.trigDelay = 478;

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
Info.numResampLines = 2000;
Info.subdivFactors = [2 2];    % 4개 subvolume으로 분할 (2x2)
Info.numImgLines = 1112;       % 약 20% 오버랩 (2000/1.8 ≈ 1112)
Info.numImgFrames = 1112;      % 약 20% 오버랩

% Signal Window Parameters
Info.noiseFloor = 0;
Info.dBRange = 40;

% Dispersion Compensation Settings
Info.dispCompParam = [1.44, -0.77];
Info.autoDisp = false;

% Segmentation Parameters
Info.segmentFigureOn = false;  % batch 모드 — debug images로 대체
Info.segmentSigma = [20e-3 20e-3 10e-3]; % [sx sy sz] in mm
Info.GCLprct = [80 100];
Info.segmentOnly = true;       % true: 세그멘테이션만 수행 후 종료

% ====== Focus compensation (Method N) ======
% Confocal gate roll-off correction: focus is at GCL, so ISOS signal is weak
Info.mN_focusComp   = true;    % enable confocal gate compensation
Info.mN_zR_mm       = 0.15;   % Rayleigh range (mm) — tune if needed
Info.mN_compFloor   = 0.05;   % minimum envelope (prevent div-by-zero)

% ====== Debug image saving ======
Info.saveDebugImages = true;   % save en-face + B-scan overlay images

% Computational Adaptive Optics Settings
Info.CAOenable = false;        % CAO 비활성화
Info.CAOzMaxOrder = 4;
Info.CAOautoconv = true;
Info.CAOsaveProgress = false;  % CAO 저장 비활성화

% ISAM Settings
Info.ISAMenable = false;       % ISAM 비활성화
Info.ISAMscanFactor = 1.254;
Info.ISAMautoOpt = false;
Info.ISAMscanFactorLB = 1;
Info.ISAMscanFactorUB = 2;
Info.ISAMsaveProgress = false; % ISAM 저장 비활성화

% Saving Option (모두 비활성화)
Info.saveOriginal = false;     % 원본 B-scan 저장 안함
Info.saveIntensity = false;    % 강도 이미지 저장 안함
Info.saveFlattened = false;    % 평탄화 이미지 저장 안함
Info.saveRPELin = false;       % RPE 선형화 저장 안함
Info.RPErange = [-40 9];
Info.savePhase = false;        % 위상 저장 안함  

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

% 새 디렉토리 구조에서 .data 파일 검색
if exist('dataConfigDir', 'var') && exist(dataConfigDir, 'dir')
    rootdir = dir(dataConfigDir);
else
    rootdir = dir(root);
end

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
        % 새 디렉토리 구조의 경로 사용
        if exist('dataConfigDir', 'var') && exist(dataConfigDir, 'dir')
            dataFilePath = fullfile(dataConfigDir, fileNames{ii}(1:end-5));
        else
            dataFilePath = fullfile(root, fileNames{ii}(1:end-5));
        end
        MHzISAM_1050_ProcessWiderVolumes(dataFilePath, vols, subvols, Info);
    end
end