clear;
close all;
clc;

%% Settings

root = 'D:\260122';
% Info 파일을 calibration 폴더에서 로드
load(fullfile(root, 'cal\info.mat'),'Info');
fileNames = {'d4.data','d2.data','d5.data'};

% 실행 모드 설정
Info.clusterOnly = false;

% 실험명 설정: 16분할 (4x4) 전용 디렉토리
Info.experimentName = 'preISOS_spatial_variance_16div_20pct_overlap';

experimentBaseDir = fullfile(root, 'data', 'experiments', Info.experimentName);
fprintf('Experiment: %s\n', Info.experimentName);
fprintf('Experiments dir: %s\n', experimentBaseDir);

% 데이터 파일이 있는 디렉토리 (새 구조)
dataConfigDir = fullfile(root, 'data', 'raw', 'config');

% Scan Pattern Parameters
Info.numScanLines = 168*16;
Info.numFlybackLines = (272-168)*16;
Info.numScanFrames = 2000;
Info.numFlybackFrames = 3;
Info.numVolumes = 1;
Info.scanSize = [2.4 2.4]; %scan size in mm 

% Line and Frame Shift Settings
Info.initLineShift = 272*16*5 + 56*16;
Info.bgLineShift = 272*16*0 + 56*16;
Info.bgLines = 272*16*2;
Info.bgUseRef = true;
Info.trigDelay = 478;

% Processing Settings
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
Info.subdivFactors = [4 4];    % 16개 subvolume (4x4)
Info.numImgLines = 800;        % 20% 오버랩 유지 (스트라이드 640px)
Info.numImgFrames = 800;       % 20% 오버랩 유지 (스트라이드 640px)

% Signal Window Parameters
Info.noiseFloor = 0;
Info.dBRange = 40;

% Dispersion Compensation Settings
Info.dispCompParam = [1.44, -0.77];
Info.autoDisp = false;

% Segmentation Parameters
Info.segmentFigureOn = true;
Info.debugSaveMode = 'ransac-only';
Info.debugDumpOn = false;
Info.debugDumpMaxFrames = 300;
Info.preISOSDebugOn = true;
Info.preISOSDebugMaxFrames = 300;
Info.preISOSSignalDumpOn = false;
Info.preISOSSignalDumpMaxFrames = 300;
Info.preISOSSignalDumpPadPx = 24;
Info.saveFrameSampleCount = 300;
Info.thrILM = 0.1;
Info.thrNFL = 10;
Info.thrISOS = 10;
Info.preISOSSearchOffsetSigmaMult = 4;
Info.preISOSNormDivisor = 60;
Info.preISOSClusterReplaceOn = false;
Info.preISOSTwoLoafReplaceOn = true;
Info.preISOSClusterNumClusters = 4;
Info.preISOSClusterMinArea = 150;
Info.preISOSClusterMorphClose = [9 25];
Info.preISOSClusterMorphOpen = [5 9];
Info.preISOSClusterRansacMaxIter = 200;
Info.preISOSClusterRansacResidualThrPx = 5;
Info.preISOSClusterRansacMaxPoints = 30000;
Info.preISOSTwoLoafMinGapPx = 3;
Info.preISOSTwoLoafUseUpperForNFL = false;
Info.outputUseISOSFit = true;
Info.preISOSRefineNearFitOn = true;
Info.preISOSRefineNearFitUpperPx = 2;
Info.preISOSRefineNearFitLowerPx = 4;
Info.preISOSRefineNearFitWinPx = 4;
Info.preISOSRefineMode = 'edge-crossing';
Info.segmentSigma = [20e-3 20e-3 10e-3]; % [sx sy sz] in mm
Info.GCLprct = [80 100];
Info.segmentOnly = true;

% ====== ISOS_offset outlier clipping (Method L) ======
Info.mL_isosOffsetClip = false;
Info.mL_clipMADmult    = 3;
Info.mL_medfiltKernel  = [5 5];

% ====== Center-first high-confidence fit expansion (Method M) ======
Info.mM_centerFirstFit    = false;
Info.mM_centerFracX       = 0.45;
Info.mM_centerFracY       = 0.55;
Info.mM_seedMADmult       = 2.5;
Info.mM_seedTolScale      = 0.75;
Info.mM_expandTolScale    = 1.00;
Info.mM_seedMinPoints     = 80;
Info.mM_seedMedfiltKernel = [9 9];

% ====== Local window + adaptive margin (Method N) ======
Info.mN_localWindowSearch = false;
Info.mN_anchorKernel      = 31;
Info.mN_marginSlopeGain   = 1.5;
Info.mN_marginCurvGain    = 2.0;
Info.mN_maxWinHalf        = 24;

% ====== preISOS filtering pipeline (Method P) ======
Info.preISOSFilterOn           = false;
Info.preISOSFilterProfileSpan  = 41;
Info.preISOSFilterGainCap      = 2.5;
Info.preISOSFilterLocalSpan    = 17;
Info.preISOSFilterEdgeSigma    = 1.2;
Info.preISOSFilterEdgeMADmult  = 2.5;
Info.preISOSFilterMinEdgeThr   = 0.75;

% ====== robust preISOS candidate path optimization (Method Q) ======
Info.preISOSRobustOn               = false;
Info.preISOSRobustTopK             = 4;
Info.preISOSRobustPriorKernel      = 31;
Info.preISOSRobustMaxStepPx        = 4;
Info.preISOSRobustTransitionWeight = 0.35;
Info.preISOSRobustPriorWeight      = 0.20;
Info.preISOSRobustDepthBias        = 0.05;

% ====== preRPE morphology + anatomical band refinement (Method S) ======
Info.mS_preRPEMorphOn = false;
Info.mS_gapMinUm = 20;
Info.mS_gapExpectedUm = 45;
Info.mS_gapMaxUm = 80;
Info.mS_rpeTolUm = 12;
Info.mS_rpeRefineWinPx = [];
Info.mS_isosRefineWinPx = [];
Info.mS_preRPEThrScale = 0.85;
Info.mS_preRPEMorphCloseKernel = [3 9 5];
Info.mS_preRPEMorphOpenKernel = [1 5 3];
Info.mS_preRPEMinComponent = 200;

% Computational Adaptive Optics Settings
Info.CAOenable = false;
Info.CAOzMaxOrder = 4;
Info.CAOautoconv = true;
Info.CAOsaveProgress = false;

% ISAM Settings
Info.ISAMenable = false;
Info.ISAMscanFactor = 1.254;
Info.ISAMautoOpt = false;
Info.ISAMscanFactorLB = 1;
Info.ISAMscanFactorUB = 2;
Info.ISAMsaveProgress = false;

% Saving Option
Info.saveOriginal = false;
Info.saveIntensity = false;
Info.saveFlattened = false;
Info.saveRPELin = false;
Info.RPErange = [-40 9];
Info.savePhase = false;

if Info.clusterOnly
    scriptDir = fileparts(mfilename('fullpath'));
    if ~contains(path, scriptDir)
        addpath(scriptDir);
    end

    fprintf('Cluster-only mode enabled. Segmentation pipeline is skipped.\n');
    visualize_intensity_cluster_d2_subvol1();
    return;
end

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
