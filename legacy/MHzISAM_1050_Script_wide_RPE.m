clear;
close all;
clc;

%% Settings

root = 'D:\260122';
% Info 파일을 calibration 폴더에서 로드
load(fullfile(root, 'cal\info.mat'),'Info');
fileNames = {'d5.data'};

% 실행 모드 설정
Info.clusterOnly = false;

% 실험명 설정 (모든 출력이 experiments/{experimentName}/ 하위에 저장됨)
if Info.clusterOnly
    Info.experimentName = 'intensity_cluster_two_loaf_d2_subvol1to4_k4_intensity_only';
else
    Info.experimentName = 'preISOS_lower_loaf_poly33_narrowband_edgecross_refine';
end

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
Info.numVolumes = 1;            % d5.data는 1볼륨만 포함
Info.scanSize = [2.4 2.4]; %scan size in mm 

% Line and Frame Shift Settings
Info.initLineShift = 272*16*5 + 56*16;
Info.bgLineShift = 272*16*0 + 56*16;
Info.bgLines = 272*16*2;
Info.bgUseRef = true;
Info.trigDelay = 478;

% Processing Settings
Info.imgPixelsStart = 67;   % 위쪽 shallow 영역을 덜 보고 더 깊은 방향으로 고정 이동
Info.numImgPixels = 512;   % 메모리 폭증을 피하기 위해 높이는 유지/축소
Info.numEnFacePixels = 512;
Info.bgBW = 10;
Info.adaptiveBG = true;
Info.adaptiveBGOsc = true;
Info.doResampleA = false;
Info.doResampleB = true;
Info.doResampleBFilt = false;
Info.numResampLines = 2000;
Info.subdivFactors = [2 2];    % 4개 subvolume으로 분할 (2x2)
Info.numImgLines = 1112;        % 20% 오버랩 유지 (스트라이드 320px)
Info.numImgFrames = 1112;       % 20% 오버랩 유지 (스트라이드 320px)

% Signal Window Parameters
Info.noiseFloor = 0;
Info.dBRange = 40;

% Dispersion Compensation Settings
Info.dispCompParam = [1.44, -0.77];
Info.autoDisp = false;

% Segmentation Parameters
Info.segmentFigureOn = true;    % 세그멘테이션 진행도 프레임별 시각화 ON
Info.debugSaveMode = 'ransac-only'; % debug에서는 RANSAC 포인트 overlay 이미지만 저장
Info.debugDumpOn = false;       % Raw signal/stage dump 비활성화
Info.debugDumpMaxFrames = 300;  % 균등 샘플 300프레임 저장
Info.preISOSDebugOn = true;     % preISOS 실패 원인 추적용 디버그 저장
Info.preISOSDebugMaxFrames = 300; % 균등 샘플 300프레임 저장
Info.preISOSSignalDumpOn = false;      % signal dump 비활성화
Info.preISOSSignalDumpMaxFrames = 300;  % signal dump 균등 샘플 수
Info.preISOSSignalDumpPadPx = 24;     % detected ISOS 아래로 추가 저장할 depth margin (px)
Info.saveFrameSampleCount = 300;      % b-scan/debug 저장용 균등 샘플 수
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
Info.segmentOnly = true;       % true: 세그멘테이션만 수행 후 종료

% ====== ISOS_offset outlier clipping (Method L) ======
Info.mL_isosOffsetClip = false;   % baseline 복귀: clipping 비활성화
Info.mL_clipMADmult    = 3;       % outlier threshold = median ± 3*MAD
Info.mL_medfiltKernel  = [5 5];   % medfilt2 kernel for replacement values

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
Info.preISOSFilterProfileSpan  = 41;   % depth equalization profile smoothing span
Info.preISOSFilterGainCap      = 2.5;  % depth equalization gain cap
Info.preISOSFilterLocalSpan    = 17;   % local normalization span along z
Info.preISOSFilterEdgeSigma    = 1.2;  % Gaussian smoothing sigma before derivative
Info.preISOSFilterEdgeMADmult  = 2.5;  % adaptive threshold multiplier on filtered edge metric
Info.preISOSFilterMinEdgeThr   = 0.75; % minimum threshold after filtering

% ====== robust preISOS candidate path optimization (Method Q) ======
Info.preISOSRobustOn               = false;
Info.preISOSRobustTopK             = 4;    % per-A-line candidate count
Info.preISOSRobustPriorKernel      = 31;   % prior smoothing kernel along x
Info.preISOSRobustMaxStepPx        = 4;    % maximum inter-column step in DP
Info.preISOSRobustTransitionWeight = 0.35; % smoothness penalty weight
Info.preISOSRobustPriorWeight      = 0.20; % deviation penalty from smoothed prior
Info.preISOSRobustDepthBias        = 0.05; % slight penalty for deeper candidates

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