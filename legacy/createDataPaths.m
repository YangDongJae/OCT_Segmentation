function paths = createDataPaths(root, datasetId, vol, subvol, experimentName)
%CREATEDATAPATHS 표준화된 데이터 경로 생성 유틸리티
%   AI 실험 및 데이터 분석을 위한 디렉토리 구조에 맞는 경로 생성
%
%   디렉토리 구조:
%       data/
%       ├── raw/
%       │   ├── fringes/          # 원본 프린지 데이터 (공유)
%       │   └── config/           # .ini/.data 파일 (공유)
%       ├── processed/
%       │   ├── cao/              # CAO 결과 (공유)
%       │   └── phase_stab/       # Phase stabilization cache (공유)
%       ├── metadata/             # Info.mat 메타데이터
%       ├── debug/                # CAO 디버그 데이터
%       └── experiments/
%           └── {experimentName}/
%               ├── layers/       # 세그멘테이션 결과 (.mat)
%               ├── bscan/        # B-scan + segmentation overlay (.png)
%               │   └── d2/
%               │       └── d2_vol01_sub01/  # 데이터셋 + 서브볼륨별 하위 폴더
%               ├── enface/       # En-face 프로젝션 (.tif)
%               │   └── d2/
%               │       └── d2_vol01_sub01/  # 데이터셋 + 서브볼륨별 하위 폴더
%               └── debug/        # 세그멘테이션 디버그 이미지 (.png)
%                   └── d2/
%                       └── d2_vol01_sub01/  # 데이터셋 + 서브볼륨별 하위 폴더
%
%   입력:
%       root           - 데이터 루트 경로 (예: 'D:\260122')
%       datasetId      - 데이터셋 ID (정수)
%       vol            - 볼륨 인덱스
%       subvol         - 서브볼륨 인덱스
%       experimentName - 실험명 (예: 'baseline', 'mL_clip3')
%
%   출력:
%       paths     - 모든 경로 정보를 담은 구조체

arguments
    root (1,:) char
    datasetId (1,1) double {mustBePositive, mustBeInteger}
    vol (1,1) double {mustBePositive, mustBeInteger} = 1
    subvol (1,1) double {mustBePositive, mustBeInteger} = 1
    experimentName (1,:) char = 'default'
end

%% 기본 경로 설정
dataPath = fullfile(root, 'data');

%% 실험 디렉토리 기반 경로 설정
expBase = fullfile(dataPath, 'experiments', experimentName);

%% 파일명/디렉토리명 생성 헬퍼
datasetPrefix = sprintf('d%d', datasetId);
subvolFolder = sprintf('%s_vol%02d_sub%02d', datasetPrefix, vol, subvol);

%% 디렉토리 구조 정의
dirStructure = struct();

% Raw 데이터 디렉토리 (공유 - 실험 간 변하지 않음)
dirStructure.raw_fringes = fullfile(dataPath, 'raw', 'fringes');
dirStructure.raw_config = fullfile(dataPath, 'raw', 'config');

% Processed 데이터 디렉토리 (CAO/phase_stab은 공유)
dirStructure.cao_base = fullfile(dataPath, 'processed', 'cao', 'base');
dirStructure.cao_linear = fullfile(dataPath, 'processed', 'cao', 'linear');
dirStructure.cao_linear_r2 = fullfile(dataPath, 'processed', 'cao', 'linear_r2');
dirStructure.cao_quad_xy = fullfile(dataPath, 'processed', 'cao', 'quad_xy');
dirStructure.phase_stab = fullfile(dataPath, 'processed', 'phase_stab');

% 실험별 디렉토리
dirStructure.layers = fullfile(expBase, 'layers');

% --- Flat 디렉토리 (모든 서브볼륨 파일이 하나의 폴더에 모임; 파일명에 vol/sub 인코딩) ---
% 유지보수 편의를 위해 데이터셋 단위까지만 폴더 분리
dirStructure.bscan = fullfile(expBase, 'bscan', datasetPrefix);
dirStructure.enface = fullfile(expBase, 'enface', datasetPrefix);
dirStructure.phase_stab_compare = fullfile(expBase, 'phase_stab_compare', datasetPrefix);

% --- Nested 디렉토리 (서브볼륨당 다수 파일이 생성되어 유지) ---
dirStructure.seg_debug = fullfile(expBase, 'debug', datasetPrefix, subvolFolder);
dirStructure.raw_dump = fullfile(dirStructure.seg_debug, 'raw_dump');
dirStructure.stage_dump = fullfile(dirStructure.seg_debug, 'stage_dump');

% Voronoi ownership map (dataset/vol 단위 1회) — phase_stab_compare 옆 voronoi/ 폴더
dirStructure.voronoi = fullfile(expBase, 'phase_stab_compare', datasetPrefix, '_voronoi');

% Metadata 디렉토리
dirStructure.metadata = fullfile(dataPath, 'metadata');

% Debug 디렉토리 (CAO용)
dirStructure.debug = fullfile(dataPath, 'debug');

%% 모든 필요한 디렉토리 생성
dirFields = fieldnames(dirStructure);
for i = 1:length(dirFields)
    dirPath = dirStructure.(dirFields{i});
    if ~exist(dirPath, 'dir')
        mkdir(dirPath);
    end
end

%% 파일명 생성 헬퍼
scanFrameSuffix = sprintf('vol%02d_sub%02d', vol, subvol);

%% 출력 구조체 생성
paths = struct();

% 디렉토리 경로들
paths.dirs = dirStructure;
paths.dataPath = dataPath;
paths.root = root;
paths.datasetId = datasetId;
paths.vol = vol;
paths.subvol = subvol;
paths.experimentName = experimentName;
paths.expBase = expBase;

% Raw 데이터 파일 경로
paths.fringes = fullfile(dirStructure.raw_fringes, ...
    sprintf('%s_Fringes_%s.mat', datasetPrefix, scanFrameSuffix));
paths.config_ini = fullfile(dirStructure.raw_config, ...
    sprintf('%s.ini', datasetPrefix));
paths.config_data = fullfile(dirStructure.raw_config, ...
    sprintf('%s.data', datasetPrefix));

% CAO 처리 결과 파일 경로
paths.cao_base = fullfile(dirStructure.cao_base, ...
    sprintf('%s_Int_%s_CAO.mat', datasetPrefix, scanFrameSuffix));
paths.cao_linear = fullfile(dirStructure.cao_linear, ...
    sprintf('%s_Int_%s_CAO_Linear.mat', datasetPrefix, scanFrameSuffix));
paths.cao_linear_r2 = fullfile(dirStructure.cao_linear_r2, ...
    sprintf('%s_Int_%s_CAO_LinearR2.mat', datasetPrefix, scanFrameSuffix));
paths.cao_quad_xy = fullfile(dirStructure.cao_quad_xy, ...
    sprintf('%s_Int_%s_CAO_QuadXY.mat', datasetPrefix, scanFrameSuffix));

% 레이어 세그멘테이션 결과 경로 (실험별)
paths.layers = fullfile(dirStructure.layers, ...
    sprintf('%s_Int_%s_Layers.mat', datasetPrefix, scanFrameSuffix));

% Phase stabilization cache 경로 (기본값, MHzISAM_1050_ProcessWiderVolumes.m에서 오버라이드됨)
paths.phaseStab = fullfile(dirStructure.phase_stab, ...
    sprintf('%s_PhaseStab_%s.mat', datasetPrefix, scanFrameSuffix));

% CumPhase 경로 (기본값, MHzISAM_1050_ProcessWiderVolumes.m에서 오버라이드됨)
paths.cumPhase = fullfile(dirStructure.phase_stab, ...
    sprintf('%s_CumPhase_%s.mat', datasetPrefix, scanFrameSuffix));

% 메타데이터 경로
paths.info = fullfile(dirStructure.metadata, ...
    sprintf('%s_Info.mat', datasetPrefix));

% Debug 데이터 경로 (CAO)
paths.debug = fullfile(dirStructure.debug, ...
    sprintf('%s_CAO_Debug_%s.mat', datasetPrefix, scanFrameSuffix));

% === 실험별 이미지 경로 ===

% B-scan with segmentation overlay (실험별)
paths.bscan_dir = dirStructure.bscan;
paths.bscan_prefix = fullfile(dirStructure.bscan, ...
    sprintf('%s_Bscan_%s', datasetPrefix, scanFrameSuffix));

% En-face 이미지 경로 (실험별)
paths.enface_isos = fullfile(dirStructure.enface, ...
    sprintf('%s_EnFace_ISOS_%s.tif', datasetPrefix, scanFrameSuffix));
paths.enface_isos_fit = fullfile(dirStructure.enface, ...
    sprintf('%s_EnFace_ISOSFit_%s.tif', datasetPrefix, scanFrameSuffix));
paths.enface_rpe = fullfile(dirStructure.enface, ...
    sprintf('%s_EnFace_RPE_%s.tif', datasetPrefix, scanFrameSuffix));
paths.enface_prl = fullfile(dirStructure.enface, ...
    sprintf('%s_EnFace_PRL_%s.tif', datasetPrefix, scanFrameSuffix));
paths.enface_rnfl = fullfile(dirStructure.enface, ...
    sprintf('%s_EnFace_RNFL_%s.tif', datasetPrefix, scanFrameSuffix));
paths.enface_gcl = fullfile(dirStructure.enface, ...
    sprintf('%s_EnFace_GCL_%s.tif', datasetPrefix, scanFrameSuffix));

% 세그멘테이션 디버그 이미지 경로 (실험별)
paths.seg_debug_dir = dirStructure.seg_debug;
paths.seg_debug_prefix = fullfile(dirStructure.seg_debug, ...
    sprintf('%s_Seg_%s', datasetPrefix, scanFrameSuffix));
paths.raw_dump_dir = dirStructure.raw_dump;
paths.raw_dump_prefix = fullfile(dirStructure.raw_dump, ...
    sprintf('%s_RawDump_%s', datasetPrefix, scanFrameSuffix));
paths.stage_dump_dir = dirStructure.stage_dump;
paths.stage_dump_prefix = fullfile(dirStructure.stage_dump, ...
    sprintf('%s_StageDump_%s', datasetPrefix, scanFrameSuffix));
paths.debug_log = fullfile(dirStructure.seg_debug, ...
    sprintf('%s_DebugLog_%s.txt', datasetPrefix, scanFrameSuffix));

% === 하위 호환 경로 (saveIntensity/saveOriginal 등 활성 시 사용) ===
paths.img_intensity = fullfile(dirStructure.bscan, ...
    sprintf('%s_Int_%s.tif', datasetPrefix, scanFrameSuffix));
paths.img_original = fullfile(dirStructure.bscan, ...
    sprintf('%s_Orig_%s.tif', datasetPrefix, scanFrameSuffix));
paths.img_flattened = fullfile(dirStructure.bscan, ...
    sprintf('%s_IntFlat_%s.tif', datasetPrefix, scanFrameSuffix));
paths.img_phase = fullfile(dirStructure.bscan, ...
    sprintf('%s_Phi_%s.tif', datasetPrefix, scanFrameSuffix));

% === Phase stabilization 비교 이미지 (per-subvol) ===
paths.phase_stab_compare_dir = dirStructure.phase_stab_compare;
paths.phase_stab_proj_png = fullfile(dirStructure.phase_stab_compare, ...
    sprintf('%s_PhaseStab_EnfaceProj_%s.png', datasetPrefix, scanFrameSuffix));
paths.phase_stab_proj_tif = fullfile(dirStructure.phase_stab_compare, ...
    sprintf('%s_PhaseStab_EnfaceProj_%s.tif', datasetPrefix, scanFrameSuffix));
paths.phase_stab_proj_phase_png = fullfile(dirStructure.phase_stab_compare, ...
    sprintf('%s_PhaseStab_EnfaceProjPhase_%s.png', datasetPrefix, scanFrameSuffix));
paths.phase_stab_sqrtint_png = fullfile(dirStructure.phase_stab_compare, ...
    sprintf('%s_PhaseStab_EnfaceSqrtInt_%s.png', datasetPrefix, scanFrameSuffix));
paths.phase_stab_sqrtint_tif = fullfile(dirStructure.phase_stab_compare, ...
    sprintf('%s_PhaseStab_EnfaceSqrtInt_%s.tif', datasetPrefix, scanFrameSuffix));

% Voronoi ownership map (dataset/vol-level)
paths.voronoi_dir = dirStructure.voronoi;
paths.voronoi_png = fullfile(dirStructure.voronoi, ...
    sprintf('%s_Voronoi_vol%02d.png', datasetPrefix, vol));
paths.voronoi_mat = fullfile(dirStructure.voronoi, ...
    sprintf('%s_Voronoi_vol%02d.mat', datasetPrefix, vol));

end
