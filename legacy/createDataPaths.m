function paths = createDataPaths(root, datasetId, vol, subvol)
%CREATEDATAPATHS 표준화된 데이터 경로 생성 유틸리티
%   AI 실험 및 데이터 분석을 위한 디렉토리 구조에 맞는 경로 생성
%
%   디렉토리 구조:
%       data/
%       ├── raw/
%       │   ├── fringes/      # 원본 프린지 데이터
%       │   └── config/       # .ini 설정 파일, .data 파일
%       ├── processed/
%       │   ├── cao/
%       │   │   ├── base/     # 기본 CAO 처리 결과
%       │   │   ├── linear/   # 선형 CAO
%       │   │   ├── linear_r2/# 선형 R2 CAO
%       │   │   └── quad_xy/  # Quadratic XY CAO
%       │   └── layers/       # 레이어 세그멘테이션 결과
%       ├── metadata/         # Info.mat 메타데이터
%       ├── debug/            # CAO 디버그 데이터
%       └── images/           # TIF/PNG 이미지 파일
%           ├── intensity/    # B-scan 이미지
%           ├── enface/       # En-face 프로젝션 이미지
%           │   ├── prl/
%           │   ├── rnfl/
%           │   ├── gcl/
%           │   └── rpe/
%           ├── original/     # Original 이미지
%           └── flattened/    # Flattened 이미지
%
%   입력:
%       root      - 데이터 루트 경로 (예: 'D:\250325')
%       datasetId - 데이터셋 ID (정수, 예: 1, 2, ...)
%       vol       - 볼륨 인덱스 (스캔 인덱스)
%       subvol    - 서브볼륨 인덱스 (프레임 인덱스)
%
%   출력:
%       paths     - 모든 경로 정보를 담은 구조체
%
%   사용 예시:
%       paths = createDataPaths('D:\250325', 1, 1, 1);
%       save(paths.cao_base, 'CAOfilter');
%       save(paths.layers, 'ILM', 'NFL', 'ISOS', 'RPE');

arguments
    root (1,:) char
    datasetId (1,1) double {mustBePositive, mustBeInteger}
    vol (1,1) double {mustBePositive, mustBeInteger} = 1
    subvol (1,1) double {mustBePositive, mustBeInteger} = 1
end

%% 기본 경로 설정
dataPath = fullfile(root, 'data');

%% 디렉토리 구조 정의
dirStructure = struct();

% Raw 데이터 디렉토리
dirStructure.raw_fringes = fullfile(dataPath, 'raw', 'fringes');
dirStructure.raw_config = fullfile(dataPath, 'raw', 'config');

% Processed 데이터 디렉토리
dirStructure.cao_base = fullfile(dataPath, 'processed', 'cao', 'base');
dirStructure.cao_linear = fullfile(dataPath, 'processed', 'cao', 'linear');
dirStructure.cao_linear_r2 = fullfile(dataPath, 'processed', 'cao', 'linear_r2');
dirStructure.cao_quad_xy = fullfile(dataPath, 'processed', 'cao', 'quad_xy');
dirStructure.layers = fullfile(dataPath, 'processed', 'layers');
dirStructure.phase_stab = fullfile(dataPath, 'processed', 'phase_stab');

% Metadata 디렉토리
dirStructure.metadata = fullfile(dataPath, 'metadata');

% Debug 디렉토리
dirStructure.debug = fullfile(dataPath, 'debug');

% Images 디렉토리 (TIF/PNG용)
dirStructure.images_intensity = fullfile(dataPath, 'images', 'intensity');
dirStructure.images_enface_prl = fullfile(dataPath, 'images', 'enface', 'prl');
dirStructure.images_enface_rnfl = fullfile(dataPath, 'images', 'enface', 'rnfl');
dirStructure.images_enface_gcl = fullfile(dataPath, 'images', 'enface', 'gcl');
dirStructure.images_enface_rpe = fullfile(dataPath, 'images', 'enface', 'rpe');
dirStructure.images_original = fullfile(dataPath, 'images', 'original');
dirStructure.images_flattened = fullfile(dataPath, 'images', 'flattened');
dirStructure.images_phase = fullfile(dataPath, 'images', 'phase');

%% 모든 필요한 디렉토리 생성
dirFields = fieldnames(dirStructure);
for i = 1:length(dirFields)
    dirPath = dirStructure.(dirFields{i});
    if ~exist(dirPath, 'dir')
        mkdir(dirPath);
    end
end

%% 파일명 생성 헬퍼
datasetPrefix = sprintf('d%d', datasetId);
scanFrameSuffix = sprintf('%02d_%02d', vol, subvol);

%% 출력 구조체 생성
paths = struct();

% 디렉토리 경로들
paths.dirs = dirStructure;
paths.dataPath = dataPath;
paths.root = root;
paths.datasetId = datasetId;
paths.vol = vol;
paths.subvol = subvol;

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

% 레이어 세그멘테이션 결과 경로
paths.layers = fullfile(dirStructure.layers, ...
    sprintf('%s_Int_%s_Layers.mat', datasetPrefix, scanFrameSuffix));

% Phase stabilization cache 경로
paths.phaseStab = fullfile(dirStructure.phase_stab, ...
    sprintf('%s_PhaseStab_%s.mat', datasetPrefix, scanFrameSuffix));

% 메타데이터 경로
paths.info = fullfile(dirStructure.metadata, ...
    sprintf('%s_Info.mat', datasetPrefix));

% Debug 데이터 경로
paths.debug = fullfile(dirStructure.debug, ...
    sprintf('%s_CAO_Debug_%s.mat', datasetPrefix, scanFrameSuffix));

% 이미지 파일 경로 (TIF)
paths.img_intensity = fullfile(dirStructure.images_intensity, ...
    sprintf('%s_Int_%s.tif', datasetPrefix, scanFrameSuffix));
paths.img_original = fullfile(dirStructure.images_original, ...
    sprintf('%s_Orig_%s.tif', datasetPrefix, scanFrameSuffix));
paths.img_flattened = fullfile(dirStructure.images_flattened, ...
    sprintf('%s_IntFlat_%s.tif', datasetPrefix, scanFrameSuffix));
paths.img_phase = fullfile(dirStructure.images_phase, ...
    sprintf('%s_Phi_%s.tif', datasetPrefix, scanFrameSuffix));

% En-face 이미지 경로
paths.enface_prl = fullfile(dirStructure.images_enface_prl, ...
    sprintf('%s_EnFace_PRL_%s.tif', datasetPrefix, scanFrameSuffix));
paths.enface_rnfl = fullfile(dirStructure.images_enface_rnfl, ...
    sprintf('%s_EnFace_RNFL_%s.tif', datasetPrefix, scanFrameSuffix));
paths.enface_gcl = fullfile(dirStructure.images_enface_gcl, ...
    sprintf('%s_EnFace_GCL_%s.tif', datasetPrefix, scanFrameSuffix));
paths.enface_rpe = fullfile(dirStructure.images_enface_rpe, ...
    sprintf('%s_EnFace_RPE_%s.tif', datasetPrefix, scanFrameSuffix));

end
