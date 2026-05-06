function MHzISAM_1050_ProcessWiderVolumes(dFileName, vols, subvols, Info)
%% Processing Prep

dFileNameDisp = dFileName;
dFileNameDisp(strfind(dFileNameDisp,'\')) = '/';
fprintf(['Processing ' dFileNameDisp '.data\n']);

% 데이터셋 ID 추출 (파일명에서 'd숫자' 패턴 추출)
[~, baseName] = fileparts(dFileName);
datasetMatch = regexp(baseName, '^d(\d+)', 'tokens');
if ~isempty(datasetMatch)
    Info.datasetId = str2double(datasetMatch{1}{1});
else
    Info.datasetId = 1; % 기본값
end

% 루트 경로 추출 (dFileName에서 data/raw/config 부분 확인 후 추출)
dFileDir = fileparts(dFileName);
if contains(dFileDir, fullfile('data', 'raw', 'config'))
    % 새 디렉토리 구조인 경우: data/raw/config에서 루트까지 올라감
    Info.root = fileparts(fileparts(fileparts(dFileDir)));
else
    % 기존 구조인 경우: dFileName의 부모 디렉토리를 루트로 사용
    Info.root = dFileDir;
end

% background and noise profile
[Info.bgMean, Info.bgOsc, Info.trigDelay, ~] = calcBG(dFileName, Info);
Info.invNoiseProfile = 1./calcNoise(dFileName,Info);

% Gaussian kernel for adjacent autocorrelation filtering for resampling
Info.frameG = fspecial('gaussian', [1 2*ceil(9*Info.sigmaX)+1], 3*Info.sigmaX);

% Disp Coeff Optimize
if Info.autoDisp
    options = optimoptions('surrogateopt','MaxFunctionEvaluations',300);

    fid = fopen([dFileName '.data'],'r','l');
    fun2 = @(d2) evalDisp(fid, 1, 1, [d2, Info.dispCompParam(2)], Info);
    Info.dispCompParam(1) = surrogateopt(fun2,Info.dispCompParam(1)-25, Info.dispCompParam(1)+25, options);
    fun3 = @(d3) evalDisp(fid, 1, 1, [Info.dispCompParam(1), d3], Info);
    Info.dispCompParam(2) = surrogateopt(fun3,Info.dispCompParam(2)-5, Info.dispCompParam(2)+5, options);
    fun = @(d) evalDisp(fid, 1, 1, d, Info);
    Info.dispCompParam = surrogateopt(fun,[Info.dispCompParam(1)-1, Info.dispCompParam(2)-0.1],[Info.dispCompParam(1)+1, Info.dispCompParam(2)+0.1], options);

    fprintf('Dispersion Coefficients Optimized at %.2f, %.2f\n',Info.dispCompParam(1),Info.dispCompParam(2));
    fclose(fid);
end
kDisp = linspace(-1 + 2/Info.numUsedSamples, 1, Info.numUsedSamples).';
Info.dispComp = Info.dispComp.*exp(-1i*(Info.dispCompParam(1)*kDisp.^2 + Info.dispCompParam(2)*kDisp.^3));
Info.calib = Info.dispComp.*Info.spectralWindow;

% Calculate Zernike Functions
if Info.CAOenable
    if isfinite(Info.CAOzMaxOrder)
        Info.CAOzCoeffsN = (Info.CAOzMaxOrder+4)*(Info.CAOzMaxOrder-1)/2;
    else
        Info.CAOzCoeffsN = 6;
    end
    Info.CAOimSize = [Info.numImgLines, Info.numImgFrames]; % En face image size

    % calculate zernike functions
    zFuncs = zeros(Info.CAOimSize(1),Info.CAOimSize(2),Info.CAOzCoeffsN);

    if isfinite(Info.CAOzMaxOrder)
        k = 1;
        for n = 2:Info.CAOzMaxOrder
            for m = -n:2:n
                zFuncs(:,:,k) = ifftshift(calcZernike(n,m,Info));
                k = k+1;
            end
        end
    else
        k = 1;
        for n = 2:4
            for m = -(4-n):2:4-n
                zFuncs(:,:,k) = ifftshift(calcZernike(n,m,Info));
                k = k+1;
            end
        end
    end

    Info.zFuncsMat = reshape(zFuncs, [], Info.CAOzCoeffsN);
end

for vol = vols
    %% Processing

    % Main processing
    for subvol = subvols
        Info = processAndSaveSubvol(dFileName, vol, subvol, Info);
        close all hidden;
        drawnow;
    end
end

% Finally, save a copy of info file to metadata directory
metadataDir = fullfile(Info.root, 'data', 'metadata');
if ~exist(metadataDir, 'dir')
    mkdir(metadataDir);
end
infoFilePath = fullfile(metadataDir, sprintf('d%d_Info.mat', Info.datasetId));
if exist(infoFilePath, 'file')
    delete(infoFilePath);
end
save(infoFilePath, 'Info');

end

%% Volume Processing

function Info = processAndSaveSubvol(dFileName, vol, subvol, Info)

% 경로 유틸리티로 모든 저장 경로 생성 (실험명 포함)
if isfield(Info, 'experimentName') && ~isempty(Info.experimentName)
    expName = Info.experimentName;
else
    expName = 'default';
end
paths = createDataPaths(Info.root, Info.datasetId, vol, subvol, expName);

% Phase stabilization 캐시 경로를 분할별로 독립시킴 (배열 크기 호환성 문제 해결)
% 예: 4분할/16분할/36분할마다 다른 캐시 사용
scanFrameSuffix = sprintf('vol%02d_sub%02d', vol, subvol);
datasetPrefix = sprintf('d%d', Info.datasetId);
subdivStr = sprintf('%dx%d', Info.subdivFactors(1), Info.subdivFactors(2));
numSubvols = Info.subdivFactors(1) * Info.subdivFactors(2);
paths.phaseStab = fullfile(paths.dirs.phase_stab, ...
    sprintf('%s_PhaseStab_%s_%ddiv_%s.mat', datasetPrefix, subdivStr, numSubvols, scanFrameSuffix));
paths.cumPhase = fullfile(paths.dirs.phase_stab, ...
    sprintf('%s_CumPhase_%s_%ddiv_%s.mat', datasetPrefix, subdivStr, numSubvols, scanFrameSuffix));

debugDumpCfg = buildDebugDumpConfig(paths, Info, vol, subvol);

if debugDumpCfg.enabled
    saveDebugSessionMetadata(debugDumpCfg, Info);
    appendDebugLog(debugDumpCfg.logFile, '==== Debug dump session started ====');
    appendDebugLog(debugDumpCfg.logFile, 'Dataset d%d | vol %d | subvol %d', Info.datasetId, vol, subvol);
    appendDebugLog(debugDumpCfg.logFile, 'Representative frames: %s', mat2str(debugDumpCfg.frameIndices));
end

fid = fopen([dFileName '.data'],'r','l');

fringes = zeros(Info.numFTSamples, Info.numImgLines, Info.numImgFrames, 'like', 1i);

fprintf('Processing vol %d/%d subvol %d/%d\n', vol, Info.numVolumes, subvol, Info.numSubvolumes);

[frameShift, firstRawLine, numRawLines] = subvol2Shifts(subvol, Info);

str = [];
for frame = 1:Info.numImgFrames
    if mod(frame,10) == 0
        fprintf(repmat('\b', [1,numel(str)]));
        str = sprintf('OCT processing frame %d/%d...\n',...
            frame, Info.numImgFrames);
        fprintf(str);
    end
    frameDumpCfg = getFrameDumpConfig(debugDumpCfg, frame);
    fringes(:,:,frame) = processFrame(fid, vol, frameShift + frame, firstRawLine, numRawLines, Info, frameDumpCfg);
end
fprintf(repmat('\b', [1,numel(str)]));

% Save raw fringes (phase stabilization 이전) - 기존 fringes 경로에 _raw 접미사 추가
frPathRaw = strrep(paths.fringes, '.mat', '_raw.mat');
fprintf('Saving raw fringes to %s ...\n', frPathRaw);
save(frPathRaw, 'fringes', '-v7.3');
fprintf('Raw fringes saved.\n');

if debugDumpCfg.enabled
    appendDebugLog(debugDumpCfg.logFile, 'Completed raw frame processing for %d frames.', Info.numImgFrames);
    saveStageVolumeDump(fringes, 'fringes_pre_phase', debugDumpCfg, Info, struct( ...
        'firstRawLine', firstRawLine, 'numRawLines', numRawLines, 'frameShift', frameShift));
end

% Remove bulk motion/galvo scan phase (with caching)
if exist(paths.phaseStab, 'file')
    fprintf('Loading cached phase stabilization data...\n');
    phaseStabData = load(paths.phaseStab, 'phaseStabData');
    phaseStabData = phaseStabData.phaseStabData;
    ramp3 = reshape(phaseStabData.ramp, [], 1, 1);  % [U x 1 x 1]
    % Apply X correction
    cumX_reshaped = reshape(phaseStabData.cumX, 1, [], 1);  % [1 x NX x 1]
    fringes = fringes .* exp(-1i * ramp3 .* cumX_reshaped);
    % Apply Y correction (total of both passes)
    cumY_reshaped = reshape(phaseStabData.cumY_total, 1, 1, []);  % [1 x 1 x NY]
    fringes = fringes .* exp(-1i * ramp3 .* cumY_reshaped);
    fprintf('Phase stabilization loaded from cache.\n');
else
    [fringes, phaseStabData] = stabilizePhase(fringes, Info);
    fprintf('Saving phase stabilization data...\n');
    save(paths.phaseStab, 'phaseStabData', '-v7.3');
end

if debugDumpCfg.enabled
    appendDebugLog(debugDumpCfg.logFile, 'Phase stabilization applied.');
    saveStageVolumeDump(fringes, 'fringes_post_phase', debugDumpCfg, Info, phaseStabData);
end

% CumPhase 저장 (없으면 저장)
if exist(paths.cumPhase, 'file') ~= 2
    fprintf('Saving cumPhase to %s ...\n', paths.cumPhase);
    save(paths.cumPhase, 'phaseStabData', '-v7.3');
    fprintf('CumPhase saved.\n');
else
    fprintf('CumPhase already exists, skipping save: %s\n', paths.cumPhase);
end

img = ifft(fringes);
imgFull = img;
[img, zCropStart, zCropEnd] = cropImgDepth(img, Info);
fprintf('Depth crop applied: %d:%d (h=%d)\n', zCropStart, zCropEnd, size(img,1));
if debugDumpCfg.enabled
    appendDebugLog(debugDumpCfg.logFile, 'IFFT complete. Depth crop applied: %d:%d (height=%d)', zCropStart, zCropEnd, size(img,1));
    saveStageVolumeDump(imgFull, 'img_ifft_full', debugDumpCfg, Info, struct('zCropStart', zCropStart, 'zCropEnd', zCropEnd));
    saveStageVolumeDump(img, 'img_ifft_cropped', debugDumpCfg, Info, struct('zCropStart', zCropStart, 'zCropEnd', zCropEnd));
end
if Info.segmentOnly
    clear fringes phaseStabData;  % 메모리 해제 (segmentOnly 모드)
end

doSegmentation = Info.CAOenable || Info.ISAMenable || Info.saveFlattened || Info.segmentOnly;

if doSegmentation
    if exist(paths.layers, 'file') && ~Info.segmentOnly
        layerData = load(paths.layers, 'ILM', 'NFL', 'ISOS', 'RPE', 'ISOS_fit', 'ISOS_refined', 'ISOS_output');
        ILM = layerData.ILM;
        NFL = layerData.NFL;
        ISOS = layerData.ISOS;
        RPE = layerData.RPE;
        if isfield(layerData, 'ISOS_fit')
            ISOS_fit = layerData.ISOS_fit;
        else
            ISOS_fit = ISOS;
        end
        if isfield(layerData, 'ISOS_refined')
            ISOS_refined = layerData.ISOS_refined;
        else
            ISOS_refined = ISOS;
        end
        if isfield(layerData, 'ISOS_output')
            ISOS_output = layerData.ISOS_output;
        else
            ISOS_output = selectSavedISOSSurface(ISOS_refined, ISOS_fit, Info);
        end
    else
        Info.segDebugDir = paths.seg_debug_dir;
        Info.segDebugPrefix = paths.seg_debug_prefix;
        Info.currentVol = vol;
        Info.currentSubvol = subvol;
        intImg = abs(img).^2;
        if debugDumpCfg.enabled
            saveStageVolumeDump(intImg, 'intensity_for_segmentation', debugDumpCfg, Info, struct('domain', 'abs(img).^2'));
            appendDebugLog(debugDumpCfg.logFile, 'Segmentation input intensity prepared.');
        end
        [ILM, NFL, ISOS, RPE, ISOS_fit] = segmentPRLNFL(intImg,Info);
        ISOS_refined = ISOS;
        ISOS_output = selectSavedISOSSurface(ISOS_refined, ISOS_fit, Info);
        ISOS = ISOS_output;
        save(paths.layers, 'ILM', 'NFL', 'ISOS', 'RPE', 'ISOS_fit', 'ISOS_refined', 'ISOS_output');
        clear intImg;

        % Save segmentation debug images (3 representative frames)
        saveSegmentationDebugImages(img, ILM, NFL, ISOS_output, ISOS_fit, RPE, paths, Info, vol, subvol);
    end

    % B-scan with segmentation overlay (실험별 bscan 디렉토리)
    saveBscanOverlay(img, ILM, NFL, ISOS_output, ISOS_fit, RPE, paths, Info, vol, subvol);

    % ISOS / RPE en-face 이미지 저장 (실험별 enface 디렉토리)
    saveISOSRPEEnface(img, ISOS_output, ISOS_fit, RPE, paths, Info, vol, subvol);

    % Phase stabilization 비교 이미지 저장 (per-subvol individual)
    if isfield(Info, 'savePhaseStabComparison') && Info.savePhaseStabComparison
        savePhaseStabComparisonImages(img, ISOS_output, RPE, paths, Info, vol, subvol);
    end

    % Voronoi ownership map 저장 (dataset+vol level, 한 번만)
    if isfield(Info, 'saveVoronoiOwnership') && Info.saveVoronoiOwnership
        saveVoronoiOwnership(paths, Info, vol);
    end
end

if Info.segmentOnly
    clear img imgFull ILM NFL ISOS ISOS_fit ISOS_refined ISOS_output RPE fringes phaseStabData intImg;
    close all hidden;
    drawnow;
    fclose(fid);
    return;
end

% % Options for paper figures
% if Info.stabilizePhaseRevert
%     fringes = revertFringes(fringes, cumPhaseY, Info);
%     img = ifft(fringes);
%     img = img(1:Info.numImgPixels,:,:);
%
%     pixelShiftY = repmat(cumPhaseY.'/Info.radPerPixel,[Info.numImgLines, 1]);
%     ILM = ILM + pixelShiftY;
%     NFL = NFL + pixelShiftY;
%     ISOS = ISOS + pixelShiftY;
%     RPE = RPE + pixelShiftY;
% elseif Info.stabilizePhaseWrap
%     doppPhaseY = wrapToPi(diff(cumPhaseY));
%     cumPhaseYWrap = cumsum([0; doppPhaseY]);
%     fringes = revertFringes(fringes, cumPhaseY-cumPhaseYWrap, Info);
%     img = ifft(fringes);
%     img = img(1:Info.numImgPixels,:,:);
%
%     pixelShiftY = repmat((cumPhaseY-cumPhaseYWrap).'/Info.radPerPixel,[Info.numImgLines, 1]);
%     ILM = ILM + pixelShiftY;
%     NFL = NFL + pixelShiftY;
%     ISOS = ISOS + pixelShiftY;
%     RPE = RPE + pixelShiftY;
% end

if Info.saveOriginal
    if exist(paths.img_original, 'file')
        delete(paths.img_original);
    end

    str = [];
    for frame = 1:Info.numImgFrames
        if mod(frame,10) == 0
            fprintf(repmat('\b', [1,numel(str)]));
            str = sprintf('OCT original saving vol %d/%d, subvol %d/%d, frame %d/%d...\n',...
                vol, Info.numVolumes, subvol, Info.numSubvolumes, frame, Info.numImgFrames);
            fprintf(str);
        end

        absImg = abs(img(:,:,frame));
        absImgLog = 20*log10(absImg);
        intImgLog_uint16 = uint16(absImgLog/Info.dBRange*(2^16-1));
        imwrite(intImgLog_uint16, paths.img_original, 'writemode', 'append');

        if mod(frame,10) == 0
            figure(2);
            imagesc(intImgLog, [0 Info.dBRange]); colormap gray;
            title(['OCT Original frame ' sprintf('%d',frame)])
            pause(0.01);
        end
    end
    fprintf(repmat('\b', [1,numel(str)]));
end

if doSegmentation

    ILMstart = max(1,floor(min(ILM(:))));
    ILMend = min(size(img,1), ceil(max(NFL(:))));

    ISOSmean = round(mean(ISOS(:),'omitnan'));
    RPEmean = round(mean(RPE(:),'omitnan'));

    Info.zfMap(vol) = (ISOSmean+RPEmean)/2;

end

if Info.ISAMenable && Info.ISAMsaveProgress
    % switch dimensions
    ILMslab = ILM-ILMstart+1;
    NFLslab = NFL-ILMstart+1;
    GCLstartSlab = (NFL*Info.GCLprct(2) + ISOS*(100-Info.GCLprct(2)))/100-ILMstart+1;
    GCLendSlab = (NFL*Info.GCLprct(1) + ISOS*(100-Info.GCLprct(1)))/100-ILMstart+1;

    if exist(paths.enface_rnfl, 'file')
        delete(paths.enface_rnfl);
    end

    if exist(paths.enface_gcl, 'file')
        delete(paths.enface_gcl);
    end

    absImgSlab = permute(abs(img(ILMstart:ILMend,:,:)), [2 3 1]);

    % Save NFL projection
    enFace = projBtwnLayers(absImgSlab, ILMslab, NFLslab);
    enFace_uint16 = uint16(20*log10(enFace)/Info.dBRange*65535);
    imwrite(enFace_uint16.', paths.enface_rnfl, 'writemode', 'append');

    % Save GCL projection
    enFace = projBtwnLayers(absImgSlab, GCLstartSlab, GCLendSlab);
    enFace_uint16 = uint16(20*log10(enFace)/Info.dBRange*65535);
    imwrite(enFace_uint16.', paths.enface_gcl, 'writemode', 'append');
end

if Info.CAOenable
    PRLstart = floor(min(ISOS(:)));
    PRLend = ceil(max(RPE(:)));
    imgSlab = permute(img(PRLstart:PRLend, :, :), [2 3 1]);
    ISOSslab = ISOS-PRLstart+1;
    RPEslab = RPE-PRLstart+1;

    % Generate complex-valued projection of ISOS for CAO optimization
    FACz = imgSlab(:,:,2:end).*conj(imgSlab(:,:,1:end-1));
    phaseSlope = angle(mean(FACz,'all'));
    N = PRLend-PRLstart+1;
    imgSlabComp = imgSlab.*exp(-1i*phaseSlope*reshape(ceil(-N/2):ceil(N/2)-1,[1 1 N]));
    imgSlabProj = projBtwnLayers(imgSlabComp,ISOSslab,(ISOSslab+RPEslab)/2);

    % Save PRL projection before CAO
    if Info.CAOsaveProgress
        if exist(paths.enface_prl, 'file')
            delete(paths.enface_prl);
        end

        sqrtImgSlab = sqrt(abs(imgSlab));

        enFace = projBtwnLayers(sqrtImgSlab,ISOSslab,(ISOSslab+RPEslab)/2);
        enFace_uint16 = uint16(enFace/10^(Info.dBRange/40)*65535);
        imwrite(enFace_uint16.', paths.enface_prl, 'writemode', 'append');

        fig400 = figure(400);
        set(fig400,'OuterPosition',Info.figurePos14{4});
        subplot(2,1,1)
        imagesc(enFace_uint16.'); colormap gray;
        pause(0.01);
    end

    % CAO
    if exist(paths.cao_base, 'file')
        load(paths.cao_base, 'CAOfilter');
    else
        % FD image
        ImgSlabProj = fft2(imgSlabProj);

        if Info.CAOautoconv
            % CAO amplitude profile
            Info.CAOamp = makeGaussProfile(abs(ImgSlabProj).^2);
        end

        % zernike-based heuristic optimization
        zCoeffs = optimizeZernike_hybrid(ImgSlabProj, Info);

        % final Zernike Application
        zPhase  = reshape(Info.zFuncsMat * zCoeffs, Info.CAOimSize);
        CAOfilter = exp(-1i*zPhase);

        % Construct autoconvo phase
        if Info.CAOautoconv
            A = Info.CAOamp .* CAOfilter;
            A = fft2(ifft2(A).^2);
            CAOfilter = A./abs(A);
        end

        % remove shifts
        AbsSlabProj = fftshift(abs(ImgSlabProj));
        Wx = AbsSlabProj(1:end-1,:).*AbsSlabProj(2:end,:);
        Wy = AbsSlabProj(:,1:end-1).*AbsSlabProj(:,2:end);
        
        E = fftshift(CAOfilter);
        
        % circular mean of phase increments
        dx = conj(E(1:end-1,:)) .* E(2:end,:);
        dy = conj(E(:,1:end-1)) .* E(:,2:end);

        phGrad_x = angle( sum(dx .* Wx, 'all') );   % rad / pixel
        phGrad_y = angle( sum(dy .* Wy, 'all') );

        % remove the linear ramp
        x = (ceil(-Info.CAOimSize(1)/2):ceil(Info.CAOimSize(1)/2)-1).';
        y = (ceil(-Info.CAOimSize(2)/2):ceil(Info.CAOimSize(2)/2)-1);

        CAOramp = ifftshift(exp(-1i*(x.*phGrad_x + y.*phGrad_y)));
        CAOfilter = CAOfilter .* CAOramp;

        % save CAO results
        save(paths.cao_base, 'CAOfilter');
    end

    % Save PRL projection after CAO
    if Info.CAOsaveProgress
        imgSlab = ifft2(fft2(permute(img(PRLstart:PRLend,:,:),[2 3 1]))...
            .*CAOfilter);
        sqrtImgSlab = sqrt(abs(imgSlab));

        enFace = projBtwnLayers(sqrtImgSlab,ISOSslab,(ISOSslab+RPEslab)/2);
        enFace_uint16 = uint16(enFace/10^(Info.dBRange/40)*65535);
        imwrite(enFace_uint16.', paths.enface_prl, 'writemode', 'append');

        figure(400);
        subplot(2,1,2)
        imagesc(enFace_uint16.'); colormap gray;
        pause(0.01);
    end

    if Info.ISAMenable
        if Info.ISAMsaveProgress
            imgSlab = ifft2(fft2(permute(img(ILMstart:ILMend,:,:),[2 3 1]))...
                .*CAOfilter);
            intImgSlab = abs(imgSlab).^2;

            % Save GCL projection before ISAM
            enFace = projBtwnLayers(intImgSlab, GCLstartSlab, GCLendSlab);
            enFace_uint16 = uint16(10*log10(enFace)/Info.dBRange*65535);
            imwrite(enFace_uint16.', paths.enface_gcl, 'writemode', 'append');

            % Save NFL projection before ISAM
            enFace = projBtwnLayers(intImgSlab, ILMslab, NFLslab);
            enFace_uint16 = uint16(10*log10(enFace)/Info.dBRange*65535);
            imwrite(enFace_uint16.', paths.enface_rnfl, 'writemode', 'append');
        end
        % apply CAO to xyz k-space
        fringes = fft(fft(fringes,[],2),[],3);
        fringes = fringes.*permute(CAOfilter, [3 1 2]);
    else
        img = ifft(ifft(fft(fft(img,[],2),[],3).*permute(CAOfilter, [3 1 2]),[],3),[],2);
    end
end

if Info.ISAMenable
    if ~Info.CAOenable
        fringes = fft(fft(fringes,[],2),[],3);
    end

    % Optimize transverse scale factor for ISAM
    if Info.ISAMautoOpt
        img = ifft(ifft(fft(fft(img,[],2),[],3).*permute(CAOfilter, [3 1 2]),[],3),[],2);
        imgSlab = permute(img(ILMstart:ILMend,:,:), [2 3 1]);
        ILMslab = ILM-ILMstart+1;
        NFLslab = NFL-ILMstart+1;
        dz = mean((ISOS(:)+RPE(:)-ILM(:)-NFL(:))/2,'omitnan');

        Info.ISAMscanFactor = optimizeISAM_surrogate(imgSlab, dz, ILMslab, NFLslab, Info);
        Info.ISAMautoOpt = false;
    end

    % Apply ISAM
    fringes = resampleISAM(fringes, Info.zfMap(vol),Info,'x');
    fringes = resampleISAM(fringes, Info.zfMap(vol),Info,'y');

    img = ifft(ifft(ifft(fringes,[],3),[],2),[],1);
    [img, ~, ~] = cropImgDepth(img, Info);

    % Save PRL after ISAM
    if Info.CAOenable && Info.CAOsaveProgress
        sqrtImgSlab = permute(sqrt(abs(img(PRLstart:PRLend, :, :))), [2 3 1]);

        enFace = projBtwnLayers(sqrtImgSlab,ISOSslab,(ISOSslab+RPEslab)/2);
        enFace_uint16 = uint16(enFace/10^(Info.dBRange/40)*65535);

        imwrite(enFace_uint16.', paths.enface_prl, 'writemode', 'append');
    end

    if Info.ISAMsaveProgress
        absImgSlab = permute(abs(img(ILMstart:ILMend,:,:)), [2 3 1]);

        % Save GCL projection
        enFace = projBtwnLayers(absImgSlab, GCLstartSlab, GCLendSlab);
        enFace_uint16 = uint16(20*log10(enFace)/Info.dBRange*65535);
        imwrite(enFace_uint16.', paths.enface_gcl, 'writemode', 'append');

        % Save NFL projection
        enFace = projBtwnLayers(absImgSlab, ILMslab, NFLslab);
        enFace_uint16 = uint16(20*log10(enFace)/Info.dBRange*65535);
        imwrite(enFace_uint16.', paths.enface_rnfl, 'writemode', 'append');
    end
end

% Saving the B-scans - Housekeeping
if Info.saveIntensity
    if exist(paths.img_intensity, 'file')
        delete(paths.img_intensity);
    end
    if doSegmentation
        % RPE-flattened B-scans
        if Info.saveFlattened
            if exist(paths.img_flattened, 'file')
                delete(paths.img_flattened);
            end
        end
        if Info.saveRPELin
            if exist(paths.enface_rpe, 'file')
                delete(paths.enface_rpe);
            end
        end
    end
end

if Info.savePhase
    if exist(paths.img_phase, 'file')
        delete(paths.img_phase);
    end
end

% Saving the B-scans
str = [];
for frame = 1:Info.numImgFrames
    if mod(frame,10) == 0
        fprintf(repmat('\b', [1,length(str)]));
        str = sprintf('OCT saving front vol %d/%d, subvol %d/%d, frame %d/%d...\n',...
            vol, Info.numVolumes, subvol, Info.numSubvolumes, frame, Info.numImgFrames);
        fprintf(str);
    end

    if Info.saveIntensity
        absImg = abs(img(:,:,frame));
        absImgLog = max(20*log10(absImg),0);
        absImgLog_uint16 = uint16(absImgLog/Info.dBRange*(2^16-1));
        imwrite(absImgLog_uint16, paths.img_intensity, 'writemode', 'append');

        if doSegmentation
            if Info.saveFlattened
                absImgLogFlat = shiftImageDFT(absImgLog,size(img,1)/2-RPE(:,frame));
                absImgLogFlat_uint16 = uint16(absImgLogFlat/Info.dBRange*(2^16-1));
                imwrite(absImgLogFlat_uint16, paths.img_flattened, 'writemode', 'append');
            end
        end

        if mod(frame,10) == 0
            figure(2);
            imagesc(absImgLog, [0 Info.dBRange]); colormap gray;
            title(['OCT Int frame ' sprintf('%d',frame)])
            pause(0.01);
        end
    end

    if Info.savePhase
        phImg = angle(img(:,:,frame));
        phImg_uint16 = uint16((phImg/(2*pi)+0.5)*(2^16-1));
        imwrite(phImg_uint16, paths.img_phase, 'writemode', 'append');
    end
end

% Save RPE-flattened linear slab
if doSegmentation
    if Info.saveRPELin
        enFaceRPE = extractFractionalDepth(img, RPE, Info.RPErange);
        enFaceRPE_uint16 = uint16(enFaceRPE/10^(Info.dBRange/10)*(2^16-1));
        for depth = 1:size(enFaceRPE_uint16, 3)
            imwrite(enFaceRPE_uint16(:,:,depth).', paths.enface_rpe, 'writemode', 'append');
        end
    end
end

fprintf(repmat('\b', [1,numel(str)]));

fclose(fid);
end

%% Frame Processing
function fringesResult = processFrame(fid, vol, frame, firstRawLine, numRawLines, Info, frameDumpCfg)

if nargin < 7 || isempty(frameDumpCfg)
    frameDumpCfg = struct('enabled', false);
end

if isnan(numRawLines)
    fringesResult = zeros([Info.numFTSamples, Info.numImgLines]);
    return;
end

% read frame
lineIdx = Info.initLineShift...
    + (frame + (Info.numScanFrames+Info.numFlybackFrames)*(vol-1) - 1)...
    *(Info.numScanLines + Info.numFlybackLines) + firstRawLine - 1;

fseek(fid, 2*(Info.trigDelay + Info.numSamples*(lineIdx-1)), 'bof');
fringes = fread(fid, [Info.numSamples, numRawLines], 'uint16=>double');
fringesRaw = fringes;
fringes = fringes(Info.usedSamples,:);

% Background Subtraction
if Info.adaptiveBG
    a = sum((fringes-2^15).*(Info.bgMean-2^15),1)./sum((Info.bgMean-2^15).^2,1);
    fringesBS = (fringes-2^15)./a - (Info.bgMean - 2^15);
else
    fringesBS = fringes - Info.bgMean;
end

if Info.adaptiveBGOsc && any(Info.bgOsc ~= 0)
    a = sum(fringesBS.*Info.bgOsc,1)./sum(Info.bgOsc.^2,1);
    fringesBS = fringesBS - a.*Info.bgOsc;
end

% resample the A-scans
if Info.doResampleA
    fringesBS = interp1(Info.resampTraceA, fringesBS,...
        linspace(0,1,Info.numUsedSamples).','spline');
end

% Dispersion compensation and windowing
fringesCalib = fringesBS.*Info.calib;

% Noise normalization
imgCalib = ifft(fringesCalib).*Info.invNoiseProfile;

% BG residual elimination
if Info.bgBW > 0
    imgCalib(1:round(Info.bgBW*Info.numUsedSamples/Info.numFTSamples),:) = 0;
end

% Hilbert Transform
imgCalib(1+ceil(Info.numUsedSamples/2):end,:) = 0;

% Start of new resampling code
fringesCalib = fft(imgCalib);

% Filtering and NUFFT resampling comes here
if Info.doResampleB && numRawLines ~= Info.numImgLines && any(diff(Info.resampTraceB(firstRawLine:firstRawLine+numRawLines-1))~=1)
    % quick doppler phase compensation
    kl = Info.n*2*pi/Info.wlhigh;
    kh = Info.n*2*pi/Info.wllow;
    kc = (kh + kl)/2;

    if Info.FDFlip
        k0 = linspace(-kh, -kl, Info.numUsedSamples).';
        sign = -1;
    else
        k0 = linspace(kl, kh, Info.numUsedSamples).';
        sign = 1;
    end

    % simple x-phase correction
    FAC = imgCalib(1:ceil(Info.numUsedSamples/2),2:end) .* conj(imgCalib(1:ceil(Info.numUsedSamples/2),1:end-1));
    dPhi = angle(conv(sum(FAC,1),Info.frameG,'same'));
    phi = cumsum([0 dPhi]);
    fringesCalib = fringesCalib .* exp(-sign*1i/kc*k0.*phi);
    
    N = numRawLines;
    Nr = Info.numImgLines;
    P = floor(Nr/2);

    % NUFFT or just FFT, based on resamling trace
    if Info.resampBuniform
        FringesCalib = fftshift(fft(fringesCalib,[],2),2);
        FringesCalib = FringesCalib(:,(-P:P)+floor(N/2)+1);

        % --- phi cubic resample (uniform case) ---
        phir = interp1(linspace(0,1,N), phi, linspace(0,1,Nr), 'pchip');

    else
        % NUFFT trace normalization
        resampTrace = Info.resampTraceB(firstRawLine:firstRawLine+numRawLines-1);
        resampTrace = (resampTrace - resampTrace(1)) ...
            / ((resampTrace(end) - resampTrace(1))*N/(N-1));

        FringesCalib = nufft(fringesCalib,resampTrace,-P:P,2);

        % --- phi cubic resample (nonuniform case) ---
        phir = interp1(resampTrace, phi, linspace(0,1,Nr), 'pchip');
    end

    % Deal with duplicate sampling of Nyquist for even Nr
    if mod(Nr,2) == 0
        FringesCalib(:,1) = (FringesCalib(:,1) + FringesCalib(:,end))/2;
        FringesCalib = FringesCalib(:,1:end-1);
    end

    % Filtering
    if Info.doResampleBFilt
        Sn = 10^(-Info.noiseFloor/10) * numRawLines * Info.numUsedSamples * (1-pi/4);
        Sf = max(abs(FringesCalib).^2-Sn,0);
        W = Sf./(Sf+Sn); % Your filter design
        FringesCalib = W.*FringesCalib;
    end

    % IFFT and noise-preserving scaling
    fringesCalib = sqrt(Nr/N)*ifft(ifftshift(FringesCalib,2),[],2);

    % Restore the doppler phase (to give the same thing for phase stabilization)
    fringesCalib = fringesCalib .* exp(sign*1i/kc*k0.*phir);
end
% end of new resampling code

% % old mag-phase resampling
% if Info.doResampleB && numRawLines ~= Info.numImgLines && any(diff(Info.resampTraceB(firstRawLine:firstRawLine+numRawLines-1))~=1)
%     magImgCalib = sqrt(abs(imgCalib).^2);
%     phImgCalib = imgCalib./magImgCalib;
%     phImgCalib(magImgCalib == 0) = 1;
% 
%     magImgCalib = interp1(Info.resampTraceB(firstRawLine:lastRawLine).', magImgCalib.', ...
%         (lineShift+1:lineShift+Info.numImgLines).', 'linear', 0).';
%     phImgCalib = interp1(Info.resampTraceB(firstRawLine:lastRawLine).', phImgCalib.', ...
%         (lineShift+1:lineShift+Info.numImgLines).', 'linear', 0).';   
% 
%     phImgCalib = phImgCalib./sqrt(abs(phImgCalib).^2);
%     phImgCalib(isnan(phImgCalib)) = 0;
% 
%     imgCalib = magImgCalib.*phImgCalib;
%     fringesCalib = fft(imgCalib);
% end
% % end of old resampling

fringesResult = zeros(Info.numFTSamples, Info.numImgLines, 'like', fringesCalib);

if Info.FDFlip
    fringesResult(1:Info.numUsedSamples,:) = fringesCalib;
else
    fringesResult(end-Info.numUsedSamples+1:end,:) = fringesCalib;
end

if frameDumpCfg.enabled
    debugStages = struct();
    debugStages.raw_uint16 = uint16(fringesRaw);
    debugStages.used_samples = single(fringes);
    debugStages.background_subtracted = single(fringesBS);
    debugStages.calibrated_fringe = complex(single(real(fringesCalib)), single(imag(fringesCalib)));
    debugStages.img_calib = complex(single(real(imgCalib)), single(imag(imgCalib)));
    debugStages.fringes_result = complex(single(real(fringesResult)), single(imag(fringesResult)));
    debugStages.stats = struct( ...
        'raw', computeStageStats(fringesRaw), ...
        'used', computeStageStats(fringes), ...
        'background_subtracted', computeStageStats(fringesBS), ...
        'calibrated_fringe', computeStageStats(fringesCalib), ...
        'img_calib', computeStageStats(imgCalib), ...
        'fringes_result', computeStageStats(fringesResult));
    debugStages.lineIdx = lineIdx;
    debugStages.firstRawLine = firstRawLine;
    debugStages.numRawLines = numRawLines;
    debugStages.globalFrame = frame;
    saveFrameDump(frameDumpCfg, debugStages);
end

end

function L = evalDisp(fid, vol, subvol, dispCompParam, Info)

[frameShift, firstRawLine, numRawLines] = subvol2Shifts(subvol, Info);

Info.dispCompParam = dispCompParam;

kDisp = linspace(-1 + 2/Info.numUsedSamples, 1, Info.numUsedSamples).';
Info.dispComp = Info.dispComp.*exp(-1i*(Info.dispCompParam(1)*kDisp.^2 + Info.dispCompParam(2)*kDisp.^3));
Info.calib = Info.dispComp.*Info.spectralWindow;

fringes = processFrame(fid, vol, frameShift+floor(Info.numImgFrames/2)+1, firstRawLine, numRawLines, Info);

img = ifft(fringes);
[img, ~, ~] = cropImgDepth(img, Info);

absImg = abs(img);
L = mean(absImg,'all')^2;

figure(2)
imagesc(20*log10(absImg)-Info.noiseFloor,[0 40]); colormap gray;
title(sprintf('Coeffs: %.2f, %.2f, Metric: %.2f', dispCompParam(1), dispCompParam(2), L));
pause(0.05);

end

function [img, zStart, zEnd] = cropImgDepth(img, Info)

if ~isfield(Info, 'imgPixelsStart') || isempty(Info.imgPixelsStart)
    zStart = 1;
else
    zStart = max(1, round(Info.imgPixelsStart));
end

if ~isfield(Info, 'numImgPixels') || isempty(Info.numImgPixels)
    zEnd = size(img,1);
else
    zEnd = min(size(img,1), zStart + round(Info.numImgPixels) - 1);
end

if zEnd < zStart
    error('Invalid z crop range: start=%d end=%d', zStart, zEnd);
end

img = img(zStart:zEnd,:,:);

end

function [frameShift, firstRawLine, numRawLines] = subvol2Shifts(subvol, Info)

% line and frame shifts in resampled coordinates
[m, n] = ind2sub(Info.subdivFactors,subvol);

frameShift = Info.centerY(n) - round(Info.numImgFrames/2);
lineShift = Info.centerX(m) - round(Info.numImgLines/2);

if Info.doResampleB
    % find corresponding raw coordinates
    if all(Info.resampTraceB(2:end) > lineShift + 1)
        firstRawLine = 1;
    elseif any(Info.resampTraceB(2:end) > lineShift + 1)
        firstRawLine = find(Info.resampTraceB > lineShift + 1, 1, 'first') - 1;
    else
        firstRawLine = NaN;
    end

    if all(Info.resampTraceB(1:end-1) < lineShift + Info.numImgLines)
        lastRawLine = Info.numScanLines;
    elseif any(Info.resampTraceB(1:end-1) < lineShift + Info.numImgLines)
        lastRawLine = find(Info.resampTraceB < lineShift + Info.numImgLines, 1, 'last') + 1;
    else
        lastRawLine = NaN;
    end
    numRawLines = lastRawLine - firstRawLine + 1;
else
    firstRawLine = lineShift + 1;
    numRawLines = Info.numImgLines;
end

end

%% Save Segmentation Debug Images (uniform sampled frames per subvolume)
function saveSegmentationDebugImages(img, ILM, NFL, ISOS, ISOS_fit, RPE, paths, Info, vol, subvol)
% Saves uniformly sampled frames with segmentation overlay
% as PNG images for debug/verification purposes

if strcmpi(getfieldwithdefault(Info, 'debugSaveMode', ''), 'ransac-only')
    return;
end

[~, W, H] = size(img);

sampleCount = getConfiguredSampleCount(Info, H);
frameIndices = selectUniformFrameSamples(H, sampleCount);

fprintf('Saving %d segmentation debug images for vol %d, subvol %d...\n', numel(frameIndices), vol, subvol);

for i = 1:numel(frameIndices)
    f = frameIndices(i);

    % Create figure (invisible to avoid UI flicker)
    fig = figure('Visible', 'off', 'Position', [100, 100, 1200, 800]);

    % Subplot 1: B-scan with all layers
    subplot(2,2,[1,3]);
    absImg = abs(img(:,:,f));
    absImgLog = 20*log10(absImg + eps);
    imagesc(absImgLog, [Info.noiseFloor, Info.noiseFloor + Info.dBRange]);
    colormap(gca, 'gray'); hold on;

    % Plot segmentation layers
    plot(1:W, ILM(:,f), 'r-', 'LineWidth', 1.5, 'DisplayName', 'ILM');
    plot(1:W, NFL(:,f), 'g-', 'LineWidth', 1.5, 'DisplayName', 'NFL');
    if shouldUseISOSFitForSavedOutputs(Info)
        plot(1:W, ISOS(:,f), 'b--', 'LineWidth', 1.5, 'DisplayName', 'ISOS fit (saved)');
    else
        plot(1:W, ISOS_fit(:,f), 'b--', 'LineWidth', 1.2, 'DisplayName', 'ISOS fit');
        plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.5, 'DisplayName', 'ISOS');
    end
    plot(1:W, RPE(:,f), 'c-', 'LineWidth', 2.0, 'DisplayName', 'RPE');

    legend('Location', 'northeast', 'FontSize', 8);
    title(sprintf('Vol %d | Subvol %d | Frame %d/%d | sample %d/%d', vol, subvol, f, H, i, numel(frameIndices)), 'FontSize', 12);
    xlabel('A-scan'); ylabel('Depth (pixels)');
    axis tight; hold off;

    % Subplot 2: Layer distances (ISOS-RPE thickness)
    subplot(2,2,2);
    thickness_ISOS_RPE = RPE(:,f) - ISOS(:,f);
    plot(1:W, thickness_ISOS_RPE, 'm-', 'LineWidth', 1.5);
    title(sprintf('ISOS-RPE Distance (mean: %.1f px)', mean(thickness_ISOS_RPE)));
    xlabel('A-scan'); ylabel('Distance (pixels)');
    xlim([1 W]);
    grid on;

    % Subplot 3: Intensity along RPE layer
    subplot(2,2,4);
    projRange = 5;
    enFaceSlice = zeros(W, 1);
    for x = 1:W
        rpeIdx = round(RPE(x, f));
        zMin = max(1, rpeIdx - projRange);
        zMax = min(size(img,1), rpeIdx + projRange);
        enFaceSlice(x) = mean(abs(img(zMin:zMax, x, f)));
    end
    plot(1:W, 20*log10(enFaceSlice + eps), 'b-', 'LineWidth', 1.0);
    title('Intensity along RPE (\pm5 px)');
    xlabel('A-scan'); ylabel('Intensity (dB)');
    xlim([1 W]);
    grid on;

    % Add overall title
    sgtitle(sprintf('Segmentation Debug: Dataset %d | Vol %d | Subvol %d', ...
        paths.datasetId, vol, subvol), 'FontSize', 14, 'FontWeight', 'bold');

    % Save as PNG
    outputFile = sprintf('%s_frame%04d.png', paths.seg_debug_prefix, f);
    exportgraphics(fig, outputFile, 'Resolution', 150);

    % Close figure
    close(fig);
end

fprintf('Segmentation debug images saved to: %s\n', paths.seg_debug_dir);
end

%% Save B-scan with Segmentation Overlay (every N-th frame)
function saveBscanOverlay(img, ILM, NFL, ISOS, ISOS_fit, RPE, paths, Info, vol, subvol)
% B-scan 이미지에 세그멘테이션 라인을 오버레이하여 PNG로 저장
% Info.bscanRandomSample == true 인 경우 랜덤 샘플링 (최대 Info.bscanMaxFramesPerSubvol)
% 그 외에는 균등 샘플링 (Info.saveFrameSampleCount, default 300)

[~, W, H] = size(img);

useRandom = isfield(Info, 'bscanRandomSample') && Info.bscanRandomSample;
if useRandom
    if isfield(Info, 'bscanMaxFramesPerSubvol') && ~isempty(Info.bscanMaxFramesPerSubvol)
        maxFrames = round(Info.bscanMaxFramesPerSubvol);
    else
        maxFrames = 50;
    end
    sampleCount = min(H, max(1, maxFrames));
    if isfield(Info, 'bscanRandomSeed') && ~isempty(Info.bscanRandomSeed)
        rngState = rng();
        rng(Info.bscanRandomSeed + 100*vol + subvol);
        frameIndices = sort(randperm(H, sampleCount));
        rng(rngState);
    else
        frameIndices = sort(randperm(H, sampleCount));
    end
else
    sampleCount = getConfiguredSampleCount(Info, H);
    frameIndices = selectUniformFrameSamples(H, sampleCount);
end

fprintf('Saving %d B-scan overlay images for vol %d, subvol %d (%s)...\n', ...
    numel(frameIndices), vol, subvol, ternary(useRandom, 'random', 'uniform'));

for idx = 1:numel(frameIndices)
    f = frameIndices(idx);

    % Create figure (invisible)
    fig = figure('Visible', 'off', 'Position', [100, 100, 1400, 500]);

    absImg = abs(img(:,:,f));
    absImgLog = 20*log10(absImg + eps);
    imagesc(absImgLog, [Info.noiseFloor, Info.noiseFloor + Info.dBRange]);
    colormap(gca, 'gray'); hold on;

    % Segmentation layer overlay
    plot(1:W, ILM(:,f),  'r-', 'LineWidth', 1.2, 'DisplayName', 'ILM');
    plot(1:W, NFL(:,f),  'g-', 'LineWidth', 1.2, 'DisplayName', 'NFL');
    if shouldUseISOSFitForSavedOutputs(Info)
        plot(1:W, ISOS(:,f), 'b--', 'LineWidth', 1.4, 'DisplayName', 'ISOS fit (saved)');
    else
        plot(1:W, ISOS_fit(:,f), 'b--', 'LineWidth', 1.2, 'DisplayName', 'ISOS fit');
        plot(1:W, ISOS(:,f), 'y-', 'LineWidth', 1.2, 'DisplayName', 'ISOS');
    end
    plot(1:W, RPE(:,f),  'c-', 'LineWidth', 1.5, 'DisplayName', 'RPE');

    legend('Location', 'northeast', 'FontSize', 7);
    title(sprintf('[%s] d%d | Vol%d Sub%d | Frame %d/%d', ...
        paths.experimentName, paths.datasetId, vol, subvol, f, H), 'FontSize', 10);
    xlabel('A-scan'); ylabel('Depth (px)');
    axis tight; hold off;

    % Save as PNG
    outputFile = sprintf('%s_frame%04d.png', paths.bscan_prefix, f);
    exportgraphics(fig, outputFile, 'Resolution', 120);
    close(fig);
end

fprintf('B-scan overlay images saved to: %s\n', paths.bscan_dir);
end

%% Save ISOS and RPE En-face Images
function saveISOSRPEEnface(img, ISOS, ISOS_fit, RPE, paths, Info, vol, subvol)
% ISOS와 RPE 레이어 기준 en-face 프로젝션 이미지 저장
%   1) ISOS en-face: ISOS 레이어 중심 ±2 pixel 평균 프로젝션
%   2) ISOS fit en-face: ISOS_fit 레이어 중심 ±2 pixel 평균 프로젝션
%   3) RPE en-face:  RPE 레이어 중심 ±2 pixel 평균 프로젝션

fprintf('Saving ISOS/RPE en-face images for vol %d, subvol %d...\n', vol, subvol);

[Nz, Nx, Ny] = size(img);
absImg = abs(img);

% --- ISOS en-face: ISOS ± 2 pixel 평균 ---
halfW = 2;
enFaceISOS = computeLayerEnface(absImg, ISOS, halfW, Nz, Nx, Ny);

% --- ISOS fit en-face: ISOS_fit ± 2 pixel 평균 ---
enFaceISOSFit = computeLayerEnface(absImg, ISOS_fit, halfW, Nz, Nx, Ny);

% --- RPE en-face: RPE ± 2 pixel 평균 ---
enFaceRPE = computeLayerEnface(absImg, RPE, halfW, Nz, Nx, Ny);

% dB 변환 및 uint16 스케일링
enFaceISOS_dB = 20*log10(enFaceISOS + eps);
enFaceISOSFit_dB = 20*log10(enFaceISOSFit + eps);
enFaceRPE_dB  = 20*log10(enFaceRPE + eps);

enFaceISOS_uint16 = uint16(max(enFaceISOS_dB, 0) / Info.dBRange * 65535);
enFaceISOSFit_uint16 = uint16(max(enFaceISOSFit_dB, 0) / Info.dBRange * 65535);
enFaceRPE_uint16  = uint16(max(enFaceRPE_dB, 0) / Info.dBRange * 65535);

% 파일 존재 시 삭제 (기존 파일 덮어쓰기)
if exist(paths.enface_isos, 'file'), delete(paths.enface_isos); end
if exist(paths.enface_isos_fit, 'file'), delete(paths.enface_isos_fit); end
if exist(paths.enface_rpe, 'file'),  delete(paths.enface_rpe);  end

imwrite(enFaceISOS_uint16.', paths.enface_isos);
imwrite(enFaceISOSFit_uint16.', paths.enface_isos_fit);
imwrite(enFaceRPE_uint16.',  paths.enface_rpe);

fprintf('  ISOS en-face saved: %s  (size: %dx%d)\n', paths.enface_isos, Nx, Ny);
fprintf('  ISOS fit en-face saved: %s  (size: %dx%d)\n', paths.enface_isos_fit, Nx, Ny);
fprintf('  RPE  en-face saved: %s  (size: %dx%d)\n', paths.enface_rpe,  Nx, Ny);

end

function ISOS_output = selectSavedISOSSurface(ISOS_refined, ISOS_fit, Info)
if shouldUseISOSFitForSavedOutputs(Info)
    ISOS_output = ISOS_fit;
else
    ISOS_output = ISOS_refined;
end
end

function tf = shouldUseISOSFitForSavedOutputs(Info)
tf = isfield(Info, 'outputUseISOSFit') && Info.outputUseISOSFit;
end

function enFace = computeLayerEnface(absImg, layerSurface, halfW, Nz, Nx, Ny)
enFace = zeros(Nx, Ny);
for y = 1:Ny
    for x = 1:Nx
        zCenter = round(layerSurface(x, y));
        if isnan(zCenter) || zCenter < 1 || zCenter > Nz
            continue;
        end
        zLo = max(1, zCenter - halfW);
        zHi = min(Nz, zCenter + halfW);
        enFace(x, y) = mean(absImg(zLo:zHi, x, y));
    end
end
end

function cfg = buildDebugDumpConfig(paths, Info, vol, subvol)
cfg = struct();
cfg.enabled = isfield(Info, 'debugDumpOn') && Info.debugDumpOn;
cfg.datasetId = Info.datasetId;
cfg.vol = vol;
cfg.subvol = subvol;
cfg.rawDir = paths.raw_dump_dir;
cfg.stageDir = paths.stage_dump_dir;
cfg.segDebugDir = paths.seg_debug_dir;
cfg.rawPrefix = paths.raw_dump_prefix;
cfg.stagePrefix = paths.stage_dump_prefix;
cfg.logFile = paths.debug_log;

if isfield(Info, 'debugDumpMaxFrames') && ~isempty(Info.debugDumpMaxFrames)
    maxFrames = max(1, round(Info.debugDumpMaxFrames));
else
    maxFrames = getConfiguredSampleCount(Info, Info.numImgFrames);
end

cfg.frameIndices = selectUniformFrameSamples(Info.numImgFrames, maxFrames);
end

function frameDumpCfg = getFrameDumpConfig(cfg, frame)
frameDumpCfg = struct('enabled', false);

if ~cfg.enabled
    return;
end

if ~ismember(frame, cfg.frameIndices)
    return;
end

frameDumpCfg = cfg;
frameDumpCfg.enabled = true;
frameDumpCfg.frame = frame;
frameDumpCfg.rawMatFile = sprintf('%s_frame%04d_raw.mat', cfg.rawPrefix, frame);
frameDumpCfg.previewFile = sprintf('%s_frame%04d_raw.png', cfg.rawPrefix, frame);
end

function saveDebugSessionMetadata(cfg, Info)
metaFile = sprintf('%s_session.mat', cfg.stagePrefix);
sessionMeta = struct();
sessionMeta.datasetId = cfg.datasetId;
sessionMeta.vol = cfg.vol;
sessionMeta.subvol = cfg.subvol;
sessionMeta.frameIndices = cfg.frameIndices;
sessionMeta.timestamp = datestr(now, 30);
sessionMeta.Info = Info;
save(metaFile, 'sessionMeta', '-v7.3');

appendDebugLog(cfg.logFile, 'Session metadata saved: %s', metaFile);
end

function saveFrameDump(frameDumpCfg, debugStages)
save(frameDumpCfg.rawMatFile, 'debugStages', '-v7.3');

fig = figure('Visible', 'off', 'Position', [100, 100, 1500, 900]);

subplot(2,3,1);
imagesc(double(debugStages.raw_uint16)); colorbar;
title('Raw uint16 frame'); xlabel('A-line'); ylabel('Sample');

subplot(2,3,2);
imagesc(debugStages.used_samples); colorbar;
title('Used samples'); xlabel('A-line'); ylabel('Used sample');

subplot(2,3,3);
imagesc(debugStages.background_subtracted); colorbar;
title('Background subtracted'); xlabel('A-line'); ylabel('Used sample');

subplot(2,3,4);
imagesc(20*log10(abs(debugStages.img_calib) + eps)); colorbar;
title('imgCalib magnitude (dB)'); xlabel('A-line'); ylabel('Depth');

subplot(2,3,5);
imagesc(20*log10(abs(debugStages.calibrated_fringe) + eps)); colorbar;
title('Calibrated fringe magnitude (dB)'); xlabel('A-line'); ylabel('Used sample');

subplot(2,3,6);
imagesc(20*log10(abs(debugStages.fringes_result) + eps)); colorbar;
title('Final fringe result magnitude (dB)'); xlabel('A-line'); ylabel('FT sample');

sgtitle(sprintf('Raw/stage dump | frame %d | lineIdx %d', debugStages.globalFrame, debugStages.lineIdx), 'FontWeight', 'bold');
exportgraphics(fig, frameDumpCfg.previewFile, 'Resolution', 150);
close(fig);

appendDebugLog(frameDumpCfg.logFile, 'Saved raw dump for frame %d: %s', frameDumpCfg.frame, frameDumpCfg.rawMatFile);
end

function saveStageVolumeDump(volData, stageName, cfg, Info, extra)
if ~cfg.enabled
    return;
end

frameIndices = cfg.frameIndices;
stageFile = sprintf('%s_%s.mat', cfg.stagePrefix, stageName);
previewFile = sprintf('%s_%s.png', cfg.stagePrefix, stageName);

stageDump = struct();
stageDump.stageName = stageName;
stageDump.frameIndices = frameIndices;
stageDump.size = size(volData);
stageDump.stats = computeStageStats(volData);
stageDump.extra = extra;
stageDump.previewFrames = cell(1, numel(frameIndices));

for i = 1:numel(frameIndices)
    f = frameIndices(i);
    if ndims(volData) >= 3
        stageDump.previewFrames{i} = convertForDump(volData(:,:,f));
    else
        stageDump.previewFrames{i} = convertForDump(volData);
    end
end

save(stageFile, 'stageDump', '-v7.3');

fig = figure('Visible', 'off', 'Position', [100, 100, 1500, 450]);
previewCount = min(numel(frameIndices), 16);
previewSel = selectUniformFrameSamples(numel(frameIndices), previewCount);
previewCols = min(4, previewCount);
previewRows = ceil(previewCount / previewCols);
for k = 1:numel(previewSel)
    i = previewSel(k);
    subplot(previewRows, previewCols, k);
    showDumpImage(stageDump.previewFrames{i}, stageName, Info);
    title(sprintf('%s | frame %d', stageName, frameIndices(i)), 'Interpreter', 'none');
    xlabel('A-scan'); ylabel('Depth');
end
sgtitle(sprintf('Stage dump: %s', stageName), 'FontWeight', 'bold', 'Interpreter', 'none');
exportgraphics(fig, previewFile, 'Resolution', 150);
close(fig);

appendDebugLog(cfg.logFile, 'Saved stage dump: %s', stageFile);
end

function out = convertForDump(data)
if isreal(data)
    out = single(data);
else
    out = complex(single(real(data)), single(imag(data)));
end
end

function showDumpImage(data, stageName, Info)
if ~isreal(data)
    imagesc(20*log10(abs(data) + eps), [getfieldwithdefault(Info, 'noiseFloor', 0), getfieldwithdefault(Info, 'noiseFloor', 0) + getfieldwithdefault(Info, 'dBRange', 40)]); %#ok<GFLD>
    colormap(gca, 'gray'); colorbar;
    return;
end

if contains(lower(stageName), 'intensity')
    imagesc(10*log10(double(data) + eps), [getfieldwithdefault(Info, 'noiseFloor', 0), getfieldwithdefault(Info, 'noiseFloor', 0) + getfieldwithdefault(Info, 'dBRange', 40)]); %#ok<GFLD>
    colormap(gca, 'gray'); colorbar;
else
    imagesc(double(data)); colorbar;
end
end

function stats = computeStageStats(data)
numelData = numel(data);
maxSamples = 5e5;
if numelData > maxSamples
    idx = round(linspace(1, numelData, maxSamples));
    dataSample = data(idx);
else
    dataSample = data(:);
end

if isreal(dataSample)
    mag = double(dataSample);
else
    mag = abs(double(dataSample));
end

stats = struct();
stats.min = min(mag);
stats.max = max(mag);
stats.mean = mean(mag);
stats.std = std(mag);
stats.p01 = prctile(mag, 1);
stats.p50 = prctile(mag, 50);
stats.p99 = prctile(mag, 99);
end

function appendDebugLog(logFile, fmt, varargin)
fid = fopen(logFile, 'a');
if fid == -1
    return;
end

msg = sprintf(fmt, varargin{:});
fprintf(fid, '[%s] %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'), msg);
fclose(fid);
fprintf('[DEBUG] %s\n', msg);
end

function frameIndices = selectUniformFrameSamples(totalFrames, requestedSamples)
if totalFrames <= 0 || requestedSamples <= 0
    frameIndices = [];
    return;
end

sampleCount = min(totalFrames, max(1, round(requestedSamples)));
frameIndices = unique(max(1, min(totalFrames, round(linspace(1, totalFrames, sampleCount)))));

if numel(frameIndices) < sampleCount
    missing = setdiff(1:totalFrames, frameIndices, 'stable');
    needed = min(sampleCount - numel(frameIndices), numel(missing));
    frameIndices = sort([frameIndices, missing(1:needed)]);
end
end

function sampleCount = getConfiguredSampleCount(Info, totalFrames)
if isfield(Info, 'saveFrameSampleCount') && ~isempty(Info.saveFrameSampleCount)
    sampleCount = round(Info.saveFrameSampleCount);
else
    sampleCount = 300;
end
sampleCount = min(totalFrames, max(1, sampleCount));
end

function value = getfieldwithdefault(s, fieldName, defaultValue)
if isfield(s, fieldName)
    value = s.(fieldName);
else
    value = defaultValue;
end
end

function out = ternary(cond, a, b)
if cond
    out = a;
else
    out = b;
end
end

%% Phase stabilization 비교용 per-subvol en-face 이미지 저장
function savePhaseStabComparisonImages(img, ISOS, RPE, paths, Info, vol, subvol) %#ok<INUSD>
% 서브볼륨별 phase stabilization 결과 비교 이미지를 individual하게 저장
%   1) En-face |projection|     : ISOS → (ISOS+RPE)/2 슬랩 complex projection의 magnitude
%   2) En-face projection phase : 동일 projection의 phase (선택적, PNG only)
%   3) En-face √intensity       : sqrt(|img|) 의 Z 평균

if ~exist(paths.phase_stab_compare_dir, 'dir')
    mkdir(paths.phase_stab_compare_dir);
end

Nz = size(img, 1);

% Slab bounds (PRL 영역)
ISOSv = ISOS(:); ISOSv = ISOSv(~isnan(ISOSv));
RPEv  = RPE(:);  RPEv  = RPEv(~isnan(RPEv));
if isempty(ISOSv) || isempty(RPEv)
    fprintf('  PhaseStabCompare: ISOS/RPE all-NaN, skipping subvol %d.\n', subvol);
    return;
end
PRLstart = max(1, floor(min(ISOSv)));
PRLend   = min(Nz, ceil(max(RPEv)));
if PRLend <= PRLstart
    fprintf('  PhaseStabCompare: invalid PRL range, skipping.\n');
    return;
end

% imgSlab: [Nx Ny Nzs] (MATLAB CAO 부분과 동일한 permute)
imgSlab = permute(img(PRLstart:PRLend, :, :), [2 3 1]);

% Slab-relative 레이어
ISOSslab = ISOS - PRLstart + 1;
RPEslab  = RPE  - PRLstart + 1;
midSlab  = (ISOSslab + RPEslab) / 2;

% Phase slope removal (CAO_Full_Pipeline / Python projBtwnLayers와 동일)
FACz = imgSlab(:,:,2:end) .* conj(imgSlab(:,:,1:end-1));
phaseSlope = angle(mean(FACz, 'all'));
N = PRLend - PRLstart + 1;
zIdx = ceil(-N/2):ceil(N/2)-1;
ramp = reshape(exp(-1i * phaseSlope * zIdx), 1, 1, []);
imgSlabComp = imgSlab .* ramp;

% Projection (ISOSslab → midSlab)
enFaceProj = projBtwnLayers(imgSlabComp, ISOSslab, midSlab);

% √intensity en-face (전체 z 평균)
enFaceSqrtInt = mean(sqrt(abs(img)), 1);     % [1 Nx Ny]
enFaceSqrtInt = squeeze(enFaceSqrtInt);      % [Nx Ny]

% --- 저장: |projection| ---
projAbs = abs(enFaceProj);
projAbsNorm = projAbs / max(projAbs(:) + eps);
projAbs_uint16 = uint16(projAbsNorm * 65535);
if exist(paths.phase_stab_proj_tif, 'file'), delete(paths.phase_stab_proj_tif); end
imwrite(projAbs_uint16.', paths.phase_stab_proj_tif);
saveColormappedPng(projAbs.', 'gray', sprintf('En-face |projection| | d%d vol%d sub%d', ...
    paths.datasetId, vol, subvol), paths.phase_stab_proj_png);

% --- 저장: projection phase ---
projPhase = angle(enFaceProj);
saveColormappedPng(projPhase.', 'twilight', ...
    sprintf('En-face projection phase | d%d vol%d sub%d', paths.datasetId, vol, subvol), ...
    paths.phase_stab_proj_phase_png, [-pi pi]);

% --- 저장: √intensity ---
sqrtIntNorm = enFaceSqrtInt / max(enFaceSqrtInt(:) + eps);
sqrtInt_uint16 = uint16(sqrtIntNorm * 65535);
if exist(paths.phase_stab_sqrtint_tif, 'file'), delete(paths.phase_stab_sqrtint_tif); end
imwrite(sqrtInt_uint16.', paths.phase_stab_sqrtint_tif);
saveColormappedPng(enFaceSqrtInt.', 'gray', sprintf('En-face √intensity (mean Z) | d%d vol%d sub%d', ...
    paths.datasetId, vol, subvol), paths.phase_stab_sqrtint_png);

fprintf('  PhaseStabCompare saved (subvol %d): %s\n', subvol, paths.phase_stab_compare_dir);
end

function saveColormappedPng(data2D, cmapName, titleStr, outFile, climOverride)
% Helper: 2D 배열을 colormapped PNG로 저장
fig = figure('Visible', 'off', 'Position', [100, 100, 900, 800]);
ax = axes(fig);
if nargin >= 5 && ~isempty(climOverride)
    imagesc(ax, data2D, climOverride);
else
    imagesc(ax, data2D);
end
axis(ax, 'image'); axis(ax, 'xy');
try
    colormap(ax, cmapName);
catch
    colormap(ax, 'gray');
end
colorbar(ax);
title(ax, titleStr, 'Interpreter', 'none');
xlabel(ax, 'X'); ylabel(ax, 'Y');
exportgraphics(fig, outFile, 'Resolution', 150);
close(fig);
end

%% Voronoi ownership map (dataset/vol level, 1회 저장)
function saveVoronoiOwnership(paths, Info, vol)
if exist(paths.voronoi_png, 'file') && exist(paths.voronoi_mat, 'file')
    return;
end
if ~exist(paths.voronoi_dir, 'dir')
    mkdir(paths.voronoi_dir);
end

nX = Info.subdivFactors(1);
nY = Info.subdivFactors(2);
FULL_X = Info.numResampLines;
FULL_Y = Info.numScanFrames;
SUB_X  = Info.numImgLines;
SUB_Y  = Info.numImgFrames;

centerX = round(linspace(SUB_X/2, FULL_X - SUB_X/2, nX));
centerY = round(linspace(SUB_Y/2, FULL_Y - SUB_Y/2, nY));
halfX = round(SUB_X/2);
halfY = round(SUB_Y/2);

metas = repmat(struct('sv',0,'cx',0,'cy',0,'xs',0,'xe',0,'ys',0,'ye',0), 1, nX*nY);
for sv = 1:(nX*nY)
    mi = mod(sv-1, nX) + 1;        % MATLAB column-major (ind2sub)
    ni = floor((sv-1)/nX) + 1;
    cx = centerX(mi);
    cy = centerY(ni);
    metas(sv).sv = sv;
    metas(sv).cx = cx;
    metas(sv).cy = cy;
    metas(sv).xs = max(1, cx - halfX + 1);
    metas(sv).xe = min(FULL_X, cx - halfX + SUB_X);
    metas(sv).ys = max(1, cy - halfY + 1);
    metas(sv).ye = min(FULL_Y, cy - halfY + SUB_Y);
end

owner = zeros(FULL_X, FULL_Y, 'uint8');
best  = inf(FULL_X, FULL_Y);
[Xg, Yg] = ndgrid(1:FULL_X, 1:FULL_Y);
for sv = 1:numel(metas)
    m = metas(sv);
    cover = false(FULL_X, FULL_Y);
    cover(m.xs:m.xe, m.ys:m.ye) = true;
    d2 = (double(Xg) - m.cx).^2 + (double(Yg) - m.cy).^2;
    assignMask = cover & (d2 < best);
    owner(assignMask) = sv;
    best(assignMask) = d2(assignMask);
end

save(paths.voronoi_mat, 'owner', 'metas', 'nX', 'nY', 'FULL_X', 'FULL_Y', 'SUB_X', 'SUB_Y', '-v7.3');

% Visualization
fig = figure('Visible', 'off', 'Position', [100 100 900 800]);
ax = axes(fig);
imagesc(ax, owner.'); axis(ax, 'image'); axis(ax, 'xy');
try
    colormap(ax, 'lines');
catch
    colormap(ax, 'jet');
end
caxis(ax, [0 nX*nY]);
colorbar(ax);
hold(ax, 'on');
for sv = 1:numel(metas)
    m = metas(sv);
    plot(ax, m.cx, m.cy, 'w+', 'MarkerSize', 12, 'LineWidth', 2);
    text(ax, m.cx, m.cy + 60, sprintf('sub%d', m.sv), ...
        'Color', 'w', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
end
hold(ax, 'off');
title(ax, sprintf('Voronoi Ownership | d%d vol%d | %dx%d', paths.datasetId, vol, nX, nY));
xlabel(ax, 'X'); ylabel(ax, 'Y');
exportgraphics(fig, paths.voronoi_png, 'Resolution', 150);
close(fig);

fprintf('  Voronoi ownership saved: %s\n', paths.voronoi_png);
end