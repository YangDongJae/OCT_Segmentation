%% Calculate BG and Mirror Calibration Script
close all; clc;

root = 'E:\KAIST-DGIST\1_Oversampled_Noise_Shaping\cal';
filenameB = {'d1bg','d2bg'};
filenameM = {'d1','d2'};
Powers = [22.8e-6; 4.38e-3];
doublePassLoss = 10*log10(Powers(2)/Powers(1));
Info.figurePos14 = getFigurePositions(1, [1,4]);

% Laser Parameters
Info.wllow = 1008e-6;
Info.wlhigh = 1100e-6;
Info.kcenter = pi*(1/Info.wllow + 1/Info.wlhigh);
Info.kbandwidth = 2*pi*(1/Info.wllow - 1/Info.wlhigh);
Info.FDFlip = false;
Info.n = 1.328;

% img Processing Parameters
Info.numSamples = 832;
Info.usedSamples = 1:640;
Info.numUsedSamples = length(Info.usedSamples);
Info.numFTSamples = 1536;
Info.bgLineShift = 237*16*0 + 72*16;
Info.bgLines = 237*16*2;
Cal.trigDelay = 510;
Cal.trigDelayRange = 10;
Cal.numCalibLines = 128*16;

% BG subtraction Parameters
Info.adaptiveBG = true;
Info.adaptiveBGOsc = true;
Info.bgUseRef = true;
Info.bgRef = zeros(Info.numSamples, 1);

% Image Processing Parameters
Info.noiseFloor = 8;
Info.bgBW = 40;
Info.doResampleA = true;

% Scaling Factors
Info.depthPerPixel = 2*pi/Info.kbandwidth*(Info.numUsedSamples/Info.numFTSamples)/Info.n/2;
Info.radPerPixel = 2*pi*(Info.kcenter/Info.kbandwidth)*(Info.numUsedSamples/Info.numFTSamples);

% Calibration-only Parameters
Cal.spectralWindow = kaiser(Info.numUsedSamples,4);
Cal.mirrorBW = 56;
Cal.noiseBW = 125:150;
Cal.axialResFactor = 32;

%% Read BG
fringeBMean = zeros(Info.numUsedSamples, 2);
fringeBOsc = zeros(Info.numUsedSamples, 2);

Info.trigDelay = Cal.trigDelay;

[fringeBMean(:,1), fringeBOsc(:,1), ~, Info.bgRef] = calcBG(fullfile(root,filenameB{1}),Info);

fig1 = figure(1);
subplot(2,1,1)
plot(fringeBMean(:,1));
title('Avg BG 1');

[fringeBMean(:,2), fringeBOsc(:,2)] = calcBG(fullfile(root,filenameB{2}),Info);

figure(1)
subplot(2,1,2)
plot(fringeBMean(:,2));
title('Avg BG 2');
pause(0.01);

%% Load mirror data and isolate mirror peaks

fringeM = zeros(Info.numUsedSamples, Cal.numCalibLines, 2);
fringeMag = zeros(Info.numUsedSamples, 2);
mirrorPhi = zeros(length(Info.usedSamples), 2);

for ii = 1:2
    fidM = fopen([root '\' filenameM{ii} '.data'], 'r', 'l');

    fseek(fidM, 2*(Cal.trigDelay + Info.bgLineShift*Info.numSamples),'bof');
    fringeMTemp = fread(fidM, [Info.numSamples, Cal.numCalibLines], 'uint16=>double');
    fringeMTemp = fringeMTemp(Info.usedSamples,:);

    [~, shift] = alignFringe(mean(fringeMTemp,2),fringeBMean(:,ii),32);
    fprintf('%d\n',shift);

    trigDelay = Cal.trigDelay - shift;
    fseek(fidM, 2*(trigDelay + Info.bgLineShift*Info.numSamples),'bof');
    fringeMTemp = fread(fidM, [Info.numSamples, Cal.numCalibLines], 'uint16=>double');
    fringeM(:,:,ii) = fringeMTemp(Info.usedSamples,:,:);

    fclose(fidM);

    % Background Subtraction
    if Info.adaptiveBG
        a = sum((fringeM(:,:,ii)-2^15).*(fringeBMean(:,ii)-2^15),1)./sum((fringeBMean(:,ii)-2^15).^2,1);
        fringeM(:,:,ii) = (fringeM(:,:,ii)-2^15)./a - (fringeBMean(:,ii)-2^15);
    else
        fringeM(:,:,ii) = fringeM(:,:,ii) - fringeBMean(:,ii);
    end

    if Info.adaptiveBGOsc && any(fringeBOsc(:,ii) ~= 0)
        a = sum(fringeM(:,:,ii).*fringeBOsc(:,ii),1)./sum(fringeBOsc(:,ii).^2,1);
        fringeM(:,:,ii) = fringeM(:,:,ii) - a.*fringeBOsc(:,ii);
    end

    fig2 = figure(2);
    % set(fig2, 'OuterPosition', Cal.figurePos{2});
    subplot(2,1,ii)
    plot(fringeM(:,:,ii));
    title(['BS imgs ' sprintf('%d',ii)]);

    % Space domain and intensity
    if Info.FDFlip
        imgM = ifft([fringeM(:,:,ii); zeros(Info.numFTSamples-Info.numUsedSamples, Cal.numCalibLines);]);
    else
        imgM = ifft([zeros(Info.numFTSamples-Info.numUsedSamples, Cal.numCalibLines); fringeM(:,:,ii)]);
    end

    imgMAbs = sqrt(real(imgM).^2 + imag(imgM).^2);

    imgMAbs(1:Info.bgBW,:) = 0;

    % Analytic signal by leaving the mirror bright band and zeroing the rest
    [~, maxloc] = max(mean(imgMAbs(1:Info.numFTSamples/2,:),2));

    imgM(1:maxloc-Cal.mirrorBW,:) = 0;
    imgM(maxloc+Cal.mirrorBW:end,:) = 0;

    fig3 = figure(3);
    % set(fig3, 'OuterPosition', Cal.figurePos{3});
    plot(20*log10(abs(mean(imgM,2))));
    title('Raw Mirrors');
    xlim([1 Info.numFTSamples/4]);
    ylabel('dB');
    hold on;

    fringeMAnalLong = mean(fft(imgM),2);
    if Info.FDFlip
        fringeMAnal = fringeMAnalLong(1:Info.numUsedSamples);
    else
        fringeMAnal = fringeMAnalLong(Info.numFTSamples-Info.numUsedSamples+1:end);
    end
    mirrorPhi(:,ii) = unwrap(angle(fringeMAnal));

    fig4 = figure(4);
    % set(fig4, 'OuterPosition', Cal.figurePos{4});
    subplot(2,1,ii)
    plot(real(fringeMAnal));
    title(['Extracted Avg img ' sprintf('%d',ii)]);
    hold on;

    fringeMag = fringeMag + abs(fringeMAnal);
end

%% Generate Resampling Trace

airGapPhase = sgolayfilt(mirrorPhi(:,1) - mirrorPhi(:,2),3,101);
Info.resampTraceA = (airGapPhase-airGapPhase(1))/(airGapPhase(end)-airGapPhase(1));

fig6 = figure(6);
% set(fig6, 'OuterPosition', Cal.figurePos{6});
subplot(2,1,1)
plot(Info.resampTraceA);
title('Resampling Trace');
ylabel('rad');

%% Spectral Window
if Info.doResampleA
    fringeMag = interp1(Info.resampTraceA,fringeMag,linspace(0,1,Info.numUsedSamples).','spline');
end
fringeMag = fringeMag/max(fringeMag);
Info.spectralWindow = sgolayfilt(Cal.spectralWindow ./ fringeMag,11,101);

fig5 = figure(5);
% set(fig5, 'OuterPosition', Cal.figurePos{5});
plot(Info.spectralWindow);
title('Spectral Window');

%% Resample and Generate Dispersion Compensation Factor

% resample the mirror phase
if Info.doResampleA
    mirrorPhi = interp1(Info.resampTraceA,mirrorPhi,linspace(0,1,Info.numUsedSamples).','spline');
end
mirrorPhiAvg = mean(mirrorPhi,2);

n = 5; % order of dispersion
ktemp = (ceil(-Info.numUsedSamples/2):ceil(Info.numUsedSamples/2)-1).'/Info.numUsedSamples;
p = polyfit(ktemp,mirrorPhiAvg,n);
dispFit = polyval([p(1:n-1) zeros(1,2)],ktemp);
dispPhi = mirrorPhiAvg - polyval([zeros(1,n-1) p(end-1:end)],ktemp);

Info.dispComp = exp(-1i*dispFit);

figure(6)
subplot(2,1,2)
plot(dispPhi);
hold on;
plot(dispFit);
hold off;
title('Delay Mismatch');
ylabel('rad');

%% Check if results are good

for ii = 1:2
    Info.bgMean = fringeBMean(:,ii);
    Info.bgOsc = fringeBOsc(:,ii);
    noiseProfile = calcNoise(fullfile(root, filenameB{ii}),Info);

    if Info.doResampleA
        fringeMRe = interp1(Info.resampTraceA, fringeM(:,:,ii),...
            linspace(0,1,Info.numUsedSamples).','spline');
    else
        fringeMRe = fringeM(:,:,ii);
    end

    fringeMRe = fringeMRe.*Info.dispComp.*Info.spectralWindow;

    % Space domain
    if Info.FDFlip
        imgMRe = ifft([fringeMRe; zeros(Info.numFTSamples-Info.numUsedSamples, Cal.numCalibLines)]);
    else
        imgMRe = ifft([zeros(Info.numFTSamples-Info.numUsedSamples, Cal.numCalibLines); fringeMRe]);
    end

    imgMReAbs = sqrt(real(imgMRe).^2 + imag(imgMRe).^2)./...
        repmat(interpft(noiseProfile,Info.numFTSamples,1), [1 Cal.numCalibLines]);

    if ii == 1
        fig7 = figure(7);
        % set(fig7, 'OuterPosition', Cal.figurePos{7});
        plot(20*log10(imgMReAbs));
        title('Calibrated Mirror');
        xlim([1 Info.numFTSamples/4]);
        ylabel('dB');

        % Sensitivity
        [peakVal, peakPos] = max(imgMReAbs(Info.bgBW+1:end,:),[],1);
        signal = max(peakVal,[],2);
        noise = mean(std(imgMReAbs(Cal.noiseBW,:),0,2),1);
        SNR = 20*log10(signal/noise);
        sensitivity = SNR + 2*doublePassLoss;
        fprintf('SNR = %.1f dB, Sensitivity = %.1f dB\n',SNR,sensitivity);

        % Phase stability
        meanPeakPos = round(mean(peakPos))+Info.bgBW;
        FAC = imgMRe(:,2:end).*conj(imgMRe(:,1:end-1));
        DoppPhase = unwrap(angle(FAC(meanPeakPos,:)));
        DoppPhaseFit = sgolayfilt(DoppPhase,3,101);
        DoppPhase = DoppPhase-DoppPhaseFit;
        phaseNoise = std(DoppPhase);

        figure(71)
        plot(DoppPhase);
        fprintf('Phase Stability = %.1f mrad\n',phaseNoise*1000);
    end

    imgMReARAbs = interpft(imgMReAbs,Info.numFTSamples*Cal.axialResFactor);
    imgMReARAbsAvg = mean(imgMReARAbs,2);
    imgMReARAbsAvg(1:(Info.bgBW-1)*Cal.axialResFactor+1) = 0;
    [maxval, maxloc] = max(imgMReARAbsAvg(1:Info.numFTSamples*Cal.axialResFactor/2));
    imgMReARAbsAvg = imgMReARAbsAvg/maxval;

    fig8 = figure(8);
    % set(fig8, 'OuterPosition', Cal.figurePos{8});
    plot((-maxloc+1:Info.numFTSamples*Cal.axialResFactor-maxloc)*Info.depthPerPixel/Cal.axialResFactor*1e3, 20*log10(imgMReARAbsAvg));
    title('Axial Profile');
    xlim([-40 40]);
    xlabel('distance in tissue (\mum)');
    ylabel('dB');
    grid on;
    hold on;
end

if exist([root '\info.mat'], 'file')
    delete([root '\info.mat']);
end

save([root '\info.mat'], 'Info');