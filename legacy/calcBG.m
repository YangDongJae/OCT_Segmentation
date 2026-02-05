function [bgMean, bgOsc, trigDelay, bgMeanFull] = calcBG(dFileName, Info)

fig1 = figure(100);
set(fig1,'OuterPosition',Info.figurePos14{1});
subplot(4,1,1)
plot(Info.bgRef(Info.usedSamples));
xlim([0 Info.numUsedSamples])
title('Calib BG Mean Fringe')
xlabel('Samples')
pause(0.01);

% calculate BG (ref arm balance detection residual) from BG frame
fid = fopen([dFileName '.data'],'r','l');

fseek(fid, 2*(Info.trigDelay + Info.numSamples*Info.bgLineShift), 'bof');
bgFrame = fread(fid,[Info.numSamples, Info.bgLines], 'uint16=>double');

if Info.bgUseRef && any(Info.bgRef ~= 0)
    bgRef = Info.bgRef-2^15;
    bgMean = mean(bgFrame, 2) - 2^15;

    [~, shift] = alignFringe(bgMean, bgRef, 32);
    trigDelay = Info.trigDelay - shift;

    fseek(fid, 2*(trigDelay + Info.numSamples*Info.bgLineShift), 'bof');
    bgFrame = fread(fid,[Info.numSamples, Info.bgLines], 'uint16=>double');
else
    trigDelay = Info.trigDelay;
end

bgMeanFull = mean(bgFrame, 2);
bgMean = bgMeanFull(Info.usedSamples);
bgFrame = bgFrame(Info.usedSamples,:);


figure(100)
subplot(4,1,2)
plot(bgMean);
xlim([0 Info.numUsedSamples])
title(sprintf('BG Mean Fringe, trigDelay = %d',trigDelay))
xlabel('Samples')
pause(0.01);

bgFrameRes = imfilter(bgFrame-repmat(bgMean,[1 Info.bgLines]),1/501*ones(1, 501),'conv','same');

bgFrameResSum = sum(abs(bgFrameRes),1);
[pxx, f] = plomb(bgFrameResSum,1:Info.bgLines);
[val, loc] = max(pxx);
if val > 2*pxx(1)
    T = round(1/f(loc));
    L = T*floor(Info.bgLines/T);

    figure(100)
    subplot(4,1,3)
    imagesc(bgFrameRes.', [-1000 1000]);
    title('BG Fringe Fluctuation')
    ylabel('A-scans')
    xlabel('Samples')
    colormap jet;
    pause(0.01);

    BgFrameRes = fft(bgFrameRes(:,1:L),[],2);
    bgOsc = BgFrameRes(:,1+L/T);
    val = max(abs(bgOsc));
    theta = sum(bgOsc)/abs(sum(bgOsc));
    bgOsc = real(bgOsc/val/theta);

    for line = 1:Info.bgLines
        a = sum(bgFrameRes(:,line).*bgOsc)/sum(bgOsc.^2);
        bgFrameRes(:,line) = bgFrameRes(:,line) - a*bgOsc;
    end

    figure(100)
    subplot(4,1,4)
    plot(bgOsc);
    xlim([0 Info.numUsedSamples])
    title('BG Oscillatory Pattern')
    xlabel('Samples')
    pause(0.01);
else
    bgOsc = zeros(size(bgMean));
end

fclose(fid);

end