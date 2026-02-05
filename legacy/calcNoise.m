function noiseProfile = calcNoise(dFileName, Info)

fid = fopen([dFileName '.data'], 'r', 'l');
fseek(fid, 2*(Info.trigDelay + Info.numSamples*Info.bgLineShift), 'bof');
bgFrame = fread(fid, [Info.numSamples, Info.bgLines], 'uint16=>double');
bgFrame = bgFrame(Info.usedSamples,:);

if Info.adaptiveBG
    for line = 1:Info.bgLines
        a = sum((bgFrame(:,line)-2^15).*(Info.bgMean-2^15))/sum((Info.bgMean-2^15).^2);
        bgFrame(:,line) = (bgFrame(:,line)-2^15)/a - Info.bgMean + 2^15;
    end
else
    bgArray = repmat(Info.bgMean,[1, size(bgFrame,2)]);
    bgFrame = bgFrame-bgArray;
end

if Info.adaptiveBGOsc && any(Info.bgOsc ~= 0)
    for line = 1:Info.bgLines
        a = sum(bgFrame(:,line).*Info.bgOsc)/sum(Info.bgOsc.^2);
        bgFrame(:,line) = bgFrame(:,line) - a*Info.bgOsc;
    end
end

if Info.doResampleA
    bgFrame = interp1(Info.resampTraceA, bgFrame,...
        linspace(0,1,Info.numUsedSamples).','spline');
end

bgFrameCalib = bgFrame.*repmat(Info.dispComp.*Info.spectralWindow, [1, Info.bgLines]);

noiseProfile = Info.numUsedSamples/Info.numFTSamples/0.9265*sgolayfilt(std(abs(ifft(bgFrameCalib)),0,2),3,51)*10^(Info.noiseFloor/20);

end