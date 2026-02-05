function scanFactor = optimizeISAM_surrogate(imgSlab, dz, ILMslab, NFLslab, Info)

ImgSlab = fft2(imgSlab);

options = optimoptions('surrogateopt','MaxFunctionEvaluations',256);

lossFun = @(scanSize) evalContrast(scanSize, ImgSlab, dz, ILMslab, NFLslab, Info);
scanFactor = surrogateopt(lossFun, Info.ISAMscanFactorLB, Info.ISAMscanFactorUB, options);

fprintf('Optimized Field Size Factor: %.3f\n', scanFactor);

end

function L = evalContrast(scanFactor, ImgSlab, dz, ILMslab, NFLslab, Info)

imgSlab = applyISAMphase(scanFactor, ImgSlab, dz, Info);

absImg = projBtwnLayers(abs(imgSlab),ILMslab,NFLslab);

L = mean(absImg,'all').^2;

figure(900)
imagesc(absImg.'); colormap gray;
title(sprintf('Scale Factor: %.2f, Loss: %f', scanFactor, L));
pause(0.01);

end

function img = applyISAMphase(scanFactor, Img, dz, Info)

kc = Info.n*pi*(1/Info.wlhigh+1/Info.wllow);

if Info.FDFlip
    sign = -1;
else
    sign = 1;
end

kx = 2*pi/(scanFactor*Info.scanSize(1)*Info.numImgLines/Info.numResampLines)...
    *ifftshift(ceil(-Info.numImgLines/2):ceil(Info.numImgLines/2)-1);
ky = 2*pi/(scanFactor*Info.scanSize(2)*Info.numImgFrames/Info.numScanFrames)...
    *ifftshift(ceil(-Info.numImgFrames/2):ceil(Info.numImgFrames/2)-1);

% Apply ISAM phase
ISAMphase = zeros(size(Img,1),size(Img,2));

for line = 2:Info.numImgLines/2
    ISAMphase([line, Info.numImgLines-line+2], :)...
        = ISAMphase([line, Info.numImgLines-line+2], :) + sign*2*kc*(1-sqrt(1-(kx(line)/(2*kc))^2))*dz*Info.depthPerPixel;
end

for frame = 2:Info.numImgFrames/2
    ISAMphase(:,[frame, Info.numImgFrames-frame+2])...
        = ISAMphase(:,[frame, Info.numImgFrames-frame+2]) + sign*2*kc*(1-sqrt(1-(ky(frame)/(2*kc))^2))*dz*Info.depthPerPixel;
end

img = ifft2(Img.*exp(1i*repmat(ISAMphase,[1 1 size(Img,3)])));

end