function fringeS = resampleISAM(fringeS, zf, Info, axis)

kl = Info.n*2*pi/Info.wlhigh;
kh = Info.n*2*pi/Info.wllow;
ke = (kh-kl)/(Info.numUsedSamples-1)*(Info.numFTSamples-Info.numUsedSamples);

if Info.FDFlip
    k0 = linspace(-kh, -kl + ke, Info.numFTSamples).';
    kb = linspace(-kh, -kl + ke, Info.numFTSamples).';
    sign = -1;
else
    k0 = linspace(kl - ke, kh, Info.numFTSamples).';
    kb = linspace(kl - ke, kh, Info.numFTSamples).';
    sign = 1;
end

kbsq = kb.^2;

switch axis
    case 'x'
        fringeS = fringeS .* exp(2i*k0*zf*Info.depthPerPixel);

        Qx = 2*pi/(Info.ISAMscanFactor*Info.scanSize(1)*Info.numImgLines/Info.numResampLines) ...
            *ifftshift(ceil(-Info.numImgLines/2):ceil(Info.numImgLines/2)-1);

        str = [];
        for line = 2:ceil(Info.numImgLines/2)
            if mod(line,10) == 0
                fprintf(repmat('\b', [1,length(str)]));
                str = sprintf('ISAM Horizontal Resampling line %d/%d', line, ceil(Info.numImgLines/2));
                fprintf(str);
            end

            K0 = sign*sqrt(kbsq + Qx(line)^2/4);
            fringeS(:, [line, Info.numImgLines-line+2], :) = ...
                interp1(k0, fringeS(:, [line, Info.numImgLines-line+2], :), K0, 'linear', 0);
        end
        fprintf(repmat('\b', [1,length(str)]));

        fringeS(isnan(fringeS)) = 0;
        fringeS = fringeS .* exp(-2i*kb*zf*Info.depthPerPixel);

    case 'y'

        fringeS = fringeS .* exp(2i*k0*zf*Info.depthPerPixel);

        Qy = 2*pi/(Info.ISAMscanFactor*Info.scanSize(2)*Info.numImgFrames/Info.numScanFrames)...
            *ifftshift(ceil(-Info.numImgFrames/2):ceil(Info.numImgFrames/2)-1);

        str = [];
        for frame = 2:ceil(Info.numImgFrames/2)
            if mod(frame,10) == 0
                fprintf(repmat('\b', [1,length(str)]));
                str = sprintf('ISAM Vertical Resampling frame %d/%d', frame, ceil(Info.numImgFrames/2));
                fprintf(str);
            end

            K0 = sign*sqrt(kbsq + Qy(frame)^2/4);
            fringeS(:, :, [frame, Info.numImgFrames-frame+2]) = ...
                interp1(k0, fringeS(:, :, [frame, Info.numImgFrames-frame+2]), K0, 'linear', 0);
        end
        fprintf(repmat('\b', [1,length(str)]));

        fringeS(isnan(fringeS)) = 0;
        fringeS = fringeS .* exp(-2i*kb*zf*Info.depthPerPixel);

    otherwise
        error('Input axis x or y');
end

end