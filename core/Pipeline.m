classdef Pipeline < handle
% CORE.PIPELINE  Interfaces-first façade around your processing.
    properties
        Info            % your existing Info struct (unchanged for now)
        IO   core.IDataIO
        PS   core.IPhaseStabilizer
        SEG  core.ISegmenter
        CAO  core.ICAO
        ISAM core.IISAM
        DataFile string
    end

    methods
        function obj = Pipeline(info, io, ps, seg, cao, isam)
            obj.Info = info;
            obj.IO   = io;
            obj.PS   = ps;
            obj.SEG  = seg;
            obj.CAO  = cao;
            obj.ISAM = isam;
        end

        function run(obj, dataFile, vols, subvols)
            I = obj.Info;
            obj.DataFile = string(dataFile);
            obj.IO.open(obj.DataFile);

            % --- Precompute once (exactly as in your legacy preamble) ---
            if ~I.doResample, I.numResampLines = I.numScanLines; end
            I.numSubvolumes = I.subdivFactors(1)*I.subdivFactors(2);
            I.centerX = round(linspace(I.numImgLines/2, I.numResampLines-I.numImgLines/2, I.subdivFactors(1)));
            I.centerY = round(linspace(I.numImgFrames/2, I.numScanFrames-I.numImgFrames/2, I.subdivFactors(2)));

            % Background, noise, dispersion, Zernikes, ONH masks, etc.
            % Keep calling your existing functions here or behind adapters if you prefer.

            obj.Info = I;

            for vol = vols
                % Motion/ONH setup can remain as side-file logic; IO adapter handles load/save.
                [validSubvols, subONHmaskBase] = obj.computeValidityForVol(vol); %#ok<ASGLU>

                for subvol = subvols
                    obj.processAndSaveSubvol(vol, subvol);
                end
            end

            obj.IO.close();
        end
    end

    methods (Access = private)
        function [fringes, img, layers] = processAndSaveSubvol(obj, vol, subvol)
            I = obj.Info;

            % ---- read raw -> per-frame fringes ----
            fringes = zeros(I.numFTSamples, I.numImgLines, I.numImgFrames, 'like', 1i);
            for frame = 1:I.numImgFrames
                [firstRawLine, numRawLines] = obj.findRawLineWindow(subvol, frame);
                f = obj.IO.readFringes(I, vol, subvol, frame, firstRawLine, numRawLines);
                fringes(:,:,frame) = obj.postReadCalibration(f, I, firstRawLine, numRawLines); % your existing processFrame internals
            end

            % ---- phase stabilization ----
            [fringes, cumX, cumY] = obj.PS.stabilize(fringes, I, obj.DataFile, vol); %#ok<ASGLU>

            % ---- image domain ----
            img = ifft(fringes);
            img = img(1:I.numImgPixels,:,:);

            % ---- segmentation ----
            [m,n] = ind2sub(I.subdivFactors, subvol);
            lineShift  = I.centerX(m) - round(I.numImgLines/2);
            frameShift = I.centerY(n) - round(I.numImgFrames/2);
            subONHmask = I.ONHmask(lineShift+1:lineShift+I.numImgLines, ...
                                   frameShift+1:frameShift+I.numImgFrames);
            [ILM, NFL, ISOS, RPE] = obj.SEG.segmentPRLNFL(real(img).^2 + imag(img).^2, subONHmask, I);
            layers = core.Types.Layers(ILM,NFL,ISOS,RPE);

            % ---- CAO (optional) ----
            if I.CAOenable
                [img, CAOfilter] = obj.CAO.applyCAO(img, layers, vol, subvol, I);
            end

            % ---- ISAM (optional, works in k-space) ----
            if I.ISAMenable
                fringes = fft(fft(img,[],2),[],3); % prepare if needed
                fringes = obj.ISAM.applyISAM(fringes, I.zfMap(vol), I);
                img = ifft(ifft(ifft(fringes,[],3),[],2),[],1);
                img = img(1:I.numImgPixels,:,:);
            end

            % ---- saving (optional) - via IO adapter ----
            % obj.IO.writeImage('Int', vol, subvol, frame, ...)
        end

        function [firstRawLine, numRawLines] = findRawLineWindow(obj, subvol, frame)
            % Extracted from your legacy processFrame (resampling index math)
            I = obj.Info;
            [m,n] = ind2sub(I.subdivFactors, subvol);
            frameShift = I.centerY(n) - round(I.numImgFrames/2);
            lineShift  = I.centerX(m) - round(I.numImgLines/2) - I.motionLineShift(frameShift+frame);

            if I.doResample
                if all(I.resampTraceB(2:end) > lineShift + 1)
                    firstRawLine = 1;
                elseif any(I.resampTraceB(2:end) > lineShift + 1)
                    firstRawLine = find(I.resampTraceB > lineShift + 1, 1, 'first') - 1;
                else
                    firstRawLine = 1;
                end

                if all(I.resampTraceB(1:end-1) < lineShift + I.numImgLines)
                    lastRawLine = I.numScanLines;
                elseif any(I.resampTraceB(1:end-1) < lineShift + I.numImgLines)
                    lastRawLine = find(I.resampTraceB < lineShift + I.numImgLines, 1, 'last') + 1;
                else
                    lastRawLine = I.numScanLines;
                end
                numRawLines = lastRawLine - firstRawLine + 1;
            else
                firstRawLine = lineShift + 1;
                numRawLines  = I.numImgLines;
            end
        end

        function fringesResult = postReadCalibration(~, fringes, I, firstRawLine, numRawLines)
            % The **body** of your legacy processFrame from “Background Subtraction”
            % down to constructing fringesResult—unchanged math. Keep it here
            % for now (or split into smaller helpers later).
            % TODO: paste your existing processFrame inner logic here intact.
            fringesResult = fringes; % placeholder to compile; replace with your logic
        end

        function [validSubvols, subONHmaskBase] = computeValidityForVol(obj, vol)
            % Stub to keep façade clean; for now, copy your ONH detection logic here
            I = obj.Info;
            if I.excludeONH
                I.ONHmask = legacy.findONH(obj.DataFile,vol,I);
                I.validSubvols = false(I.subdivFactors);
                I.partialSubvols = false(I.subdivFactors);
                for sub = 1:I.subdivFactors(1)*I.subdivFactors(2)
                    [m,n] = ind2sub(I.subdivFactors,sub);
                    lineShift  = I.centerX(m) - I.numImgLines/2;
                    frameShift = I.centerY(n) - I.numImgFrames/2;
                    subONHmask = I.ONHmask(lineShift+1:lineShift+I.numImgLines,frameShift+1:frameShift+I.numImgFrames);
                    if nnz(~subONHmask)/numel(subONHmask) > 1/8
                        I.validSubvols(sub) = true;
                    end
                end
            else
                I.validSubvols = true(I.subdivFactors);
                I.ONHmask = false(I.numResampLines, I.numScanFrames);
            end
            obj.Info = I;
            validSubvols = I.validSubvols;
            subONHmaskBase = I.ONHmask;
        end
    end
end
