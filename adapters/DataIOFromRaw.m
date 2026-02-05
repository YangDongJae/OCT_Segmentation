classdef DataIOFromRaw < handle & core.IDataIO
    properties
        fid = -1;
        dataFile string
    end
    methods
        function open(obj, dataFile)
            obj.dataFile = dataFile;
            obj.fid = fopen(dataFile + ".data",'r','l');
            assert(obj.fid>0, 'Failed to open %s.data', dataFile);
        end
        function close(obj)
            if obj.fid>0, fclose(obj.fid); obj.fid = -1; end
        end
        function fringes = readFringes(obj, I, vol, subvol, frame, firstRawLine, numRawLines)
            [m, n] = ind2sub(I.subdivFactors,subvol);
            frameShift = I.centerY(n) - round(I.numImgFrames/2);
            lineShift  = I.centerX(m) - round(I.numImgLines/2);
            lineIdx = I.initLineShift ...
                + (frameShift + frame + (I.numScanFrames+I.numFlybackFrames)*(vol-1) - 1) ...
                *(I.numScanLines + I.numFlybackLines) + firstRawLine - 1;
            fseek(obj.fid, 2*(I.trigDelay + I.numSamples*(lineIdx-1)), 'bof');
            fringes = fread(obj.fid, [I.numSamples, numRawLines], 'uint16=>single');
            fringes = fringes(I.usedSamples,:);
        end

        % Optional outputs (no-ops initially)
        function writeImage(~,~,~,~,~,~), end
        function writeEnFace(~,~,~,~,~), end
        function saveVars(~, fileTag, S), save(fileTag, '-struct','S'); end
        function tf = exists(~, fileTag), tf = exist(fileTag,'file')==2; end
        function S = loadVars(~, fileTag, varnames), S = load(fileTag, varnames{:}); end
    end
end
