classdef (Abstract) IDataIO < handle
% Read/write primitives for your raw .data and outputs.
    methods (Abstract)
        open(obj, dataFile)                 % prepare resources
        close(obj)                          % release resources

        % Read a block needed by processFrame; implementers decide buffering
        fringes = readFringes(obj, Info, vol, subvol, frame, firstRawLine, numRawLines)

        % Write convenience (optional — no-ops in first pass)
        writeImage(obj, tag, vol, subvol, frame, imgUint16)
        writeEnFace(obj, tag, vol, subvol, imgUint16)
        saveVars(obj, fileTag, S)           % save struct of vars
        tf = exists(obj, fileTag)
        S  = loadVars(obj, fileTag, varnames)
    end
end
