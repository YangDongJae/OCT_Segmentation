classdef (Abstract) IPhaseStabilizer < handle
    methods (Abstract)
        % Must return stabilized fringes; may also return cum phases
        [fringes, cumPhaseX, cumPhaseY] = stabilize(obj, fringes, Info, varargin)
        % varargin: optionally (dataFile, vol) to mimic legacy fast path
    end
end