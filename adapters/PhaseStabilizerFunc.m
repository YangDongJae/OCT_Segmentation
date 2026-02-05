classdef PhaseStabilizerFunc < handle & core.IPhaseStabilizer
    methods
        function [fringes, cumX, cumY] = stabilize(~, fringes, Info, varargin)
            switch numel(varargin)
                case 0
                    [fringes, cumX, cumY] = stabilizePhase(fringes, Info);
                case 2
                    dFileName = varargin{1}; vol = varargin{2};
                    [fringes, cumX, cumY] = stabilizePhase(fringes, dFileName, vol, Info);
                otherwise
                    error('Use stabilize(fringes,Info) or (fringes,Info,dataFile,vol)');
            end
        end
    end
end
