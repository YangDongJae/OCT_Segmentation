classdef (Abstract) ICAO < handle
    methods (Abstract)
        % Returns (img or fringes) and CAO filter if produced
        [imgOut, CAOfilter] = applyCAO(obj, imgIn, layers, vol, subvol, Info)
    end
end
