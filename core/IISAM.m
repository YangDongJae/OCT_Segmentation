classdef (Abstract) IISAM < handle
    methods (Abstract)
        % Input can be fringes or img depending on your design
        fringes = applyISAM(obj, fringes, zf, Info)
    end
end
