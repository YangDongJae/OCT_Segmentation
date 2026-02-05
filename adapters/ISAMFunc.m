classdef ISAMFunc < handle & core.IISAM
    methods
        function fringes = applyISAM(~, fringes, zf, Info)
            % Call your legacy resampleISAM twice (x then y)
            fringes = resampleISAM(fringes, zf, Info, 'x');
            fringes = resampleISAM(fringes, zf, Info, 'y');
        end
    end
end
