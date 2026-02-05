classdef Types
    methods (Static)
        function L = Layers(ILM,NFL,ISOS,RPE)
            L = struct('ILM',ILM,'NFL',NFL,'ISOS',ISOS,'RPE',RPE);
        end
    end
end
