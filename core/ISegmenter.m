classdef (Abstract) ISegmenter < handle
    methods (Abstract)
        [ILM, NFL, ISOS, RPE] = segmentPRLNFL(obj, intImg, subONHmask, Info)
    end
end
