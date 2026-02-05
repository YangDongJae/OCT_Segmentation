classdef SegmenterFunc < handle & core.ISegmenter
    methods
        function [ILM, NFL, ISOS, RPE] = segmentPRLNFL(~, intImg, subONHmask, Info) %#ok<INUSD>
            % Note: subONHmask is ignored in bottom-up segmentation (RPE-first approach)
            % RPE and ISOS are more robust and don't require ONH masking
            [ILM, NFL, ISOS, RPE] = segmentPRLNFL(intImg, Info);
        end
    end
end
