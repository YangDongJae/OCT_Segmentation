classdef TestPipelineSmoke < matlab.unittest.TestCase
    methods(Test)
        function runOneSubvol(t)
            rng(1);

            % Resolve fixture path robustly (works regardless of current folder)
            thisFile   = mfilename('fullpath');
            testsDir   = fileparts(thisFile);
            fixturesDir= fullfile(testsDir,'fixtures');
            infoPath   = fullfile(fixturesDir,'Info_fixture.mat');

            % Fallback: if someone placed the file in the project root
            if ~exist(infoPath,'file')
                rootFallback = fullfile(fileparts(testsDir), 'Info_fixture.mat');
                if exist(rootFallback,'file')
                    infoPath = rootFallback;
                end
            end

            t.assertTrue(exist(infoPath,'file')==2, sprintf( ...
                'Fixture not found.\nTried:\n  %s\n  %s\npwd = %s', ...
                fullfile(fixturesDir,'Info_fixture.mat'), ...
                fullfile(fileparts(testsDir),'Info_fixture.mat'), ...
                pwd));

            S = load(infoPath);
            Info = S.Info;

            io  = adapters.DataIOFromRaw();
            ps  = adapters.PhaseStabilizerFunc();
            seg = adapters.SegmenterFunc();
            cao = adapters.CAOFunc();
            isam= adapters.ISAMFunc();

            P = core.Pipeline(Info, io, ps, seg, cao, isam);
            P.run("tests/fixtures/demo", 1, 1);  % adjust if your demo file is elsewhere

            t.verifyTrue(true);  % reached end without errors
        end
    end
end