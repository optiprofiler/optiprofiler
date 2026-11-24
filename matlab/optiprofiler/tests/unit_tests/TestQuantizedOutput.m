classdef TestQuantizedOutput < matlab.unittest.TestCase
%TESTQUANTIZEDOUTPUT The value recorded for a returned point is that of the problem the histories describe.
%   With the 'quantized' feature and ground_truth = true the featured problem is the ground truth. The
%   histories held its values, but the value recorded for the point a solver returns was the original
%   objective there, so that output-based profiles compared another objective than history-based ones.
    properties
        OldCwd
        OldPath
        WorkDir
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            cd(testCase.WorkDir);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            path(testCase.OldPath);
            if exist(testCase.WorkDir, 'dir') == 7, rmdir(testCase.WorkDir, 's'); end
        end
    end
    methods (Static)
        function x = shift(fun, x0, varargin)
            % One evaluation at the returned point, which is off the mesh.
            x = x0 + 0.3;
            fun(x);
        end
        function x = stay(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
        function value = rosenbrock(x)
            value = 100 * (x(2) - x(1)^2)^2 + (1 - x(1))^2;
        end
    end
    methods (Access = private)
        function record = solve(testCase, name, ground_truth)
            options = struct('problem_names', {{'ROSENBR'}}, 'feature_name', 'quantized', 'mesh_size', 1, 'ground_truth', ground_truth, ...
                'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 5, 'draw_hist_plots', 'none', 'silent', true, ...
                'savepath', fullfile(testCase.WorkDir, name));
            benchmark({@TestQuantizedOutput.shift, @TestQuantizedOutput.stay}, options);
            saved = dir(fullfile(options.savepath, 'out', '*', 'test_log', 'data_for_loading.mat'));
            testCase.assertNumElements(saved, 1);
            data = load(fullfile(saved.folder, saved.name));
            record = data.results_plibs{1};
        end
    end
    methods (Test)
        function outputOfTheGroundTruthIsTheQuantizedValue(testCase)
            % ROSENBR starts at (-1.2, 1). The first solver returns (-0.9, 1.3), which the mesh of size 1
            % moves to (-1, 1): the quantized objective is 4 there, the original one 27.62 at the point itself.
            returned = [-1.2; 1] + 0.3;
            on_mesh = TestQuantizedOutput.rosenbrock(round(returned));
            off_mesh = TestQuantizedOutput.rosenbrock(returned);
            testCase.assertEqual(on_mesh, 4, 'AbsTol', 1e-12);
            record = testCase.solve('truth', true);
            testCase.verifyEqual(record.fun_outs(1, 1, 1), on_mesh, 'AbsTol', 1e-12);
            % The history of the solver holds the same value for that evaluation.
            testCase.verifyEqual(record.fun_histories(1, 1, 1, 1), on_mesh, 'AbsTol', 1e-12);
            testCase.verifyEqual(record.fun_outs(1, 1, 1), record.fun_histories(1, 1, 1, 1));

            % With ground_truth = false the original problem is the truth, for the history and for the output.
            record = testCase.solve('original', false);
            testCase.verifyEqual(record.fun_outs(1, 1, 1), off_mesh, 'RelTol', 1e-12);
            testCase.verifyEqual(record.fun_histories(1, 1, 1, 1), off_mesh, 'RelTol', 1e-12);
        end
    end
end
