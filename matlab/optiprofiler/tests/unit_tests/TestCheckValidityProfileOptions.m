classdef TestCheckValidityProfileOptions < matlab.unittest.TestCase
    properties (Access = private)
        CurrentDirectory
    end

    methods (TestMethodSetup)

        function goToPrivateFolder(testCase)
            testCase.CurrentDirectory = pwd;
            test_dir = fileparts(mfilename('fullpath'));
            source_dir = fullfile(test_dir, '../../src');
            addpath(source_dir);
            cd(fullfile(source_dir, 'private'));
        end

    end

    methods (TestMethodTeardown)

        function restoreFolder(testCase)
            cd(testCase.CurrentDirectory);
        end

    end

    methods (Test)

        function testDefaultNJobs(testCase)
            solvers = {@fminsearch, @fminunc};
            feature = Feature('plain');
            options = struct();
            options = checkValidityProfileOptions(solvers, options);
            options = getDefaultProfileOptions(solvers, feature, options);

            if exist('parcluster', 'file') == 2
                if isempty(gcp('nocreate'))
                    myCluster = parcluster();
                else
                    myCluster = gcp('nocreate');
                end
                expected_n_jobs = 1;
                if myCluster.NumWorkers > 1
                    % At most this many: the process may be limited to fewer processors or to little
                    % memory (see TestDefaultWorkers).
                    expected_n_jobs = min(options.n_jobs, max(2, floor(myCluster.NumWorkers / 2)));
                    testCase.verifyGreaterThanOrEqual(options.n_jobs, 1);
                end
            else
                expected_n_jobs = 1;
            end

            testCase.verifyEqual(options.n_jobs, expected_n_jobs);
        end

        function testNJobsBelowOneIsAWarning(testCase)
            % As in Python: a value that is replaced is not progress information.
            for silent = [false, true]
                options = struct('n_jobs', 0, 'silent', silent);
                text = evalc('checked = checkValidityProfileOptions({}, options);');
                testCase.verifySubstring(text, '[WARNING] The option `n_jobs` is set to 1');
                testCase.verifyEqual(checked.n_jobs, 1);
            end
        end

        function testSilentSetsSolverVerboseToZero(testCase)
            % The warning said 1 for level 2, and the run then used 0.
            for level = [1, 2]
                options = struct('silent', true, 'solver_verbose', level);
                lastwarn('', '');
                checked = testCase.verifyWarning(@() checkValidityProfileOptions({}, options), ...
                    'MATLAB:checkValidityProfileOptions:solver_verboseSetToZero');
                testCase.verifyEqual(checked.solver_verbose, 0);
                testCase.verifySubstring(lastwarn, 'will be set to 0');
            end
            options = struct('silent', true, 'solver_verbose', 0);
            checked = testCase.verifyWarningFree(@() checkValidityProfileOptions({}, options));
            testCase.verifyEqual(checked.solver_verbose, 0);
        end

        function testConservativeDefaultNJobs(testCase)
            testCase.verifyEqual(getConservativeDefaultNJobs(1), 1);
            testCase.verifyEqual(getConservativeDefaultNJobs(2), 2);
            testCase.verifyEqual(getConservativeDefaultNJobs(3), 2);
            testCase.verifyEqual(getConservativeDefaultNJobs(8), 4);
        end

        function testNoisyFeatureStamp(testCase)
            solvers = {@fminsearch, @fminunc};

            feature = Feature('noisy');
            options = getDefaultProfileOptions(solvers, feature, struct('n_jobs', 1));
            testCase.verifyEqual(options.feature_stamp, 'noisy_0.001_mixed_gaussian');

            feature = Feature('noisy', struct('noise_mode', 'deterministic'));
            options = getDefaultProfileOptions(solvers, feature, struct('n_jobs', 1));
            testCase.verifyEqual(options.feature_stamp, 'noisy_0.001_mixed_deterministic_chebyshev');

            feature = Feature('noisy', struct('noise_mode', 'deterministic', 'noise_map', @(x) sum(x)));
            options = getDefaultProfileOptions(solvers, feature, struct('n_jobs', 1));
            testCase.verifyEqual(options.feature_stamp, 'noisy_0.001_mixed_deterministic');
        end

        function testErrors(testCase)

            solvers = {@fminsearch, @fminunc};
            options = struct();


            options.n_jobs = 1.1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:n_jobsNotValid");
            options = rmfield(options, 'n_jobs');


            options.seed = -1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:seedNotValid");
            options = rmfield(options, 'seed');


            options.benchmark_id = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:benchmark_idNotValid");
            options.benchmark_id = "";
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:benchmark_idNotValid");
            options.benchmark_id = '';
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:benchmark_idNotValid");
            options.benchmark_id = ["a", "b"];
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:benchmark_idNotValid");
            options.benchmark_id = "a_string";
            checked = checkValidityProfileOptions(solvers, options);
            testCase.verifyEqual(checked.benchmark_id, 'a_string');
            options = rmfield(options, 'benchmark_id');


            options.solver_names = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:solver_namesNotCellOfcharstr");
            options = rmfield(options, 'solver_names');
            options.solver_names = {'a', 'b', 'c'};
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:solver_namesAndsolversLengthNotSame");
            options = rmfield(options, 'solver_names');


            options.solver_isrand = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:solver_israndNotLogical");
            options = rmfield(options, 'solver_isrand');


            options.feature_stamp = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:feature_stampNotcharstr");
            options = rmfield(options, 'feature_stamp');


            options.feature_stamp = "";
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:feature_stampNotValid");
            options.feature_stamp = '';
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:feature_stampNotValid");
            for value = {["a", "b"], strings(0), ['ab'; 'cd']}
                options.feature_stamp = value{1};
                testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:feature_stampNotValid");
            end
            options.feature_stamp = 'abc$';
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:feature_stampNotValid");
            options = rmfield(options, 'feature_stamp');


            options.errorbar_type = 'other';
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:errorbar_typeNotValid");
            options = rmfield(options, 'errorbar_type');


            options.hist_aggregation = 'other';
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:hist_aggregationNotValid");
            options = rmfield(options, 'hist_aggregation');


            options.savepath = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:savepathNotValid");
            options.savepath = [string(pwd), string(pwd)];
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:savepathNotValid");
            options.savepath = string(pwd);
            checked = checkValidityProfileOptions(solvers, options);
            testCase.verifyEqual(checked.savepath, pwd);
            options = rmfield(options, 'savepath');


            options.max_tol_order = 20;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:max_tol_orderNotValid");
            options = rmfield(options, 'max_tol_order');


            options.max_eval_factor = 0;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:max_eval_factorNotValid");
            options = rmfield(options, 'max_eval_factor');


            options.merit_fun = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:merit_funNotValid");
            options = rmfield(options, 'merit_fun');


            options.project_x0 = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:project_x0NotValid");
            options = rmfield(options, 'project_x0');


            options.run_plain = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:run_plainNotValid");
            options = rmfield(options, 'run_plain');


            options.score_only = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:score_onlyNotValid");
            options = rmfield(options, 'score_only');


            options.draw_hist_plots = 'invalid_option';
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:draw_hist_plotsNotValid");
            options = rmfield(options, 'draw_hist_plots');


            options.summarize_performance_profiles = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:summarize_performance_profilesNotValid");
            options = rmfield(options, 'summarize_performance_profiles');


            options.summarize_data_profiles = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:summarize_data_profilesNotValid");
            options = rmfield(options, 'summarize_data_profiles');


            options.summarize_log_ratio_profiles = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:summarize_log_ratio_profilesNotValid");
            options = rmfield(options, 'summarize_log_ratio_profiles');


            options.summarize_output_based_profiles = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:summarize_output_based_profilesNotValid");
            options = rmfield(options, 'summarize_output_based_profiles');


            options.silent = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:silentNotValid");
            options = rmfield(options, 'silent');


            options.solver_verbose = 3;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:solver_verboseNotValid");
            options = rmfield(options, 'solver_verbose');


            options.semilogx = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:semilogxNotValid");
            options = rmfield(options, 'semilogx');


            options.normalized_scores = 2;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:normalized_scoresNotValid");
            options = rmfield(options, 'normalized_scores');


            options.score_weight_fun = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:score_weight_funNotValid");
            options = rmfield(options, 'score_weight_fun');


            options.score_fun = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:score_funNotValid");
            options = rmfield(options, 'score_fun');


            options.load = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:loadNotValid");
            options = rmfield(options, 'load');


            options.solvers_to_load = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:solvers_to_loadNoLoad");
            options.load = 'latest';
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:solvers_to_loadNotValid");
            options.solvers_to_load = [1 2];
            options.solver_names = {'a' 'b' 'c'};
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:solver_namesAndsolversLengthNotSame");
            options = rmfield(options, 'solvers_to_load');
            options = rmfield(options, 'load');
            options = rmfield(options, 'solver_names');


            options.line_colors = {'w'};
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:line_colorsCellNotValid");
            options.line_colors = [0 0 0 0; 0 0 0 0];
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:line_colorsMatrixNotValid");
            options.line_colors = 'w';
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:line_colorsNotValid");
            options = rmfield(options, 'line_colors');


            options.line_styles = {'--.p'};
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:line_stylesNotValid");
            options = rmfield(options, 'line_styles');


            options.line_widths = 0;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:line_widthsNotValid");
            options = rmfield(options, 'line_widths');


            options.bar_colors = {'w'};
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:bar_colorsCellNotValid");
            options.bar_colors = [0 0 0 0; 0 0 0 0];
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:bar_colorsMatrixNotValid");
            options.bar_colors = 'w';
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:bar_colorsNotValid");
            options = rmfield(options, 'bar_colors');


            options.xlabel_performance_profile = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:xlabel_performance_profileNotValid");
            options = rmfield(options, 'xlabel_performance_profile');
            options.ylabel_performance_profile = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:ylabel_performance_profileNotValid");
            options = rmfield(options, 'ylabel_performance_profile');
            options.xlabel_data_profile = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:xlabel_data_profileNotValid");
            options = rmfield(options, 'xlabel_data_profile');
            options.ylabel_data_profile = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:ylabel_data_profileNotValid");
            options = rmfield(options, 'ylabel_data_profile');
            options.xlabel_log_ratio_profile = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:xlabel_log_ratio_profileNotValid");
            options = rmfield(options, 'xlabel_log_ratio_profile');
            options.ylabel_log_ratio_profile = 1;
            testCase.verifyError(@() checkValidityProfileOptions(solvers, options), "MATLAB:checkValidityProfileOptions:ylabel_log_ratio_profileNotValid");
            options = rmfield(options, 'ylabel_log_ratio_profile');
        end

    end

end
