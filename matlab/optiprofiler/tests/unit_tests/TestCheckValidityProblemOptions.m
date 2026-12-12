classdef TestCheckValidityProblemOptions < matlab.unittest.TestCase
    methods (Test)
        function nameListsAreVectorsAndTheMessageSaysSo(testCase)
            % A 2-D list is refused, as a nested list is in Python. Rows and
            % columns of a cell or of a string array are lists of names.
            original_dir = pwd;
            testCase.addTeardown(@() cd(original_dir));
            cd(fullfile(fileparts(mfilename('fullpath')), '../../src/private'));
            rows = {{'custom'}, "custom", ["custom"; "custom"], {'custom'; "custom"}, strings(0), {}};
            for k = 1:numel(rows)
                options = checkValidityProblemOptions(struct('problem_names', {rows{k}}), struct());
                testCase.verifyTrue(iscellstr(options.problem_names));
            end
            for bad = {["Q1", "Q2"; "Q3", "Q4"], {'Q1', 'Q2'; 'Q3', 'Q4'}}
                for option = {'plibs', 'excludelist', 'problem_names'}
                    identifier = "MATLAB:checkValidityProblemOptions:" + option{1} + "NotCellOfcharstr";
                    if strcmp(option{1}, 'plibs'), identifier = "MATLAB:checkValidityProblemOptions:plibsNotValid"; end
                    problem_options = struct(option{1}, {bad{1}});
                    testCase.verifyError(@() checkValidityProblemOptions(problem_options, struct()), identifier);
                    try
                        checkValidityProblemOptions(problem_options, struct());
                    catch cause
                        testCase.verifySubstring(cause.message, 'or a string array');
                    end
                end
            end
        end

        function testInfinityBounds(testCase)

            mydir = fileparts(mfilename('fullpath'));
            original_dir = pwd;
            testCase.addTeardown(@() cd(original_dir));
            cd(fullfile(mydir, '../../src/private'));

            profile_options = struct();
            upper_fields = {'maxdim', 'maxb', 'maxlcon', 'maxnlcon', 'maxcon'};
            lower_fields = {'mindim', 'minb', 'minlcon', 'minnlcon', 'mincon'};

            for i = 1:numel(upper_fields)
                upper = struct(upper_fields{i}, Inf);
                checked = checkValidityProblemOptions(upper, profile_options);
                testCase.verifyEqual(checked.(upper_fields{i}), Inf);

                % A bound of another numeric class is accepted and kept as a double.
                single_upper = struct(upper_fields{i}, single(Inf));
                checked = checkValidityProblemOptions(single_upper, profile_options);
                testCase.verifyEqual(checked.(upper_fields{i}), Inf);

                negative_upper = struct(upper_fields{i}, -Inf);
                testCase.verifyError(@() checkValidityProblemOptions(negative_upper, profile_options), ...
                    ['MATLAB:checkValidityProblemOptions:' upper_fields{i} 'NotValid']);

                vector_upper = struct(upper_fields{i}, [Inf Inf]);
                testCase.verifyError(@() checkValidityProblemOptions(vector_upper, profile_options), ...
                    ['MATLAB:checkValidityProblemOptions:' upper_fields{i} 'NotValid']);

                nan_upper = struct(upper_fields{i}, NaN);
                testCase.verifyError(@() checkValidityProblemOptions(nan_upper, profile_options), ...
                    ['MATLAB:checkValidityProblemOptions:' upper_fields{i} 'NotValid']);
            end

            for i = 1:numel(lower_fields)
                lower = struct(lower_fields{i}, Inf);
                testCase.verifyError(@() checkValidityProblemOptions(lower, profile_options), ...
                    ['MATLAB:checkValidityProblemOptions:' lower_fields{i} 'NotValid']);
            end
        end

        function testErrors(testCase)

            mydir = fileparts(mfilename('fullpath'));
            original_dir = pwd;
            testCase.addTeardown(@() cd(original_dir));
            cd(fullfile(mydir, '../../src/private'));

            options = struct();
            profile_options = struct();

            options.plibs = 1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:plibsNotValid");
            if ~isunix || ismac
                options.plibs = {'matcutest'};
                testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:plibsNotValid");
                try
                    checkValidityProblemOptions(options, profile_options);
                catch err
                    testCase.verifySubstring(err.message, 'does not support MATLAB on');
                end
            end
            options = rmfield(options, 'plibs');


            options.ptype = 1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:ptypeNotcharstr");
            options.ptype = 'a';
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:ptypeNotubln");
            options = rmfield(options, 'ptype');


            options.mindim = 0;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:mindimNotValid");
            options = rmfield(options, 'mindim');
            options.maxdim = 0;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:maxdimNotValid");
            options.mindim = 2;
            options.maxdim = 1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:maxdimSmallerThanmindim");
            options = rmfield(options, 'mindim');
            options = rmfield(options, 'maxdim');


            options.minb = -1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:minbNotValid");
            options.minb = 2;
            options.maxb = -1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:maxbNotValid");
            options.maxb = 1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:maxbSmallerThanminb");
            options = rmfield(options, 'minb');
            options = rmfield(options, 'maxb');


            options.mincon = -1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:minconNotValid");
            options.mincon = 2;
            options.maxcon = -1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:maxconNotValid");
            options.maxcon = 1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:maxconSmallerThanmincon");
            options = rmfield(options, 'mincon');
            options = rmfield(options, 'maxcon');


            options.excludelist = 1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:excludelistNotCellOfcharstr");
            options = rmfield(options, 'excludelist');


            options.problem_names = 1;
            testCase.verifyError(@() checkValidityProblemOptions(options, profile_options), "MATLAB:checkValidityProblemOptions:problem_namesNotCellOfcharstr");
        end

        function testOptionalSolarPlibNameWhenLoading(testCase)

            mydir = fileparts(mfilename('fullpath'));
            original_dir = pwd;
            testCase.addTeardown(@() cd(original_dir));

            problem_libs_dir = fullfile(mydir, '../../problem_libs');
            solar_dir = fullfile(problem_libs_dir, 'solar');
            created_solar_dir = exist(solar_dir, 'dir') ~= 7;
            if created_solar_dir
                mkdir(solar_dir);
                testCase.addTeardown(@() rmdir(solar_dir));
            end

            cd(fullfile(mydir, '../../src/private'));

            options = struct('plibs', 'solar');
            % Loading an existing result only needs the registered library
            % identity; it must not require the optional implementation.
            profile_options = struct('load', 'saved-results');
            options = checkValidityProblemOptions(options, profile_options);

            testCase.verifyEqual(options.plibs, {'solar'});
        end

        function testUnknownLibraryLoadErrorIsStable(testCase)
            original_dir = pwd;
            testCase.addTeardown(@() cd(original_dir));
            mydir = fileparts(mfilename('fullpath'));
            cd(fullfile(mydir, '../../src/private'));

            options = struct('plibs', {{'not_registered'}});
            profile_options = struct('load', 'saved-results');
            did_throw = false;
            caught_identifier = '';
            caught_message = '';
            try
                checkValidityProblemOptions(options, profile_options);
            catch ME
                did_throw = true;
                caught_identifier = ME.identifier;
                caught_message = ME.message;
            end
            testCase.verifyTrue(did_throw, ...
                'An unknown library should be rejected.');
            testCase.verifyEqual(caught_identifier, ...
                'MATLAB:checkValidityProblemOptions:plibsNotValid');
            testCase.verifySubstring(caught_message, 'not registered');
            testCase.verifyFalse(contains( ...
                caught_message, 'legacyProblemLibraryRegistration'));
        end

    end

end
