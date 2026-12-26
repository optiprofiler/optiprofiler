function testOptiProfiler()
%TESTOPTIPROFILER Do some tests to check if OptiProfiler is installed correctly.

    % The state of the warnings of the caller comes back however the test ends.
    warning_state = warning('off', 'all');
    restore_warnings = onCleanup(@() warning(warning_state));

    fprintf("\nRunning tests for OptiProfiler...\n\n");

    % Test if problem from S2MPJ is callable.
    try
        p = s2mpj_load('BEALE');
        assert(isequal(p.x0, [1; 1]));
        assert(isequal(p.name, 'BEALE'));
        assert(isnumeric(p.fun(p.x0)) && isreal(p.fun(p.x0)) && isscalar(p.fun(p.x0)));
        fprintf("OptiProfiler successfully loaded problem 'BEALE'.\n\n");
    catch
        error("OptiProfiler FAILED a test: Unable to load problem 'BEALE'.");
    end

    % Test if function `benchmark` is callable.
    % The results go to a new temporary folder, the only one that is deleted afterwards. The default
    % folder, `out` in the current one, is where the experiments of the user are.
    path_test = tempname;
    mkdir(path_test);
    remove_results = onCleanup(@() removeFolder(path_test));
    try
        options.problem = s2mpj_load('BEALE');
        options.savepath = path_test;
        evalc("benchmark({@fminsearch_test1, @fminsearch_test2}, options)");
        fprintf("OptiProfiler successfully ran function 'benchmark'.\n\n");
    catch
        error("OptiProfiler FAILED a test: Unable to call function 'benchmark'.");
    end

    % Failed checks throw above, so reaching here means both checks passed.
    fprintf("OptiProfiler passed all tests.\n\n");
    fprintf("You may now try 'help optiprofiler' for information on the usage of the package.\n\n");
end

function removeFolder(folder)
    % Remove the folder of the test and what the test wrote there.

    if exist(folder, 'dir')
        [~, ~] = rmdir(folder, 's');
    end
end

function x = fminsearch_test1(fun, x0)

    options = optimset('MaxFunEvals', 200);
    x = fminsearch(fun, x0, options);
end

function x = fminsearch_test2(fun, x0)

    options = optimset('MaxFunEvals', 500);
    x = fminsearch(fun, x0, options);
end