classdef TestDefaultWorkers < matlab.unittest.TestCase
%TESTDEFAULTWORKERS The default number of workers follows the processors and the memory that the process may use.
%   Mirrors Python's test_default_workers.py.
    properties
        OldFolder
        Root
    end
    methods (TestMethodSetup)
        function goToPrivateFolder(testCase)
            testCase.OldFolder = pwd;
            source = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source);
            testCase.Root = tempname;
            mkdir(testCase.Root);
            cd(fullfile(source, 'private'));
            testCase.write('proc/meminfo', sprintf('MemTotal:       263000000 kB\nMemFree:         1000000 kB\nMemAvailable:   250000000 kB\n'));
        end
    end
    methods (TestMethodTeardown)
        function restore(testCase)
            cd(testCase.OldFolder);
            rmdir(testCase.Root, 's');
        end
    end
    methods
        function write(testCase, name, text)
            file = fullfile(testCase.Root, name);
            if ~isfolder(fileparts(file)), mkdir(fileparts(file)); end
            fid = fopen(file, 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', text);
        end
        function [n_processors, memory] = resources(testCase)
            [n_processors, memory] = usableResources(testCase.Root);
        end
    end
    methods (Test)
        function theNumberFollowsTheResources(testCase)
            testCase.verifyEqual(getConservativeDefaultNJobs(60), 30);
            [n_jobs, reason] = getConservativeDefaultNJobs(60, Inf, 256e9);
            testCase.verifyEqual(n_jobs, 30);
            testCase.verifyEmpty(reason);
            [n_jobs, reason] = getConservativeDefaultNJobs(60, 8, Inf);
            testCase.verifyEqual(n_jobs, 4);
            testCase.verifyEqual(reason, 'this process may use 8 processors');
            [n_jobs, reason] = getConservativeDefaultNJobs(60, 8, 7.5e9);
            testCase.verifyEqual(n_jobs, 3);
            testCase.verifyEqual(reason, 'this process may use 8 processors and 7.5 GB of memory are available');
            testCase.verifyEqual(getConservativeDefaultNJobs(60, 1, Inf), 1);
            testCase.verifyEqual(getConservativeDefaultNJobs(60, Inf, 1e9), 1);
        end
        function theWholeMachine(testCase)
            [n_processors, memory] = testCase.resources();
            testCase.verifyEqual([n_processors, memory], [Inf, 1024 * 250000000]);
        end
        function aQuotaOfProcessors(testCase)
            % In a container, a job, or a group above the one of the process.
            for case_ = {'0::/', ''; '0::/batch/job_7', 'batch/job_7/'; '0::/batch/job_7/step', 'batch/'}'
                testCase.write('proc/self/cgroup', sprintf('%s\n', case_{1}));
                file = ['sys/fs/cgroup/', case_{2}, 'cpu.max'];
                testCase.write(file, sprintf('max 100000\n'));
                testCase.verifyEqual(testCase.resources(), Inf);
                testCase.write(file, sprintf('750000 100000\n'));
                testCase.verifyEqual(testCase.resources(), 8);
                delete(fullfile(testCase.Root, file));
            end
        end
        function theFirstVersion(testCase)
            testCase.write('proc/self/cgroup', sprintf('4:memory:/docker/abc\n3:cpu,cpuacct:/docker/abc\n'));
            testCase.write('sys/fs/cgroup/cpu/cpu.cfs_quota_us', sprintf('-1\n'));
            testCase.write('sys/fs/cgroup/cpu/cpu.cfs_period_us', sprintf('100000\n'));
            testCase.verifyEqual(testCase.resources(), Inf);
            testCase.write('sys/fs/cgroup/cpu/cpu.cfs_quota_us', sprintf('400000\n'));
            testCase.write('sys/fs/cgroup/memory/memory.limit_in_bytes', sprintf('900000000\n'));
            testCase.write('sys/fs/cgroup/memory/memory.usage_in_bytes', sprintf('100000000\n'));
            [n_processors, memory] = testCase.resources();
            testCase.verifyEqual([n_processors, memory], [4, 8e8]);
        end
        function theMemoryOfAControlGroup(testCase)
            testCase.write('proc/self/cgroup', sprintf('0::/batch/job_7\n'));
            group = 'sys/fs/cgroup/batch/job_7/';
            testCase.write([group, 'memory.max'], sprintf('max\n'));
            testCase.write([group, 'memory.current'], sprintf('3000000000\n'));
            [~, memory] = testCase.resources();
            testCase.verifyEqual(memory, 1024 * 250000000);
            % Files that the system keeps in memory can be given up. The softer of the two limits counts as well.
            testCase.write([group, 'memory.stat'], sprintf('anon 1000000000\ninactive_file 1500000000\n'));
            testCase.write([group, 'memory.max'], sprintf('9000000000\n'));
            [~, memory] = testCase.resources();
            testCase.verifyEqual(memory, 7.5e9);
            testCase.write([group, 'memory.high'], sprintf('4500000000\n'));
            [~, memory] = testCase.resources();
            testCase.verifyEqual(memory, 3e9);
        end
        function otherSystemsTellNothing(testCase)
            delete(fullfile(testCase.Root, 'proc', 'meminfo'));
            [n_processors, memory] = testCase.resources();
            testCase.verifyEqual([n_processors, memory], [Inf, Inf]);
        end
    end
end
