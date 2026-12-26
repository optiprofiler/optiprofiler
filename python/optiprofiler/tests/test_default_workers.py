"""The default number of workers follows the processors and the memory that the process may use."""
import os

import pytest

from optiprofiler import _resources, benchmark, profile_utils, profiles
from optiprofiler.profile_utils import _get_conservative_default_n_jobs, default_n_jobs


@pytest.fixture
def machine(tmp_path, monkeypatch):
    """A machine of 128 processors and 256 GB. Returns a function that writes the files of a control group."""
    def write(name, text):
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)

    monkeypatch.setattr(_resources, '_MEMORY_INFORMATION', tmp_path / 'meminfo')
    monkeypatch.setattr(_resources, '_CGROUP_MEMBERSHIP', tmp_path / 'membership')
    monkeypatch.setattr(_resources, '_CGROUP_ROOT', tmp_path / 'cgroup')
    monkeypatch.setattr(os, 'cpu_count', lambda: 128)
    monkeypatch.setattr(os, 'sched_getaffinity', lambda pid: set(range(128)), raising=False)
    write('meminfo', 'MemTotal:       263000000 kB\nMemFree:         1000000 kB\nMemAvailable:   250000000 kB\n')
    return write


def test_half_of_the_machine(machine):
    assert default_n_jobs() == (64, None)


def test_the_default_follows_the_affinity(machine, monkeypatch):
    for available, expected in ((1, 1), (2, 2), (4, 2), (16, 8)):
        monkeypatch.setattr(os, 'sched_getaffinity', lambda pid, n=available: set(range(n)))
        assert default_n_jobs() == (expected, f'this process may use {available} of the 128 processors')


def test_the_default_without_an_affinity(machine, monkeypatch):
    monkeypatch.delattr(os, 'sched_getaffinity')
    monkeypatch.delattr(os, 'process_cpu_count', raising=False)
    for available, expected in ((None, 1), (1, 1), (3, 2), (128, 64)):
        monkeypatch.setattr(os, 'cpu_count', lambda n=available: n)
        assert _get_conservative_default_n_jobs() == expected


@pytest.mark.parametrize('membership, folder', [('0::/', ''), ('0::/batch/job_7', 'batch/job_7/'), ('0::/batch/job_7/step', 'batch/')])
def test_a_quota_of_processors(machine, membership, folder):
    # In a container, a job, or a group above the one of the process.
    machine('membership', membership + '\n')
    machine(f'cgroup/{folder}cpu.max', 'max 100000\n')
    assert default_n_jobs() == (64, None)
    machine(f'cgroup/{folder}cpu.max', '750000 100000\n')
    assert default_n_jobs() == (4, 'this process may use 8 of the 128 processors')


def test_a_quota_of_the_first_version(machine):
    machine('membership', '4:memory:/docker/abc\n3:cpu,cpuacct:/docker/abc\n')
    machine('cgroup/cpu/cpu.cfs_quota_us', '-1\n')
    machine('cgroup/cpu/cpu.cfs_period_us', '100000\n')
    assert default_n_jobs() == (64, None)
    machine('cgroup/cpu/cpu.cfs_quota_us', '400000\n')
    machine('cgroup/memory/memory.limit_in_bytes', '900000000\n')
    machine('cgroup/memory/memory.usage_in_bytes', '100000000\n')
    assert default_n_jobs() == (1, 'this process may use 4 of the 128 processors and 0.8 GB of memory are available')


def test_the_memory_of_the_machine(machine):
    machine('meminfo', 'MemTotal:       263000000 kB\nMemAvailable:     3100000 kB\n')
    assert default_n_jobs() == (6, '3.2 GB of memory are available')
    machine('meminfo', 'MemTotal:       263000000 kB\nMemAvailable:      100000 kB\n')
    assert default_n_jobs()[0] == 1


def test_the_memory_of_a_control_group(machine):
    machine('membership', '0::/batch/job_7\n')
    machine('cgroup/batch/job_7/memory.max', 'max\n')
    machine('cgroup/batch/job_7/memory.current', '3000000000\n')
    assert default_n_jobs() == (64, None)
    # Files that the system keeps in memory can be given up. The softer of the two limits counts as well.
    machine('cgroup/batch/job_7/memory.stat', 'anon 1000000000\ninactive_file 1500000000\n')
    machine('cgroup/batch/job_7/memory.max', '9000000000\n')
    assert default_n_jobs() == (15, '7.5 GB of memory are available')
    machine('cgroup/batch/job_7/memory.high', '4500000000\n')
    assert default_n_jobs() == (6, '3.0 GB of memory are available')


def test_other_systems_tell_no_memory(machine, monkeypatch, tmp_path):
    (tmp_path / 'meminfo').unlink()
    assert _resources.available_memory() is None and default_n_jobs() == (64, None)


def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2


def stay(fun, x0):
    fun(x0)
    return x0


def test_the_log_says_when_the_default_is_smaller(monkeypatch, capsys, tmp_path):
    monkeypatch.setattr(profile_utils, 'usable_processors', lambda: 2)
    monkeypatch.setattr(profile_utils, 'available_memory', lambda: 0.6e9)
    monkeypatch.setattr(os, 'cpu_count', lambda: 128)
    options = dict(plibs=['custom'], max_eval_factor=2, max_tol_order=1, draw_hist_plots='none', savepath=str(tmp_path))
    benchmark([half, stay], **options)
    text = ' '.join(capsys.readouterr().out.replace('[INFO   ]', '').split())
    assert 'We set n_jobs to 1, because this process may use 2 of the 128 processors and 0.6 GB of memory are available.' in text
    for more in (dict(n_jobs=1), dict(silent=True)):
        benchmark([half, stay], **more, **options)
        assert 'We set n_jobs' not in capsys.readouterr().out


@pytest.mark.parametrize('platform, expected', [('win32', 61), ('linux', 64)])
def test_windows_starts_at_most_61_workers(monkeypatch, platform, expected):
    started = []

    class Refuse(Exception):
        pass

    class Context:
        def Pool(self, n_workers, **options):
            started.append(n_workers)
            raise Refuse

    monkeypatch.setattr(profiles, 'worker_context', Context)
    monkeypatch.setattr(profiles.sys, 'platform', platform)
    with pytest.raises(Refuse):
        profiles._solve_in_pool(64, None, (), [])
    assert started == [expected]
