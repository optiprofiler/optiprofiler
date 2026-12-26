"""The processors and the memory that this process may use, which can be much less than the machine has."""
import math
import os
from pathlib import Path

# Linux tells the limits of a process in files. Tests replace these paths.
_MEMORY_INFORMATION = Path('/proc/meminfo')
_CGROUP_MEMBERSHIP = Path('/proc/self/cgroup')
_CGROUP_ROOT = Path('/sys/fs/cgroup')


def _read(path):
    try:
        return path.read_text(encoding='ascii', errors='replace').strip()
    except OSError:
        return ''


def _numbers(text):
    """The entries 'name number' or 'name: number kB' of a text, as a dictionary."""
    values = {}
    for line in text.splitlines():
        words = line.replace(':', ' ').split()
        if len(words) > 1 and words[1].isdigit():
            values[words[0]] = int(words[1])
    return values


def _cgroup_folders(controller):
    """
    The folders with the limits of the control group of this process and of the groups above it.

    A batch system or a container sets its limits there: in one tree for all controllers
    (version 2), or in a tree for each controller (version 1). Yields ``(version, folder)``.
    """
    for line in _read(_CGROUP_MEMBERSHIP).splitlines():
        parts = line.split(':', 2)
        if len(parts) != 3:
            continue
        _, controllers, group = parts
        if controllers and controller not in controllers.split(','):
            continue
        roots = [_CGROUP_ROOT] if not controllers else [_CGROUP_ROOT / controller, _CGROUP_ROOT / controllers]
        names = [name for name in group.split('/') if name not in ('', '..')]
        for root in roots:
            # A container sees its own group at the root, whatever the name of the group is outside.
            for depth in range(len(names), -1, -1):
                yield 1 if controllers else 2, root.joinpath(*names[:depth])


def usable_processors():
    """The number of processors that this process may use, by its affinity and by the quota of its control group."""
    try:
        n_processors = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        # Windows and macOS have no such function. Python 3.13 added a portable one.
        n_processors = getattr(os, 'process_cpu_count', os.cpu_count)() or 1
    for version, folder in _cgroup_folders('cpu'):
        if version == 2:
            quota, _, period = _read(folder / 'cpu.max').partition(' ')
        else:
            quota, period = _read(folder / 'cpu.cfs_quota_us'), _read(folder / 'cpu.cfs_period_us')
        # Without a quota, the entry is "max" (version 2) or -1 (version 1).
        if quota.isdigit() and period.isdigit() and int(period) > 0:
            n_processors = min(n_processors, max(1, math.ceil(int(quota) / int(period))))
    return n_processors


def available_memory():
    """
    The memory in bytes that this process can still get without swapping, or None if the system does not tell.

    It is the available memory of the machine, or what the control group of the process may still
    take if that is less. Files that the system keeps in memory count as available.
    """
    available = _numbers(_read(_MEMORY_INFORMATION)).get('MemAvailable')
    if available is None:
        return None
    available *= 1024
    for version, folder in _cgroup_folders('memory'):
        if version == 2:
            limits, usage, cached = ('memory.max', 'memory.high'), 'memory.current', 'inactive_file'
        else:
            limits, usage, cached = ('memory.limit_in_bytes',), 'memory.usage_in_bytes', 'total_inactive_file'
        limits = [int(limit) for limit in (_read(folder / name) for name in limits) if limit.isdigit()]
        used = _read(folder / usage)
        if limits and used.isdigit():
            used = int(used) - _numbers(_read(folder / 'memory.stat')).get(cached, 0)
            available = min(available, max(0, min(limits) - used))
    return available
