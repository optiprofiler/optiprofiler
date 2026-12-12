"""Problem-library discovery and loading for OptiProfiler.

Problem libraries expose a small, versioned contract. Bundled and legacy
path-based libraries are adapted from their ``<name>_tools.py`` modules, while
separately installed libraries are discovered through Python entry points.
Discovery is intentionally separate from loading so that listing or validating
libraries does not import optional dependencies such as PyCUTEst.
"""

from dataclasses import dataclass
from collections.abc import Mapping as MappingABC
from collections.abc import Sequence as SequenceABC
import hashlib
import importlib.util
import json
import os
import sys
from threading import RLock
from importlib import metadata
from pathlib import Path
import pickle
import re
from typing import Any, Callable, Mapping, Optional, Sequence, Tuple


_TOOLS_IMPORT_LOCK = RLock()

PROBLEM_LIBRARY_API_VERSION = 1
PROBLEM_LIBRARY_ENTRY_POINT_GROUP = 'optiprofiler.problem_libraries'

_BUILTIN_SOURCE = 'builtin'
_CUSTOM_SOURCE = 'custom'
_ENTRY_POINT_SOURCE = 'entry_point'
_PROBLEM_LIBRARY_NAME_PATTERN = re.compile(r'^[A-Za-z_][A-Za-z0-9_]*$')
_COMMIT_PATTERN = re.compile(r'[0-9a-f]{40}')

# The trees shipped in problem_libs: the locked bundled default and the
# example. Any other tree there (e.g. a V1 pycutest or solar checkout left in
# a source tree) is not a provider; tools/check_release.py rejects it too.
_BUNDLED_PROBLEM_LIBRARIES = ('custom', 's2mpj')


@dataclass(frozen=True)
class ProblemLibraryPlugin:
    """Versioned interface implemented by a problem-library adapter.

    Parameters
    ----------
    name : str
        Public name used in the ``plibs`` benchmark option.
    api_version : int
        Major version of the OptiProfiler problem-library protocol.
    select : callable
        ``select(problem_options, library_options)`` returns the names of
        problems matching the common and library-specific options.
    load : callable
        ``load(problem_name, library_options)`` returns an OptiProfiler
        ``Problem`` instance.
    collect_info : callable, optional
        Library-specific metadata collection helper.
    check_available : callable, optional
        Zero-argument check that returns normally when the library can be used
        and raises an informative exception otherwise. ``benchmark`` calls it
        once before selecting problems.
    get_default_options : callable, optional
        Zero-argument callable returning the library-owned raw default option
        mapping. It may read package data or environment-level defaults. The
        core overlays higher-priority process and per-run values before calling
        ``validate_options`` once, so lower-priority invalid values may be
        replaced explicitly by a benchmark run.
    validate_options : callable, optional
        Callable accepting the merged library option mapping and returning a
        validated, normalized mapping. A library with nonempty options must
        provide this callable.

    Notes
    -----
    The entry-point factory may be called independently in the main process
    and in worker processes. Consequently, ``select`` and ``load`` must not
    rely on mutable state shared through one plugin instance. OptiProfiler
    resolves library options in the main process and passes isolated copies of
    the same pickleable effective mapping to the selector and each loader.
    Callbacks should treat the mapping as read-only.
    """

    name: str
    api_version: int
    select: Callable[[Mapping[str, Any], Mapping[str, Any]], Sequence[str]]
    load: Callable[[str, Mapping[str, Any]], Any]
    collect_info: Optional[Callable[..., Any]] = None
    check_available: Optional[Callable[[], None]] = None
    get_default_options: Optional[Callable[[], Mapping[str, Any]]] = None
    validate_options: Optional[
        Callable[[Mapping[str, Any]], Mapping[str, Any]]
    ] = None


@dataclass(frozen=True)
class ProblemLibraryRef:
    """Serializable identity of a resolved problem library.

    ``shadows`` lists the providers of the same name that an explicit local
    library replaces for this run: ``'bundled'`` and/or the distribution names
    of installed entry points. It is empty for every other source.
    """

    name: str
    source: str
    locator: str
    distribution: Optional[str] = None
    shadows: Tuple[str, ...] = ()

    @property
    def is_builtin(self):
        """Whether this reference points to a bundled library."""
        return self.source == _BUILTIN_SOURCE


def _problem_libs_dir():
    return Path(__file__).parent.resolve() / 'problem_libs'


def _is_valid_problem_library_name(name):
    return isinstance(name, str) and bool(_PROBLEM_LIBRARY_NAME_PATTERN.fullmatch(name))


def _validate_problem_library_name(name):
    """Reject names that are unsafe or ambiguous in paths and entry points."""
    if not _is_valid_problem_library_name(name):
        raise ValueError(
            'A problem-library name must be an ASCII Python identifier: it must '
            'start with a letter or underscore and contain only letters, digits, '
            'and underscores.'
        )
    return name


def _normalize_custom_problem_libs_path(custom_libs_path):
    """Return a validated absolute path for local problem libraries."""
    custom_libs_path = Path(custom_libs_path).expanduser().resolve()
    if not custom_libs_path.exists():
        raise ValueError(
            f'Custom problem-library path does not exist: {custom_libs_path}'
        )
    if not custom_libs_path.is_dir():
        raise ValueError(
            f'Custom problem-library path must be a directory: {custom_libs_path}'
        )
    return custom_libs_path


def _custom_problem_library_names(custom_libs_path):
    """Return strict custom-library names available under a path."""
    custom_libs_path = _normalize_custom_problem_libs_path(custom_libs_path)
    if (custom_libs_path / f'{custom_libs_path.name}_tools.py').is_file():
        return [custom_libs_path.name]

    names = []
    for path in custom_libs_path.iterdir():
        if path.is_dir() and not path.name.startswith('.') and path.name != '__pycache__':
            if (path / f'{path.name}_tools.py').is_file():
                names.append(path.name)
    return sorted(names)


def _custom_problem_library_dir(custom_libs_path, name):
    """Return the unambiguous custom directory for ``name``, if present."""
    custom_libs_path = _normalize_custom_problem_libs_path(custom_libs_path)
    candidates = []
    if custom_libs_path.name == name and custom_libs_path.is_dir():
        candidates.append(custom_libs_path)
    parent_candidate = custom_libs_path / name
    if parent_candidate.is_dir():
        candidates.append(parent_candidate)

    resolved = []
    for candidate in candidates:
        candidate = candidate.resolve()
        if candidate not in resolved:
            resolved.append(candidate)
    if len(resolved) > 1:
        raise ValueError(
            f'The custom problem-library path is ambiguous for "{name}". It can '
            f'point to either the parent directory containing "{name}" or the '
            f'"{name}" directory itself, but not both.'
        )
    return resolved[0] if resolved else None


def _builtin_tools_file(name):
    """Return the tools file of a shipped bundled library, or None."""
    if name not in _BUNDLED_PROBLEM_LIBRARIES:
        return None
    tools_file = _problem_libs_dir() / name / f'{name}_tools.py'
    return tools_file if tools_file.is_file() else None


def _builtin_problem_library_names():
    return sorted(name for name in _BUNDLED_PROBLEM_LIBRARIES
                  if _builtin_tools_file(name) is not None)


def _problem_library_entry_points():
    """Return entry points for all installed OptiProfiler problem libraries.

    Before Python 3.10, ``importlib.metadata`` repeats a distribution for each
    copy of its metadata on ``sys.path``, such as an ``.egg-info`` that a build
    left in the current directory. These copies are one provider, so identical
    entry points are listed once. Those versions do not tell which distribution
    an entry point came from; where that is known, the same value from two
    distributions remains two providers.
    """
    entry_points = metadata.entry_points()
    if hasattr(entry_points, 'select'):
        entry_points = entry_points.select(group=PROBLEM_LIBRARY_ENTRY_POINT_GROUP)
    else:
        entry_points = entry_points.get(PROBLEM_LIBRARY_ENTRY_POINT_GROUP, ())
    unique = {}
    for entry_point in entry_points:
        key = (entry_point.name, entry_point.value, _entry_point_distribution(entry_point))
        unique.setdefault(key, entry_point)
    return list(unique.values())


def _bundled_revision(name):
    """Return the commit that the package records for a bundled library, or None.

    The record can be absent from a source tree or damaged in an installation;
    neither may stop a report.
    """
    try:
        record = json.loads((_problem_libs_dir() / 'bundled_revisions.json').read_text(encoding='utf-8'))
    except (OSError, ValueError, RecursionError):
        return None
    libraries = record.get('libraries') if isinstance(record, dict) else None
    for entry in libraries if isinstance(libraries, list) else ():
        if isinstance(entry, dict) and entry.get('name') == name:
            commit = entry.get('commit')
            return commit if isinstance(commit, str) and _COMMIT_PATTERN.fullmatch(commit) else None
    return None


def distribution_provenance(reference):
    """Return ``(version, revision)`` of the distribution behind a library.

    ``version`` is the installed distribution version; for a bundled library
    it is the version of the imported OptiProfiler package that ships it, not
    whichever ``optiprofiler`` metadata comes first on ``sys.path``.
    ``revision`` is a VCS commit of the library: the one recorded by pip
    (PEP 610 ``direct_url.json``) for an installed plugin distribution, or
    the one in ``problem_libs/bundled_revisions.json`` for a bundled library.
    That record names the reviewed snapshot; it is not a check of the files.
    Unknown values are ``None``.
    """
    if reference.source == _BUILTIN_SOURCE:
        return (getattr(sys.modules.get(__package__), '__version__', None),
                _bundled_revision(reference.name))
    if not reference.distribution:
        return None, None
    try:
        distribution = metadata.distribution(reference.distribution)
    except metadata.PackageNotFoundError:
        return None, None
    version = distribution.version
    revision = None
    if reference.source == _ENTRY_POINT_SOURCE:
        try:
            direct_url = json.loads(distribution.read_text('direct_url.json') or 'null')
        except ValueError:
            direct_url = None
        vcs_info = direct_url.get('vcs_info') if isinstance(direct_url, dict) else None
        if isinstance(vcs_info, dict) and isinstance(vcs_info.get('commit_id'), str):
            revision = vcs_info['commit_id']
    return version, revision


def _entry_point_distribution(entry_point):
    """Return the name of an entry point's distribution, or None if it has none.

    The listing asks this of every provider, so damaged metadata of one must
    not stop the others. ``distribution.name`` reads the same header, but it
    warns from Python 3.12 and raises from 3.15 where the header is missing.
    """
    distribution = getattr(entry_point, 'dist', None)
    if distribution is None:
        return None
    try:
        headers = getattr(distribution, 'metadata', None)
        name = distribution.name if headers is None else headers.get('Name')
    except (AttributeError, KeyError, OSError, TypeError):
        return None
    return str(name) if name else None


def list_problem_libraries(custom_problem_libs_path=None):
    """List discoverable libraries without importing optional dependencies.

    Parameters
    ----------
    custom_problem_libs_path : str or pathlib.Path, optional
        Parent directory containing local libraries, or one local library
        directory. Local adapters use the strict ``<name>_tools.py`` layout.

    Returns
    -------
    list of str
        Sorted public library names visible to OptiProfiler.

    Notes
    -----
    Discovery reads package metadata and filenames only. A listed library may
    still be unusable when selected if an optional runtime is missing. Provider
    conflicts are checked by ``benchmark`` when a name is resolved.
    """
    if custom_problem_libs_path is not None and not isinstance(custom_problem_libs_path, (str, os.PathLike)):
        raise TypeError('custom_problem_libs_path must be a string or a path, not '
                        f'{type(custom_problem_libs_path).__name__}.')
    names = {
        name for name in _builtin_problem_library_names()
        if _is_valid_problem_library_name(name)
    }
    names.update(
        entry_point.name for entry_point in _problem_library_entry_points()
        if _is_valid_problem_library_name(entry_point.name)
    )
    if custom_problem_libs_path is not None:
        names.update(
            name for name in _custom_problem_library_names(custom_problem_libs_path)
            if _is_valid_problem_library_name(name)
        )
    return sorted(names)


def _normalize_selected_problem_names(problem_names, library_name):
    """Validate and normalize a library selector's ordered result."""
    if isinstance(problem_names, (str, bytes)) or not isinstance(
        problem_names, SequenceABC
    ):
        raise TypeError(
            f'Problem library "{library_name}" select(options) must return an '
            'ordered sequence of problem-name strings, not a single string.'
        )
    problem_names = list(problem_names)
    if any(not isinstance(name, str) for name in problem_names):
        raise TypeError(
            f'Problem library "{library_name}" select(options) returned a '
            'non-string problem name.'
        )
    return problem_names


def _normalize_problem_library_options(options, library_name, source):
    """Materialize and validate one problem library's option mapping."""
    if not isinstance(options, MappingABC):
        raise TypeError(
            f'Problem library "{library_name}" {source} must be a mapping.'
        )
    options = dict(options)
    if any(not isinstance(key, str) for key in options):
        raise TypeError(
            f'Problem library "{library_name}" {source} must use string keys.'
        )
    return options


def _copy_problem_library_options(options):
    """Return an isolated, type-preserving copy of resolved options.

    Resolved options are required to be pickleable. A pickle round trip makes
    sequential callbacks observe the same process-isolation semantics as
    callbacks executed by spawned workers, including for nested mutable values.
    """
    return pickle.loads(pickle.dumps(options))


def _resolve_problem_library_options(plugin, overrides=None):
    """Resolve one plugin's defaults and per-run overrides deterministically."""
    if plugin.get_default_options is None:
        defaults = {}
    else:
        defaults = _normalize_problem_library_options(
            plugin.get_default_options(),
            plugin.name,
            'get_default_options() result',
        )

    if overrides is None:
        overrides = {}
    overrides = _normalize_problem_library_options(
        overrides,
        plugin.name,
        'option overrides',
    )
    try:
        # Defaults and user overrides may contain nested mutable values. Make
        # independent copies before merging so a validator cannot mutate the
        # caller's original ``plib_options`` or package-owned defaults.
        defaults = _copy_problem_library_options(defaults)
        overrides = _copy_problem_library_options(overrides)
    except Exception as exc:
        raise TypeError(
            f'Problem library "{plugin.name}" options must be pickleable so that '
            'they can be stored and passed to worker processes.'
        ) from exc
    merged = defaults.copy()
    merged.update(overrides)

    if plugin.validate_options is None:
        if merged:
            raise ValueError(
                f'Problem library "{plugin.name}" does not declare configurable '
                'options, but nonempty options were provided or returned as defaults.'
            )
        normalized = {}
    else:
        normalized = _normalize_problem_library_options(
            plugin.validate_options(_copy_problem_library_options(merged)),
            plugin.name,
            'validate_options() result',
        )

    try:
        pickle.dumps(normalized)
    except Exception as exc:
        raise TypeError(
            f'Problem library "{plugin.name}" options must be pickleable so that '
            'they can be stored and passed to worker processes.'
        ) from exc
    return normalized


def resolve_problem_library(name, custom_problem_libs_path=None):
    """Resolve a library name to a serializable reference without importing it.

    An explicitly supplied local library takes precedence; the reference then
    names the providers it replaces in ``shadows``. Otherwise, a name must have
    exactly one provider: either a bundled adapter or one installed entry
    point. Ambiguous installed providers are rejected rather than chosen
    according to environment-dependent entry-point ordering.
    """
    name = _validate_problem_library_name(name)

    builtin_tools_file = _builtin_tools_file(name)
    entry_points = [
        entry_point for entry_point in _problem_library_entry_points()
        if entry_point.name == name
    ]

    if custom_problem_libs_path is not None:
        custom_dir = _custom_problem_library_dir(custom_problem_libs_path, name)
        if custom_dir is not None:
            tools_file = custom_dir / f'{name}_tools.py'
            if not tools_file.is_file():
                raise ValueError(
                    f'The custom problem library "{name}" at {custom_dir} must '
                    f'contain "{name}_tools.py".'
                )
            shadows = (('bundled',) if builtin_tools_file is not None else ()) + tuple(sorted({
                _entry_point_distribution(entry_point) or entry_point.value
                for entry_point in entry_points
            }))
            return ProblemLibraryRef(name, _CUSTOM_SOURCE, str(tools_file.resolve()), shadows=shadows)

    if builtin_tools_file is not None and entry_points:
        distributions = sorted({
            _entry_point_distribution(entry_point) or entry_point.value
            for entry_point in entry_points
        })
        raise ValueError(
            f'Problem library "{name}" is ambiguous because it is both bundled '
            f'and installed through {distributions}. Remove the duplicate provider.'
        )
    if len(entry_points) > 1:
        distributions = sorted({
            _entry_point_distribution(entry_point) or entry_point.value
            for entry_point in entry_points
        })
        raise ValueError(
            f'Problem library "{name}" is provided by multiple installed '
            f'distributions: {distributions}. Keep exactly one provider.'
        )
    if builtin_tools_file is not None:
        return ProblemLibraryRef(
            name,
            _BUILTIN_SOURCE,
            str(builtin_tools_file.resolve()),
            distribution='optiprofiler',
        )
    if entry_points:
        entry_point = entry_points[0]
        return ProblemLibraryRef(
            name,
            _ENTRY_POINT_SOURCE,
            entry_point.value,
            distribution=_entry_point_distribution(entry_point),
        )

    available = list_problem_libraries(custom_problem_libs_path)
    raise ValueError(
        f'Problem library "{name}" is not available. Available libraries: {available}.'
    )


def _validate_plugin(plugin, expected_name):
    if not isinstance(plugin, ProblemLibraryPlugin):
        raise TypeError(
            f'Problem library "{expected_name}" must return a '
            'ProblemLibraryPlugin from its entry-point factory.'
        )
    if plugin.name != expected_name:
        raise ValueError(
            f'Problem-library entry point "{expected_name}" returned a plugin '
            f'named "{plugin.name}".'
        )
    if type(plugin.api_version) is not int or plugin.api_version != PROBLEM_LIBRARY_API_VERSION:
        raise ValueError(
            f'Problem library "{expected_name}" uses API version '
            f'{plugin.api_version}; OptiProfiler requires '
            f'{PROBLEM_LIBRARY_API_VERSION}.'
        )
    if not callable(plugin.select) or not callable(plugin.load):
        raise TypeError(
            f'Problem library "{expected_name}" must provide callable select '
            'and load functions.'
        )
    if plugin.collect_info is not None and not callable(plugin.collect_info):
        raise TypeError(
            f'Problem library "{expected_name}" has a non-callable collect_info.'
        )
    if plugin.check_available is not None and not callable(plugin.check_available):
        raise TypeError(
            f'Problem library "{expected_name}" has a non-callable check_available.'
        )
    if plugin.get_default_options is not None and not callable(plugin.get_default_options):
        raise TypeError(
            f'Problem library "{expected_name}" has a non-callable get_default_options.'
        )
    if plugin.validate_options is not None and not callable(plugin.validate_options):
        raise TypeError(
            f'Problem library "{expected_name}" has a non-callable validate_options.'
        )
    if (plugin.get_default_options is None) != (plugin.validate_options is None):
        raise TypeError(
            f'Problem library "{expected_name}" must provide both '
            'get_default_options and validate_options, or neither.'
        )
    return plugin


def _package_spec_matches_directory(spec, directory):
    """Whether a package specification identifies just this provider tree."""
    if spec is None or spec.submodule_search_locations is None:
        return False
    locations = [Path(location).resolve() for location in spec.submodule_search_locations]
    if locations != [directory]:
        return False
    init_path = directory / '__init__.py'
    if init_path.is_file():
        return spec.origin is not None and Path(spec.origin).resolve() == init_path.resolve()
    return spec.origin is None


def _package_matches_directory(package, directory, package_name):
    """Check live package paths as well as the original import specification."""
    if getattr(package, '__name__', None) != package_name:
        return False
    if not _package_spec_matches_directory(getattr(package, '__spec__', None), directory):
        return False
    locations = [Path(location).resolve() for location in getattr(package, '__path__', ())]
    return locations == [directory]


def _tools_module_matches_path(module, module_path):
    filename = getattr(module, '__file__', None)
    return filename is not None and Path(filename).resolve() == module_path


def _canonical_provider_package_matches(reference, module_path):
    """Reuse a public import identity only when it belongs to this exact tree.

    Looking up the top-level specification does not execute another provider's
    package. In particular, an already imported same-name package takes
    precedence over a newly changed ``sys.path`` and must never be replaced.
    """
    package_name = reference.name
    if package_name in sys.modules:
        if not _package_matches_directory(sys.modules[package_name], module_path.parent, package_name):
            return False
    else:
        spec = importlib.machinery.PathFinder.find_spec(package_name)
        if not _package_spec_matches_directory(spec, module_path.parent):
            return False
    module_name = f'{package_name}.{module_path.stem}'
    return module_name not in sys.modules or _tools_module_matches_path(
        sys.modules[module_name], module_path)


def _load_tools_module(reference, *, package_name=None):
    module_path = Path(reference.locator).resolve()
    identity = hashlib.sha256(str(module_path).encode()).hexdigest()[:16]
    isolated_package = f'_optiprofiler_provider_{reference.name}_{identity}'
    builtin_package = f'optiprofiler.problem_libs.{reference.name}'

    with _TOOLS_IMPORT_LOCK:
        if package_name is not None:
            allowed = {builtin_package} if reference.is_builtin else {
                reference.name, isolated_package}
            if package_name not in allowed:
                raise ImportError(f'Invalid worker import identity for problem library "{reference.name}".')
        elif reference.is_builtin:
            package_name = builtin_package
        elif f'{isolated_package}.{module_path.stem}' in sys.modules:
            # Once loaded, a provider keeps its identity even if sys.path changes.
            package_name = isolated_package
        elif _canonical_provider_package_matches(reference, module_path):
            package_name = reference.name
        else:
            package_name = isolated_package
        module_name = f'{package_name}.{module_path.stem}'

        if not reference.is_builtin and package_name in sys.modules:
            if not _package_matches_directory(sys.modules[package_name], module_path.parent, package_name):
                raise ImportError(
                    f'Problem library "{reference.name}" import package "{package_name}" '
                    f'does not identify the requested directory {module_path.parent}.')
        if module_name in sys.modules:
            module = sys.modules[module_name]
            if not _tools_module_matches_path(module, module_path):
                raise ImportError(
                    f'Problem library "{reference.name}" import module "{module_name}" '
                    f'does not identify the requested file {module_path}.')
            return module
        previous = set(sys.modules)
        previous_attributes = {
            name: dict(vars(module)) for name, module in list(sys.modules.items())
            if (name == package_name or name.startswith(package_name + '.'))
            and module is not None
        }
        try:
            if not reference.is_builtin and package_name not in sys.modules:
                init_path = module_path.parent / '__init__.py'
                if init_path.is_file():
                    package_spec = importlib.util.spec_from_file_location(
                        package_name, str(init_path),
                        submodule_search_locations=[str(module_path.parent)],
                    )
                else:
                    package_spec = importlib.machinery.ModuleSpec(
                        package_name, loader=None, is_package=True,
                    )
                    package_spec.submodule_search_locations = [str(module_path.parent)]
                package = importlib.util.module_from_spec(package_spec)
                sys.modules[package_name] = package
                if package_spec.loader is not None:
                    package_spec.loader.exec_module(package)
            # Package initialization may already have imported its tools module.
            if module_name in sys.modules:
                module = sys.modules[module_name]
                if not _tools_module_matches_path(module, module_path):
                    raise ImportError(
                        f'Problem library "{reference.name}" initialized a different tools file.')
                return module
            spec = importlib.util.spec_from_file_location(module_name, str(module_path))
            if spec is None or spec.loader is None:
                raise ImportError(f'Cannot load problem library "{reference.name}" at {module_path}.')
            module = importlib.util.module_from_spec(spec)
            # Decorators need the module registered before executing its body.
            sys.modules[module_name] = module
            spec.loader.exec_module(module)
            if package_name in sys.modules:
                setattr(sys.modules[package_name], module_path.stem, module)
            return module
        except BaseException:
            # Roll back this provider's new registrations, including relative
            # imports, without removing modules that belonged to the caller.
            for name in list(sys.modules):
                if name not in previous and (name == package_name or name.startswith(package_name + '.')):
                    removed = sys.modules.pop(name, None)
                    parent_name, _, attribute = name.rpartition('.')
                    parent = sys.modules.get(parent_name)
                    if parent is not None and vars(parent).get(attribute, object()) is removed:
                        attributes = previous_attributes.get(parent_name, {})
                        if attribute in attributes:
                            setattr(parent, attribute, attributes[attribute])
                        else:
                            delattr(parent, attribute)
            raise


def _problem_library_worker_package(reference):
    """Pin the parent's filesystem-provider namespace for fresh workers."""
    if reference.source in {_BUILTIN_SOURCE, _CUSTOM_SOURCE}:
        return _load_tools_module(reference).__package__
    return None


def _initialize_problem_library_worker(reference, initializer=None, initargs=(), package_name=None):
    """Prepare provider types before the executor unpickles queued arguments.

    Only module initialization occurs here. Defaults, option validation and
    availability checks stay in the parent; each task receives its already
    resolved effective mapping rather than rebuilding worker-local defaults.
    """
    if initializer is not None:
        initializer(*initargs)
    if reference.source in {_BUILTIN_SOURCE, _CUSTOM_SOURCE}:
        _load_tools_module(reference, package_name=package_name)


def _load_legacy_plugin(reference):
    module = _load_tools_module(reference)
    legacy_select = getattr(module, f'{reference.name}_select')
    legacy_load = getattr(module, f'{reference.name}_load')
    collect_info = getattr(module, f'{reference.name}_collect_info', None)
    if collect_info is None:
        collect_info = getattr(module, f'{reference.name}_get_info', None)
    check_available = getattr(
        module,
        f'{reference.name}_check_available',
        None,
    )
    get_default_options = getattr(
        module,
        f'{reference.name}_get_default_options',
        None,
    )
    validate_options = getattr(
        module,
        f'{reference.name}_validate_options',
        None,
    )
    if (get_default_options is None) != (validate_options is None):
        raise TypeError(
            f'Legacy problem library "{reference.name}" must define both '
            f'"{reference.name}_get_default_options" and '
            f'"{reference.name}_validate_options", or neither.'
        )

    if get_default_options is None:
        def select(problem_options, library_options):
            if library_options:
                raise ValueError(
                    f'Legacy problem library "{reference.name}" does not support '
                    'explicit library options.'
                )
            return legacy_select(problem_options)

        def load(problem_name, library_options):
            if library_options:
                raise ValueError(
                    f'Legacy problem library "{reference.name}" does not support '
                    'explicit library options.'
                )
            return legacy_load(problem_name)
    else:
        def select(problem_options, library_options):
            return legacy_select(problem_options, library_options)

        def load(problem_name, library_options):
            return legacy_load(problem_name, library_options=library_options)

    return ProblemLibraryPlugin(
        name=reference.name,
        api_version=PROBLEM_LIBRARY_API_VERSION,
        select=select,
        load=load,
        collect_info=collect_info,
        check_available=check_available,
        get_default_options=get_default_options,
        validate_options=validate_options,
    )


def _entry_point_from_reference(reference):
    """Rebuild an already resolved entry point without rescanning packages."""
    return metadata.EntryPoint(
        reference.name,
        reference.locator,
        PROBLEM_LIBRARY_ENTRY_POINT_GROUP,
    )


def load_problem_library(reference):
    """Load and validate a previously resolved problem-library reference."""
    if not isinstance(reference, ProblemLibraryRef):
        raise TypeError('reference must be a ProblemLibraryRef.')
    if reference.source in {_BUILTIN_SOURCE, _CUSTOM_SOURCE}:
        plugin = _load_legacy_plugin(reference)
    elif reference.source == _ENTRY_POINT_SOURCE:
        factory = _entry_point_from_reference(reference).load()
        if not callable(factory):
            raise TypeError(
                f'Entry point for problem library "{reference.name}" must '
                'resolve to a zero-argument factory.'
            )
        plugin = factory()
    else:
        raise ValueError(
            f'Unknown problem-library source "{reference.source}" for '
            f'"{reference.name}".'
        )
    return _validate_plugin(plugin, reference.name)


__all__ = [
    'PROBLEM_LIBRARY_API_VERSION',
    'PROBLEM_LIBRARY_ENTRY_POINT_GROUP',
    'ProblemLibraryPlugin',
    'ProblemLibraryRef',
    'list_problem_libraries',
    'load_problem_library',
    'resolve_problem_library',
]
