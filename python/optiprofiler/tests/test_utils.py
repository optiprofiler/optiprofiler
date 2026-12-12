"""Tests for the utils module."""
import logging
import multiprocessing as mp
import pickle

import numpy as np
import pytest

from optiprofiler.profiles import _close_logging_resources
from optiprofiler.profile_utils import check_validity_problem_options, check_validity_profile_options
from optiprofiler.utils import (
    FeatureName,
    FeatureOption,
    ProblemError,
    ProblemOption,
    ProfileOption,
    get_logger,
    setup_main_process_logging,
    setup_worker_logging,
    show_versions,
    _get_deps_info,
    _get_sys_info,
)


class TestFeatureName:

    def test_enumeration_values(self):
        assert FeatureName.PLAIN == 'plain'
        assert FeatureName.PERTURBED_X0 == 'perturbed_x0'
        assert FeatureName.NOISY == 'noisy'
        assert FeatureName.TRUNCATED == 'truncated'
        assert FeatureName.PERMUTED == 'permuted'
        assert FeatureName.LINEARLY_TRANSFORMED == 'linearly_transformed'
        assert FeatureName.RANDOM_NAN == 'random_nan'
        assert FeatureName.UNRELAXABLE_CONSTRAINTS == 'unrelaxable_constraints'
        assert FeatureName.NONQUANTIFIABLE_CONSTRAINTS == 'nonquantifiable_constraints'
        assert FeatureName.QUANTIZED == 'quantized'
        assert FeatureName.CUSTOM == 'custom'

    def test_constructor(self):
        assert FeatureName('plain') == FeatureName.PLAIN
        assert FeatureName('noisy') == FeatureName.NOISY
        with pytest.raises(ValueError):
            FeatureName('invalid')

    def test_membership(self):
        assert 'plain' in FeatureName.__members__.values()
        assert 'noisy' in FeatureName.__members__.values()
        assert 'invalid' not in FeatureName.__members__.values()


class TestProfileOption:

    def test_enumeration_values(self):
        assert ProfileOption.N_JOBS == 'n_jobs'
        assert ProfileOption.SEED == 'seed'
        assert ProfileOption.BENCHMARK_ID == 'benchmark_id'
        assert ProfileOption.SOLVER_NAMES == 'solver_names'
        assert ProfileOption.SOLVER_ISRAND == 'solver_isrand'
        assert ProfileOption.FEATURE_STAMP == 'feature_stamp'
        assert ProfileOption.MAX_TOL_ORDER == 'max_tol_order'
        assert ProfileOption.MAX_EVAL_FACTOR == 'max_eval_factor'
        assert ProfileOption.MERIT_FUN == 'merit_fun'
        assert ProfileOption.PROJECT_X0 == 'project_x0'
        assert ProfileOption.RUN_PLAIN == 'run_plain'
        assert ProfileOption.SCORE_ONLY == 'score_only'
        assert ProfileOption.DRAW_HIST_PLOTS == 'draw_hist_plots'
        assert ProfileOption.SILENT == 'silent'
        assert ProfileOption.SEMILOGX == 'semilogx'
        assert ProfileOption.LOAD == 'load'

    def test_constructor(self):
        assert ProfileOption('n_jobs') == ProfileOption.N_JOBS
        with pytest.raises(ValueError):
            ProfileOption('invalid')


class TestProblemOption:

    def test_enumeration_values(self):
        assert ProblemOption.PLIBS == 'plibs'
        assert ProblemOption.PTYPE == 'ptype'
        assert ProblemOption.MINDIM == 'mindim'
        assert ProblemOption.MAXDIM == 'maxdim'
        assert ProblemOption.MINB == 'minb'
        assert ProblemOption.MAXB == 'maxb'
        assert ProblemOption.MINLCON == 'minlcon'
        assert ProblemOption.MAXLCON == 'maxlcon'
        assert ProblemOption.MINNLCON == 'minnlcon'
        assert ProblemOption.MAXNLCON == 'maxnlcon'
        assert ProblemOption.MINCON == 'mincon'
        assert ProblemOption.MAXCON == 'maxcon'
        assert ProblemOption.EXCLUDELIST == 'excludelist'
        assert ProblemOption.PROBLEM_NAMES == 'problem_names'
        assert ProblemOption.CUSTOM_PROBLEM_LIBS_PATH == 'custom_problem_libs_path'
        assert ProblemOption.PLIB_OPTIONS == 'plib_options'

    def test_constructor(self):
        assert ProblemOption('plibs') == ProblemOption.PLIBS
        with pytest.raises(ValueError):
            ProblemOption('invalid')


class TestFeatureOption:

    def test_enumeration_values(self):
        # ``n_runs`` is an experiment option (ProfileOption) in 2.0, not a feature option.
        assert not hasattr(FeatureOption, 'N_RUNS')
        assert ProfileOption.N_RUNS == 'n_runs'
        assert FeatureOption.DISTRIBUTION == 'distribution'
        assert FeatureOption.PERTURBATION_LEVEL == 'perturbation_level'
        assert FeatureOption.NOISE_LEVEL == 'noise_level'
        assert FeatureOption.NOISE_TYPE == 'noise_type'
        assert FeatureOption.NOISE_MODE == 'noise_mode'
        assert FeatureOption.NOISE_MAP == 'noise_map'
        assert FeatureOption.SIGNIFICANT_DIGITS == 'significant_digits'
        assert FeatureOption.PERTURBED_TRAILING_DIGITS == 'perturbed_trailing_digits'
        assert FeatureOption.ROTATED == 'rotated'
        assert FeatureOption.CONDITION_FACTOR == 'condition_factor'
        assert FeatureOption.NAN_RATE == 'nan_rate'
        assert FeatureOption.MESH_SIZE == 'mesh_size'
        assert FeatureOption.MESH_TYPE == 'mesh_type'
        assert FeatureOption.GROUND_TRUTH == 'ground_truth'
        assert FeatureOption.MOD_FUN == 'mod_fun'
        assert FeatureOption.MOD_X0 == 'mod_x0'

    def test_constructor(self):
        assert FeatureOption('noise_level') == FeatureOption.NOISE_LEVEL
        assert ProfileOption('n_runs') == ProfileOption.N_RUNS
        with pytest.raises(ValueError):
            FeatureOption('n_runs')
        with pytest.raises(ValueError):
            FeatureOption('invalid')


class TestProblemError:

    def test_basic(self):
        err = ProblemError('test error')
        assert str(err) == 'test error'
        assert err.message == 'test error'

    def test_raise(self):
        with pytest.raises(ProblemError, match='something went wrong'):
            raise ProblemError('something went wrong')

    def test_inheritance(self):
        assert issubclass(ProblemError, Exception)


class TestShowVersions:

    def test_runs_without_error(self, capsys):
        show_versions()
        captured = capsys.readouterr()
        assert 'System settings' in captured.out
        assert 'Python dependencies' in captured.out
        assert 'python' in captured.out
        assert 'numpy' in captured.out

    def test_get_sys_info(self):
        info = _get_sys_info()
        assert 'python' in info
        assert 'executable' in info
        assert 'machine' in info

    def test_get_deps_info(self):
        info = _get_deps_info()
        assert 'numpy' in info
        assert 'matplotlib' in info
        assert 'scipy' in info
        assert info['numpy'] is not None


class TestLogging:

    @pytest.fixture(autouse=True)
    def root_logger_stays_as_it_was(self):
        # A queue left on the root logger fills its pipe once nothing reads it,
        # and the exit of the process then waits for that pipe.
        root = logging.getLogger()
        before = (list(root.handlers), root.level)
        yield
        assert (list(root.handlers), root.level) == before

    def test_get_logger(self):
        logger = get_logger('test_logger')
        assert isinstance(logger, logging.Logger)
        assert logger.name == 'test_logger'
        assert logger.level == logging.INFO
        assert logger.propagate is True

    def test_get_logger_custom_level(self):
        logger = get_logger('test_debug', level=logging.DEBUG)
        assert logger.level == logging.DEBUG

    def test_setup_main_process_logging(self):
        log_queue, listener = setup_main_process_logging()
        try:
            assert isinstance(log_queue, mp.queues.Queue)
        finally:
            _close_logging_resources({'listener': listener, 'log_queue': log_queue})

    def test_setup_worker_logging_none(self):
        setup_worker_logging(None)

    def test_setup_worker_logging(self):
        root = logging.getLogger()
        handlers, level = list(root.handlers), root.level
        log_queue = mp.Queue(-1)
        try:
            setup_worker_logging(log_queue, level=logging.DEBUG)
            assert root.level == logging.DEBUG
        finally:
            root.handlers[:] = handlers
            root.setLevel(level)
            log_queue.close()
            log_queue.join_thread()


@pytest.mark.parametrize('enumeration', [FeatureName, FeatureOption, ProblemOption, ProfileOption])
def test_enumeration_members_print_as_their_values(enumeration):
    # format() gave the value before Python 3.11 and the member's name after it,
    # while str() and % gave the name on every version.
    for member in enumeration:
        assert f'{member}' == str(member) == '%s' % member == '{}'.format(member) == member.value
        assert f'{member:>40}' == member.value.rjust(40)
        # Options are dictionary keys, compared as their text.
        assert member == member.value and {member: 1}[member.value] == 1
        assert pickle.loads(pickle.dumps(member)) is member


def test_messages_name_the_options_on_every_python_version(capsys):
    solvers = [lambda fun, x0: x0, lambda fun, x0: x0]
    check_validity_profile_options(solvers, {'silent': True, 'solver_verbose': 2})
    printed = ' '.join(capsys.readouterr().out.split())
    assert 'The option `solver_verbose` will be set to 0 because silent is True.' in printed
    assert 'ProfileOption.' not in printed
    with pytest.raises(TypeError) as refused:
        check_validity_profile_options(solvers, {'silent': 'yes'})
    assert str(refused.value) == 'Option silent must be a boolean.'
    with pytest.raises(TypeError) as refused:
        check_validity_problem_options({'ptype': 1})
    assert str(refused.value) == 'Option ptype must be a string.'


def test_one_problem_is_announced_in_the_singular(tmp_path, capsys):
    from optiprofiler import benchmark

    def stay(fun, x0):
        fun(x0)
        return x0

    def halve(fun, x0):
        fun(x0)
        return np.asarray(x0, dtype=float) / 2

    for count, expected in ((1, 'There is 1 problem selected from "wording_library_1" to test.'),
                            (2, 'There are 2 problems selected from "wording_library_2" to test.')):
        library = tmp_path / f'wording_library_{count}'
        library.mkdir()
        (library / f'wording_library_{count}_tools.py').write_text(
            'from optiprofiler import Problem\n'
            f'def wording_library_{count}_select(options): return {["A", "B"][:count]!r}\n'
            f'def wording_library_{count}_load(name):\n'
            '    return Problem(lambda x: float(x@x), [2., 1.], name=name)\n')
        benchmark([stay, halve], plibs=[f'wording_library_{count}'], custom_problem_libs_path=library, n_jobs=1,
                  max_tol_order=1, score_only=True, solver_verbose=0, savepath=str(tmp_path))
        assert expected in ' '.join(capsys.readouterr().out.split())
