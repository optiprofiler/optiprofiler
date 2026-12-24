import logging
from contextlib import contextmanager
from logging.handlers import QueueListener, QueueHandler
import os
import platform
import re
import sys
import textwrap
from enum import Enum
from ._parallel import worker_context
from importlib.metadata import PackageNotFoundError, version


class _TextEnum(str, Enum):
    """
    A string enumeration whose members print as their values.

    Python 3.11 changed format() of a member of such an enumeration from its
    value to ``ProfileOption.SILENT``, which str() has always given, so that
    option names in messages depended on the interpreter. Keys and comparisons
    use the string value and are not affected.
    """

    def __str__(self):
        return self.value


class FeatureName(_TextEnum):
    """
    Feature names.
    """
    PLAIN = 'plain'
    PERTURBED_X0 = 'perturbed_x0'
    NOISY = 'noisy'
    TRUNCATED = 'truncated'
    PERMUTED = 'permuted'
    LINEARLY_TRANSFORMED = 'linearly_transformed'
    RANDOM_NAN = 'random_nan'
    UNRELAXABLE_CONSTRAINTS = 'unrelaxable_constraints'
    NONQUANTIFIABLE_CONSTRAINTS = 'nonquantifiable_constraints'
    QUANTIZED = 'quantized'
    CUSTOM = 'custom'


class ProfileOption(_TextEnum):
    """
    Profile's options.
    """
    N_JOBS = 'n_jobs'
    SEED = 'seed'
    N_RUNS = 'n_runs'
    BENCHMARK_ID = 'benchmark_id'
    SOLVER_NAMES = 'solver_names'
    SOLVER_ISRAND = 'solver_isrand'
    FEATURE_STAMP = 'feature_stamp'
    ERRORBAR_TYPE = 'errorbar_type'
    HIST_AGGREGATION = 'hist_aggregation'
    SAVEPATH = 'savepath'
    MAX_TOL_ORDER = 'max_tol_order'
    MAX_EVAL_FACTOR = 'max_eval_factor'
    MERIT_FUN = 'merit_fun'
    PROJECT_X0 = 'project_x0'
    RUN_PLAIN = 'run_plain'
    SCORE_ONLY = 'score_only'
    DRAW_HIST_PLOTS = 'draw_hist_plots'
    SUMMARIZE_PERFORMANCE_PROFILES = 'summarize_performance_profiles'
    SUMMARIZE_DATA_PROFILES = 'summarize_data_profiles'
    SUMMARIZE_LOG_RATIO_PROFILES = 'summarize_log_ratio_profiles'
    SUMMARIZE_OUTPUT_BASED_PROFILES = 'summarize_output_based_profiles'
    SILENT = 'silent'
    SOLVER_VERBOSE = 'solver_verbose'
    SEMILOGX = 'semilogx'
    NORMALIZED_SCORES = 'normalized_scores'
    SCORE_WEIGHT_FUN = 'score_weight_fun'
    SCORE_FUN = 'score_fun'
    LOAD = 'load'
    SOLVERS_TO_LOAD = 'solvers_to_load'
    LINE_COLORS = 'line_colors'
    LINE_STYLES = 'line_styles'
    LINE_WIDTHS = 'line_widths'
    BAR_COLORS = 'bar_colors'
    PLOT_OPTIONS = 'plot_options'
    XLABEL_PERFORMANCE_PROFILE = 'xlabel_performance_profile'
    YLABEL_PERFORMANCE_PROFILE = 'ylabel_performance_profile'
    XLABEL_DATA_PROFILE = 'xlabel_data_profile'
    YLABEL_DATA_PROFILE = 'ylabel_data_profile'
    XLABEL_LOG_RATIO_PROFILE = 'xlabel_log_ratio_profile'
    YLABEL_LOG_RATIO_PROFILE = 'ylabel_log_ratio_profile'


class ProblemOption(_TextEnum):
    """
    Options for selecting problems from problem libraries.
    """
    CUSTOM_PROBLEM_LIBS_PATH = 'custom_problem_libs_path'
    EXCLUDELIST = 'excludelist'
    MAXB = 'maxb'
    MAXCON = 'maxcon'
    MAXDIM = 'maxdim'
    MAXLCON = 'maxlcon'
    MAXNLCON = 'maxnlcon'
    MINB = 'minb'
    MINCON = 'mincon'
    MINDIM = 'mindim'
    MINLCON = 'minlcon'
    MINNLCON = 'minnlcon'
    PLIB_OPTIONS = 'plib_options'
    PLIBS = 'plibs'
    PROBLEM_NAMES = 'problem_names'
    PTYPE = 'ptype'


class FeatureOption(_TextEnum):
    """
    Feature's options.
    """
    DISTRIBUTION = 'distribution'
    PERTURBATION_LEVEL = 'perturbation_level'
    NOISE_LEVEL = 'noise_level'
    NOISE_TYPE = 'noise_type'
    NOISE_MODE = 'noise_mode'
    NOISE_MAP = 'noise_map'
    SIGNIFICANT_DIGITS = 'significant_digits'
    PERTURBED_TRAILING_DIGITS = 'perturbed_trailing_digits'
    ROTATED = 'rotated'
    CONDITION_FACTOR = 'condition_factor'
    NAN_RATE = 'nan_rate'
    UNRELAXABLE_BOUNDS = 'unrelaxable_bounds'
    UNRELAXABLE_LINEAR_CONSTRAINTS = 'unrelaxable_linear_constraints'
    UNRELAXABLE_NONLINEAR_CONSTRAINTS = 'unrelaxable_nonlinear_constraints'
    MESH_SIZE = 'mesh_size'
    MESH_TYPE = 'mesh_type'
    GROUND_TRUTH = 'ground_truth'
    MOD_X0 = 'mod_x0'
    MOD_AFFINE = 'mod_affine'
    MOD_BOUNDS = 'mod_bounds'
    MOD_LINEAR_UB = 'mod_linear_ub'
    MOD_LINEAR_EQ = 'mod_linear_eq'
    MOD_FUN = 'mod_fun'
    MOD_CUB = 'mod_cub'
    MOD_CEQ = 'mod_ceq'


class ProblemError(Exception):
    """
    Exception raised for errors in the problem definition or processing.

    Attributes
    ----------
    message : str
        Explanation of the error.
    """
    def __init__(self, message):
        self.message = message
        super().__init__(self.message)


DEFAULT_LOG_LINE_WIDTH = 104
# A log message is wrapped at its spaces. The spaces of a path are replaced by this character
# (of the private use area) while the message is wrapped, so that a path is never divided: a
# path copied from the screen or from the log file must be the path. See `log_path`.
_PATH_SPACE = '\ue000'


def log_path(path: object) -> str:
    """
    The text of a path for a log message: a text that the wrapping of the log does not divide.
    """
    return str(path).replace(' ', _PATH_SPACE)


class WrappedLogFormatter(logging.Formatter):
    """
    Format log messages with controlled line width.

    INFO and WARNING records are wrapped to keep each line within a
    conservative width. ERROR and CRITICAL records are shortened to a
    fixed maximum length, which keeps exception logs compact while still
    showing the key part of the message.
    """

    def __init__(self, line_width=DEFAULT_LOG_LINE_WIDTH, error_max_length=180):
        super().__init__()
        self._line_width = line_width
        self._error_max_length = error_max_length

    def format(self, record):
        message = normalize_log_message(record.getMessage())
        if not message:
            return ''

        if record.levelno >= logging.ERROR:
            prefix = format_log_prefix(record.levelname)
            max_body_length = min(self._error_max_length, max(20, self._line_width - len(prefix)))
            message = shorten_log_message(message, max_body_length)
            return (prefix + message).replace(_PATH_SPACE, ' ')
        return format_log_message(record.levelname, message, self._line_width)


def normalize_log_message(message: object) -> str:
    """
    Normalize a log message while preserving intentional column padding.
    """
    return re.sub(r'[\f\n\r\t\v]+', ' ', str(message)).strip()


def format_log_prefix(level: str) -> str:
    """
    Format a fixed-width OptiProfiler log-level prefix.
    """
    return f'[{str(level).upper():<7}] '


def wrap_log_message(message: object, width: int):
    """
    Wrap a message body without adding a log-level prefix.
    """
    message = normalize_log_message(message)
    if not message:
        return ['']
    # A word that is longer than the line (a path, a file name, a URL) is not broken: it takes
    # a line of its own, which is then longer than the others.
    wrapper = textwrap.TextWrapper(
        width=max(20, width),
        break_long_words=False,
        break_on_hyphens=False,
        replace_whitespace=True,
        drop_whitespace=True,
    )
    return wrapper.wrap(message) or ['']


def format_log_message(level: str, message: object, line_width: int = DEFAULT_LOG_LINE_WIDTH) -> str:
    """
    Format a message with OptiProfiler's log prefix and wrapping.
    """
    message = normalize_log_message(message)
    if not message:
        return ''
    prefix = format_log_prefix(level)
    message_width = max(20, line_width - len(prefix))
    wrapped = wrap_log_message(message, message_width)
    continuation_prefix = ' ' * len(prefix)
    return '\n'.join(
        (prefix if i == 0 else continuation_prefix) + line
        for i, line in enumerate(wrapped)
    ).replace(_PATH_SPACE, ' ')


class _PrintedLogMessages:
    """
    The messages that `print_log_message` prints during one call of `benchmark`.

    These messages do not pass through the logger: most of them are printed
    before the folder of the experiment, and with it the log file, exists (the
    checks of the options, the information about a loaded experiment). They are
    kept until the log file is opened, written at its top, and from then on
    appended to it as they are printed, so that the file records what the screen
    showed.
    """

    def __init__(self):
        self.pending = []
        self.log_file = None

    def add(self, formatted):
        if self.log_file is None:
            self.pending.append(formatted)
        else:
            self._write([formatted])

    def open_log_file(self, log_file):
        self.log_file = log_file
        self._write(self.pending)
        self.pending = []

    def _write(self, messages):
        if not messages:
            return
        try:
            with open(self.log_file, 'a', encoding='utf-8') as fid:
                fid.write(''.join(message + '\n' for message in messages))
        except OSError:
            # The screen has shown the messages; a log file that cannot be written must
            # not stop the experiment.
            pass


_printed_log_messages = None


@contextmanager
def record_printed_log_messages():
    """
    Keep the messages printed by `print_log_message` for the log file of the experiment.
    """
    global _printed_log_messages
    previous, _printed_log_messages = _printed_log_messages, _PrintedLogMessages()
    try:
        yield
    finally:
        _printed_log_messages = previous


def write_printed_log_messages(log_file) -> None:
    """
    Write the messages printed so far to the log file, and send the later ones there too.
    """
    if _printed_log_messages is not None and log_file is not None:
        _printed_log_messages.open_log_file(log_file)


def print_log_message(level: str, message: object, line_width: int = DEFAULT_LOG_LINE_WIDTH) -> None:
    """
    Print an OptiProfiler-formatted log message.
    """
    formatted = format_log_message(level, message, line_width)
    if formatted:
        print(formatted)
        if _printed_log_messages is not None:
            _printed_log_messages.add(formatted)


def shorten_log_message(message: object, max_length: int = 180) -> str:
    """
    Shorten an exception message for log output.
    """
    short_message = normalize_log_message(message)
    if not short_message:
        return 'Unknown error.'
    if len(short_message) > max_length:
        return short_message[: max_length - 3] + '...'
    return short_message


def unselected_names_message(names, n_given, source='any selected problem library offers with'):
    """
    The warning about names of the option `problem_names` that select no problem.
    """
    shown = ', '.join(names[:10]) + (f' and {len(names) - 10} more' if len(names) > 10 else '')
    return (f'{len(names)} of the {n_given} names given by the option problem_names '
            f'{"is" if len(names) == 1 else "are"} not among the problems that {source} the other options of this '
            f'call: {shown}. Check the spelling; ptype, mindim, maxdim and the options about the numbers of '
            'constraints apply to named problems too.')


def show_versions():
    """
    Display useful system and dependency information.

    When reporting issues, please include this information.
    """
    # Get system and dependency information.
    sys_info = _get_sys_info()
    deps_info = _get_deps_info()

    # Display information.
    print('System settings')
    print('---------------')
    print('\n'.join(
        f'{k:>{max(map(len, sys_info.keys())) + 1}}: {v}'
        for k, v in sys_info.items()
    ))
    print()
    print('Python dependencies')
    print('-------------------')
    print('\n'.join(
        f'{k:>{max(map(len, deps_info.keys())) + 1}}: {v}'
        for k, v in deps_info.items()
    ))






class _ForeignRecordFilter(logging.Filter):
    """
    Keep the records of this package, and those of others from a given level on.

    The benchmark logs through the root logger and lowers its level to INFO for its own
    messages. Without this filter the INFO records of every other library appear between
    them (or alone, with ``silent=True``): of a solver that reports its iterations through
    `logging`, or of the font subsetting of Matplotlib, thousands of lines for each run
    with ``pdf.fonttype`` 42.
    """

    def __init__(self, level=logging.WARNING):
        super().__init__()
        self._foreign_level = level

    def filter(self, record):
        # The adapters of the problem libraries are named optiprofiler_NAME or _optiprofiler_NAME.
        return record.name.lstrip('_').startswith('optiprofiler') or record.levelno >= self._foreign_level


def setup_main_process_logging(log_file=None, level=logging.INFO):
    """
    Set up logging for the main process.
    This function configures logging to output messages to both the console
    and a specified log file. It uses a queue to handle log messages from
    multiple processes.

    Parameters
    ----------
    log_file : str, optional
        Path to the log file. If `None`, logging to file is disabled.
    level : int, optional
        Logging level. Default is `logging.INFO`.
    Returns
    -------
    log_queue : `multiprocessing.Queue`
        Queue for log messages.
    listener : `logging.handlers.QueueListener`
        Listener for the log queue.
    """
    # A fork-context semaphore cannot be passed to a spawned worker. Match the
    # executor context without modifying the application's process policy.
    log_queue = worker_context().Queue(-1)

    root = logging.getLogger()
    original_handlers, original_level = list(root.handlers), root.level

    fmt = WrappedLogFormatter(line_width=DEFAULT_LOG_LINE_WIDTH, error_max_length=180)
    console = logging.StreamHandler(sys.stdout)
    console.setFormatter(fmt)
    handlers = [console]
    if log_file:
        fh = logging.FileHandler(log_file, mode='a', encoding='utf-8')
        fh.setFormatter(fmt)
        handlers.append(fh)

    listener = QueueListener(log_queue, *handlers, respect_handler_level=True)
    listener.start()

    listener._root_logging_state = (original_handlers, original_level)
    qh = QueueHandler(log_queue)
    # The records that the caller would see without the benchmark: those from the level of
    # the root logger on, which is WARNING unless the caller has changed it.
    qh.addFilter(_ForeignRecordFilter(original_level or logging.WARNING))
    root.handlers[:] = [qh]
    root.setLevel(level)

    return log_queue, listener

def setup_worker_logging(log_queue, level=logging.INFO):
    """
    Set up logging for worker processes.
    This function configures logging to send messages to a queue, which
    is then handled by the main process.

    Parameters
    ----------
    log_queue : `multiprocessing.Queue` or None
        Queue for log messages. If None, logging is not configured.
    level : int, optional
        Logging level. Default is `logging.INFO`.
    """
    if log_queue is None:
        return
    root = logging.getLogger()
    root.handlers[:] = []
    root.setLevel(level)
    qh = QueueHandler(log_queue)
    qh.addFilter(_ForeignRecordFilter())
    root.addHandler(qh)


def get_logger(name, level=logging.INFO):
    """
    Get a logger.

    Parameters
    ----------
    name : str
        Name of the logger. If ``None``, the root logger is returned.
    level : int, optional
        Logging level.

    Returns
    -------
    `logging.Logger`
        Logger with the given name. If a logger with the given name has already
        been created, it is returned instead of creating a new one.
    """
    logger = logging.getLogger(name)
    logger.setLevel(level)
    logger.propagate = True
    return logger


def _get_sys_info():
    """
    Get system information.

    Returns
    -------
    dict
        System information.
    """
    return {
        'python': sys.version.replace(os.linesep, ' '),
        'executable': sys.executable,
        'machine': platform.platform(),
    }


def _get_deps_info():
    """
    Get dependency information.

    Returns
    -------
    dict
        Dependency information.
    """
    deps = [
        'optiprofiler',
        'h5py',
        'matplotlib',
        'numpy',
        'pandas',
        'pypdf',
        'scipy',
        'setuptools',
        'pip',
    ]
    deps_info = {}
    for module in deps:
        try:
            deps_info[module] = version(module)
        except PackageNotFoundError:
            deps_info[module] = None
    return deps_info
