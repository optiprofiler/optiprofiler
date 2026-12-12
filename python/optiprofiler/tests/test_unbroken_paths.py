"""A path or a file name is never divided: neither by the wrapping of the log nor in a README table."""
import logging

import numpy as np

from optiprofiler import Problem, benchmark
from optiprofiler.profile_utils import add_to_readme, init_readme
from optiprofiler.utils import WrappedLogFormatter, format_log_message, log_path


def stay(fun, x0):
    fun(x0)
    return x0


def halve(fun, x0):
    fun(x0)
    point = np.asarray(x0, dtype=float) / 2
    fun(point)
    return point


def test_a_word_longer_than_the_line_is_not_divided():
    long_word = '/a/path/without/any/space/' + 'x' * 150 + '/file.pdf'
    lines = format_log_message('INFO', f'Summary PDF of the profiles is saved as: {long_word}').splitlines()
    assert lines == ['[INFO   ] Summary PDF of the profiles is saved as:', '          ' + long_word]
    # Ordinary text is wrapped at its spaces as before.
    lines = format_log_message('WARNING', 'word ' * 40).splitlines()
    assert len(lines) == 3
    assert all(len(line) <= 104 for line in lines)
    assert ' '.join(line[10:] for line in lines) == ('word ' * 40).strip()


def test_a_path_with_spaces_is_not_divided():
    path = '/home/a user/my results ' + 'r' * 40 + '/an experiment (1)/summary of the profiles.pdf'
    formatted = format_log_message('INFO', f'Report of the experiment is saved as: {log_path(path)}')
    lines = formatted.splitlines()
    assert lines == ['[INFO   ] Report of the experiment is saved as:', '          ' + path]
    # A path that is the whole message, and a short one inside a sentence.
    assert format_log_message('INFO', log_path(path)) == '[INFO   ] ' + path
    assert format_log_message('INFO', f'Saved in {log_path("/tmp/a b")}.') == '[INFO   ] Saved in /tmp/a b.'
    assert '' not in formatted


def test_the_formatter_of_the_log_does_not_divide_a_path():
    path = '/home/a user/' + 'p' * 90 + '/log file.txt'
    formatter = WrappedLogFormatter()
    for level, name in ((logging.INFO, 'INFO'), (logging.WARNING, 'WARNING')):
        record = logging.LogRecord('optiprofiler', level, __file__, 1, 'The results are in: %s', (log_path(path),), None)
        assert formatter.format(record).splitlines() == [f'[{name:<7}] The results are in:', '          ' + path]
    # An error message is shortened to one line; the spaces of a path come back there too.
    record = logging.LogRecord('optiprofiler', logging.ERROR, __file__, 1, 'Cannot write %s', (log_path('/tmp/a b/c d'),), None)
    assert formatter.format(record) == '[ERROR  ] Cannot write /tmp/a b/c d'


def test_a_run_prints_and_logs_its_paths_whole(tmp_path, capsys):
    savepath = tmp_path / 'a folder with spaces' / ('d' * 70)
    problem = Problem(lambda x: float(x @ x), [2.0, 1.0], name='P')
    benchmark([stay, halve], problem=problem, n_jobs=1, max_tol_order=1, max_eval_factor=3, savepath=str(savepath),
              plot_options={'rc': {'text.usetex': False}})
    printed = capsys.readouterr().out.splitlines()
    experiment = next((savepath / 'out').iterdir())
    logged = (experiment / 'test_log' / 'log.txt').read_text().splitlines()
    assert len(str(experiment)) > 104
    for lines in (printed, logged):
        assert any(line.endswith(str(experiment)) for line in lines)
        assert not any('' in line for line in lines)


def test_a_long_name_stands_whole_in_a_readme_table(tmp_path):
    readme = tmp_path / 'README.txt'
    init_readme(readme)
    long_name = 'summary_solver1_solver2_u_1_2_plain_20261212_021856.pdf'
    add_to_readme(readme, 'short.pdf', 'File, a short name.')
    add_to_readme(readme, long_name, 'File, the summary of all the profiles.')
    add_to_readme(readme, 'x' * 33, 'Folder, a name that fills its column.')
    rows = readme.read_text().splitlines()
    assert rows[2].startswith('File/Folder Name') and set(rows[3]) == {'-'}
    assert rows[4] == f"{'short.pdf':<33}  {'File':<8}  A short name."
    # The name is on a line of its own; its type and description follow below it.
    assert rows[5] == long_name
    assert rows[6] == f"{'':<33}  {'File':<8}  The summary of all the profiles."
    assert rows[7] == f"{'x' * 33}  {'Folder':<8}  A name that fills its column."
    assert len(rows) == 8
