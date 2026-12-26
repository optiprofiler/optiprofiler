"""The README files list the files and folders that exist beside them."""
import numpy as np
import pytest

from optiprofiler import benchmark


def stay(fun, x0):
    fun(x0)
    return x0


def half(fun, x0):
    fun(x0)
    point = np.asarray(x0, dtype=float) / 2
    fun(point)
    return point


@pytest.fixture
def library(tmp_path):
    path = tmp_path / 'readme_library'
    path.mkdir()
    (path / 'readme_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def readme_library_select(options): return ["P", "Q"]\n'
        'def readme_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.] if name == "P" else [1., 3., 2.], name=name)\n')
    return path


def listed(readme):
    """The names in the first column of a README table.

    A name that is longer than its column stands alone on a line, whole, and its type and
    description follow on the next line.
    """
    rows = readme.read_text().splitlines()
    header = next(index for index, row in enumerate(rows) if row.startswith('File/Folder Name'))
    type_column, description_column = rows[header].index('Type'), rows[header].index('Description')
    names = []
    # The table ends where the notes begin.
    end = rows.index('# Notes') if '# Notes' in rows else len(rows)
    for index in range(header + 2, end):
        row = rows[index]
        name, kind = row[:type_column].strip(), row[type_column:description_column].strip()
        if kind in ('File', 'Folder'):
            names.append(name if name else rows[index - 1].strip())
    return names


def existing(folder):
    return sorted(path.name for path in folder.iterdir() if path.name != 'README.txt')


@pytest.mark.parametrize('draw_hist_plots', ['none', 'sequential'])
def test_readme_files_list_what_exists(tmp_path, monkeypatch, library, draw_hist_plots):
    options = dict(n_jobs=1, max_tol_order=1, draw_hist_plots=draw_hist_plots, silent=True)
    benchmark([stay, half], plibs=['readme_library'], custom_problem_libs_path=library, max_eval_factor=2,
              savepath=str(tmp_path), **options)
    experiment = next((tmp_path / 'out').iterdir())
    monkeypatch.chdir(tmp_path)
    benchmark(None, load='latest', benchmark_id='out', savepath=str(tmp_path / 'loaded'), **options)
    loaded = next((tmp_path / 'loaded' / 'out').iterdir())
    for folder in (experiment, experiment / 'test_log', loaded, loaded / 'test_log'):
        assert sorted(listed(folder / 'README.txt')) == existing(folder)
    # The archive that a load reads and the summary of the profiles are named, and so is the place of
    # the history summaries.
    assert any(name.startswith('summary_') and name.endswith('.pdf') for name in listed(experiment / 'README.txt'))
    assert 'data_for_loading.h5' in listed(experiment / 'test_log' / 'README.txt')
    if draw_hist_plots == 'sequential':
        assert (experiment / 'history_plots' / 'readme_library_history_plots_summary.pdf').is_file()
        assert 'LIBRARY_history_plots_summary.pdf in this folder' in ' '.join((experiment / 'README.txt').read_text().split())


def easy_then_hard(fun, x0):
    """Passes the first tolerance only: the summaries of output-based profiles end before the last tolerance."""
    fun(x0)
    point = 0.3 * np.asarray(x0, dtype=float)
    fun(point)
    return point


def exact(fun, x0):
    point = np.zeros_like(np.asarray(x0, dtype=float))
    fun(point)
    return x0


def test_readme_lists_profiles_that_end_before_the_last_tolerance(tmp_path, library):
    # The second solver evaluates the solution but returns the initial point, so its output never passes; the
    # output of the first one passes for the tolerance 0.1 only.
    benchmark([easy_then_hard, exact], plibs=['readme_library'], custom_problem_libs_path=library, max_eval_factor=2,
              savepath=str(tmp_path), n_jobs=1, max_tol_order=2, draw_hist_plots='none', silent=True)
    experiment = next((tmp_path / 'out').iterdir())
    assert (experiment / 'perf_out.pdf').is_file()
    assert not (experiment / 'detailed_profiles' / 'perf_output-based' / 'perf_out_2.pdf').exists()
    assert sorted(listed(experiment / 'README.txt')) == existing(experiment)


def table_and_notes(readme):
    """The lines of the table of a README file (from its header on) and the lines of its notes."""
    rows = readme.read_text().splitlines()
    header = next(index for index, row in enumerate(rows) if row.startswith('File/Folder Name'))
    end = rows.index('# Notes') if '# Notes' in rows else len(rows)
    return rows[header:end], rows[end:]


def test_notes_follow_the_table(tmp_path, monkeypatch, library):
    # The quantized feature and a load each add a remark to a README, while files are still being
    # written: the remark goes below the table, and every line of the table belongs to a row.
    options = dict(n_jobs=1, max_tol_order=1, draw_hist_plots='none', silent=True)
    benchmark([stay, half], plibs=['readme_library'], custom_problem_libs_path=library, max_eval_factor=2,
              feature_name='quantized', savepath=str(tmp_path), **options)
    experiment = next((tmp_path / 'out').iterdir())
    monkeypatch.chdir(tmp_path)
    benchmark(None, load='latest', benchmark_id='out', savepath=str(tmp_path / 'loaded'), **options)
    loaded = next((tmp_path / 'loaded' / 'out').iterdir())
    for folder, remark in ((experiment, 'Quantized truth'), (loaded, 'Loaded experiment')):
        noted = []
        for readme in (folder / 'README.txt', folder / 'test_log' / 'README.txt'):
            table, notes = table_and_notes(readme)
            type_column, description_column = table[0].index('Type'), table[0].index('Description')
            for index, row in enumerate(table[2:], start=2):
                if not row.strip():
                    continue
                # A name that is longer than its column stands alone on a line; the row below it
                # has no name and gives its type.
                below = table[index + 1] if index + 1 < len(table) else ''
                if (len(row) > type_column - 2 and not below[:type_column].strip()
                        and below[type_column:description_column].strip() in ('File', 'Folder')):
                    assert ' ' not in row, row
                    continue
                assert row[type_column:description_column].strip() in ('File', 'Folder', ''), row
                assert row[type_column - 2:type_column].strip() == '' and row[description_column - 2:description_column].strip() == '', row
            assert not any(remark in row for row in table)
            noted.append(any(remark in row for row in notes))
            assert sorted(listed(readme)) == existing(readme.parent)
        assert any(noted)


def test_a_long_name_stays_whole(tmp_path):
    from optiprofiler.profile_utils import add_to_readme, init_readme
    readme = tmp_path / 'README.txt'
    init_readme(readme)
    name = 'summary_first_solver_second_solver_u_1_2_plain_20260101_000000.pdf'
    add_to_readme(readme, name, 'File, the summary.')
    add_to_readme(readme, 'log.txt', 'File, the log.')
    assert name in readme.read_text().splitlines()
    assert listed(readme) == [name, 'log.txt']


def test_messages_show_the_names_of_options():
    # Python 3.11 and later wrote ProfileOption.SEMILOGX.
    with pytest.raises(TypeError, match='Option semilogx must be'):
        benchmark([stay, half], semilogx=1)
    for name in ('benchmark_id', 'feature_stamp'):
        with pytest.raises(ValueError):
            benchmark([stay, half], **{name: 'name\n'})
