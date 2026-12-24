"""Every problem keeps its own history plots, whatever its name is."""
import pytest

from optiprofiler import Problem, benchmark
from optiprofiler.profiles import _distinct_history_file_names, _safe_history_pdf_file_name

NAMES = ['P.1', 'P1', 'A-1', 'A_1', 'case', 'CASE', '\u95ee\u98981', '\u98981', '\u95ee\u9898', 'ORDINARY', 'with space']


def objective(x):
    return float(x @ x)


def stay(fun, x0):
    fun(x0)
    return x0


def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2


@pytest.fixture
def library(tmp_path):
    folder = tmp_path / 'named'
    folder.mkdir()
    (folder / 'named_tools.py').write_text(
        'from optiprofiler import Problem\n'
        f'NAMES = {ascii(NAMES)}\n'
        'def named_select(options): return NAMES\n'
        'def named_load(name): return Problem(lambda x: float(x @ x), [1.0, 2.0], name=name)\n', encoding='utf-8')
    return folder


@pytest.mark.parametrize('mode, n_jobs', [('parallel', 1), ('parallel', 2), ('sequential', 1)])
def test_no_history_plot_overwrites_another(library, tmp_path, monkeypatch, mode, n_jobs):
    monkeypatch.chdir(tmp_path)
    options = dict(max_tol_order=1, silent=True)
    benchmark([stay, half], plibs=['named'], custom_problem_libs_path=library, draw_hist_plots=mode, n_jobs=n_jobs, max_eval_factor=2, **options)
    benchmark(load='latest', benchmark_id='out', savepath=str(tmp_path / 'loaded'), **options)
    for folder in (tmp_path / 'out', tmp_path / 'loaded' / 'out'):
        plots, = folder.glob('*/history_plots/named')
        for path in (plots, plots / 'raw', plots / 'cummin'):
            files = [file.name for file in path.iterdir() if file.is_file()]
            assert len(files) == len(NAMES) and all(name.endswith('.pdf') and not name.startswith('.') for name in files), files
            assert len({name.lower() for name in files}) == len(NAMES), files
        # A name that needs no checksum is the name of its file, as before.
        assert {'ORDINARY.pdf', 'with_space.pdf'} <= {file.name for file in plots.iterdir()}


def test_one_problem_whose_name_has_no_ascii_letter(tmp_path):
    benchmark([stay, half], problem=Problem(objective, [1.0], name='\u95ee\u9898'), savepath=str(tmp_path), n_jobs=1, silent=True)
    experiment, = (tmp_path / 'out').iterdir()
    assert [file.suffix for file in experiment.iterdir() if file.name.startswith('problem_')] == ['.pdf']


def test_names_are_the_same_in_both_languages():
    # The same list as in TestHistoryFileNames.m.
    names = {'P.1': 'P1_c924feb4.pdf', 'P1': 'P1_aabc4f91.pdf', 'A-1': 'A_1_ffed6430.pdf', '\u95ee\u9898': 'problem_8acd50ed.pdf'}
    for name, file_name in names.items():
        assert _safe_history_pdf_file_name(name, distinct=True) == file_name
    assert _safe_history_pdf_file_name('\u95ee\u9898') == 'problem_8acd50ed.pdf'
    assert set(_distinct_history_file_names(['P.1', 'P1', 'ROSENBR', 'rosenbr', 'BEALE'])) == {'P.1', 'P1', 'ROSENBR', 'rosenbr'}
