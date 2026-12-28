"""The text files of an experiment are UTF-8 whatever the encoding of the locale is, as log.txt has always been."""
import os
from pathlib import Path
import subprocess
import sys

import pytest

import optiprofiler

NAMES = ['\u7b97\u6cd5', '\u03b1-solver', 'M\u00e9thode']
SCRIPT = '''
import locale, sys
from optiprofiler import benchmark

def stay(fun, x0):
    fun(x0)
    return x0

def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2

def zero(fun, x0):
    fun(0 * x0)
    return 0 * x0

print(locale.getpreferredencoding(False))
benchmark([stay, half, zero], solver_names=eval(sys.argv[1]), plibs=['custom'], savepath=sys.argv[2], n_jobs=1, max_eval_factor=2,
          max_tol_order=1, draw_hist_plots='none', silent=True, feature_name='quantized')
'''


def test_report_with_names_that_the_locale_cannot_write(tmp_path):
    script = tmp_path / 'script.py'
    script.write_text(SCRIPT, encoding='utf-8')
    # The C locale of POSIX, or the code page of Windows, which has no letter of the first name either.
    env = dict(os.environ, LC_ALL='C', PYTHONUTF8='0', PYTHONCOERCECLOCALE='0', MPLBACKEND='Agg')
    env['PYTHONPATH'] = os.pathsep.join(filter(None, [str(Path(optiprofiler.__file__).parents[1]), env.get('PYTHONPATH')]))
    run = subprocess.run([sys.executable, str(script), ascii(NAMES), str(tmp_path)], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=300)
    assert run.returncode == 0, run.stdout.decode('utf-8', 'replace')[-2000:]
    if run.stdout.decode('ascii', 'replace').split()[0].lower().replace('-', '') == 'utf8':
        pytest.skip('this interpreter uses UTF-8 in the C locale')
    experiment, = (tmp_path / 'out').iterdir()
    report = (experiment / 'test_log' / 'report.txt').read_text(encoding='utf-8')
    assert 'Solver names:            ' + ', '.join(NAMES) in report
    scores = report.split('## Scores of the solvers')[1]
    assert all(name in scores for name in NAMES)
    assert 'Quantized truth' in report
    assert 'report.txt ' in (experiment / 'test_log' / 'README.txt').read_text(encoding='utf-8')
