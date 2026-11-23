"""The example scripts of the repository call their solvers with the signature that the selected problems need."""
import re
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parents[2] / 'examples'


def _text(name):
    path = EXAMPLES / name
    if not path.is_file():
        pytest.skip('The examples are part of the repository, not of an installed package.')
    return path.read_text(encoding='utf-8')


def _solver_arguments(text):
    """Names of the arguments of every solver in the list given to benchmark, by solver."""
    functions = {name: [argument.split('=')[0].strip() for argument in arguments.split(',')]
                 for name, arguments in re.findall(r'^def (\w+)\(([^)]*)\):', text, flags=re.MULTILINE)}
    calls = re.findall(r'benchmark\(\s*\[([^\]]*)\]', text)
    assert len(calls) == 1
    names = [name.strip() for name in calls[0].split(',') if name.strip()]
    assert names
    return {name: functions[name] for name in names}


def test_simple_benchmarks_solvers_with_the_unconstrained_signature():
    text = _text('simple.py')
    # The example selects ROSENBR from the default library with the default problem type: an unconstrained problem.
    assert "problem_names=['ROSENBR']" in text
    assert 'ptype=' not in text
    for name, arguments in _solver_arguments(text).items():
        assert arguments == ['fun', 'x0'], f'{name} takes {arguments}, but an unconstrained problem is solved as solver(fun, x0)'


def test_scipy_cobyqa_wrapper_benchmarks_solvers_with_the_nonlinear_signature():
    text = _text('scipy_cobyqa_wrapper.py')
    assert 'ptype="n"' in text
    for name, arguments in _solver_arguments(text).items():
        assert len(arguments) == 10, f'{name} takes {arguments}, but a nonlinearly constrained problem is solved with ten arguments'
