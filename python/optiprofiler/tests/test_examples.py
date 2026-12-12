"""The example scripts of the repository call their solvers with the signature that the selected problems need."""
import ast
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parents[2] / 'examples'


def _parsed(name):
    path = EXAMPLES / name
    if not path.is_file():
        pytest.skip('The examples are part of the repository, not of an installed package.')
    return ast.parse(path.read_text(encoding='utf-8'))


def _benchmark_call(tree):
    calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call) and getattr(node.func, 'id', None) == 'benchmark']
    assert len(calls) == 1
    return calls[0]


def _keyword(call, name):
    values = [keyword.value for keyword in call.keywords if keyword.arg == name]
    return ast.literal_eval(values[0]) if values else None


def _solver_arguments(tree, call):
    functions = {node.name: node for node in tree.body if isinstance(node, ast.FunctionDef)}
    names = [node.id for node in ast.iter_child_nodes(call.args[0]) if isinstance(node, ast.Name)]
    assert names
    return {name: [argument.arg for argument in functions[name].args.args] for name in names}


def test_simple_benchmarks_solvers_with_the_unconstrained_signature():
    tree = _parsed('simple.py')
    call = _benchmark_call(tree)
    # The example selects ROSENBR from the default library with the default problem type: an unconstrained problem.
    assert _keyword(call, 'problem_names') == ['ROSENBR']
    assert _keyword(call, 'ptype') is None
    for name, arguments in _solver_arguments(tree, call).items():
        assert arguments == ['fun', 'x0'], f'{name} takes {arguments}, but an unconstrained problem is solved as solver(fun, x0)'


def test_scipy_cobyqa_wrapper_benchmarks_solvers_with_the_nonlinear_signature():
    tree = _parsed('scipy_cobyqa_wrapper.py')
    call = _benchmark_call(tree)
    assert _keyword(call, 'ptype') == 'n'
    for name, arguments in _solver_arguments(tree, call).items():
        assert len(arguments) == 10, f'{name} takes {arguments}, but a nonlinearly constrained problem is solved with ten arguments'
