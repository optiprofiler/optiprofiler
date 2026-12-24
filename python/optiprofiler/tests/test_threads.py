"""Benchmarks in several threads of one process leave the process as they found it."""
import sys
import threading
import warnings

import numpy as np

from optiprofiler import benchmark, profiles


def search(fun, x0):
    x, best = x0, fun(x0)
    for k in range(20):
        y = x0 * (1 - k / 10)
        value = fun(y)
        if value < best:
            x, best = y, value
    return x


def stay(fun, x0):
    fun(x0)
    return x0


def test_benchmarks_in_threads_take_turns():
    options = dict(plibs=['custom'], n_jobs=1, max_eval_factor=20, max_tol_order=2, score_only=True, silent=True)
    features = ['plain', 'noisy', 'truncated']
    expected = {name: benchmark([search, stay], feature_name=name, **options)[0] for name in features}
    before = sys.stdout, sys.stderr, list(warnings.filters)
    scores = {}

    def run(name):
        scores[name] = benchmark([search, stay], feature_name=name, **options)[0]

    for _ in range(3):
        threads = [threading.Thread(target=run, args=(name,)) for name in features]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        assert sys.stdout is before[0] and sys.stderr is before[1] and list(warnings.filters) == before[2]
        for name in features:
            np.testing.assert_array_equal(scores[name], expected[name])


def test_a_benchmark_inside_a_benchmark_does_not_wait_for_itself():
    options = dict(plibs=['custom'], n_jobs=1, max_eval_factor=5, max_tol_order=1, score_only=True, silent=True)
    inner = []

    def tuned(fun, x0):
        if not inner:
            inner.append(benchmark([search, stay], **options)[0])
        return search(fun, x0)

    benchmark([tuned, stay], **options)
    assert len(inner) == 1


def test_a_waiting_call_says_so(monkeypatch, capfd, tmp_path):
    monkeypatch.setattr(profiles, '_WAITING_NOTICE_SECONDS', 0.1)
    options = dict(plibs=['custom'], n_jobs=1, max_eval_factor=5, max_tol_order=1, draw_hist_plots='none', silent=True, savepath=str(tmp_path))
    threads, inner = [], []

    def calls_benchmark_in_a_new_thread(fun, x0):
        if not threads:
            threads.append(threading.Thread(target=lambda: inner.append(benchmark([search, stay], **options)[0]), name='tuner'))
            threads[0].start()
            threads[0].join(1.0)
            assert not inner
        return search(fun, x0)

    benchmark([calls_benchmark_in_a_new_thread, stay], **options)
    threads[0].join()
    assert len(inner) == 1
    text = ' '.join(capfd.readouterr().out.replace('[WARNING]', '').split())
    assert text.count('A call of benchmark in the thread "tuner" waits for another benchmark of this process') == 1
