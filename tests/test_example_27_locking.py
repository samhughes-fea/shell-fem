"""Example 27's locking figure runs its three curved shells, whatever else ``LOCKING_PROBLEMS`` holds.

The curvature matrix added a flat plate and two hyperboloids to ``LOCKING_PROBLEMS``, for which
the figure has no title and no axes, and the example stopped with a KeyError (bug log EX-003).
"""

import importlib
import sys
from pathlib import Path

import pytest

pytest.importorskip("matplotlib")

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture
def example(monkeypatch):
    monkeypatch.syspath_prepend(str(EXAMPLES))
    monkeypatch.syspath_prepend(str(EXAMPLES / "27_shell_obstacle_course"))
    yield importlib.import_module("shell_obstacle_course")
    sys.modules.pop("shell_obstacle_course", None)


def test_the_locking_figure_draws_the_three_curved_shells(example, monkeypatch):
    from shell_fem.verification.shell_benchmarks import LockingPoint

    solved, saved = [], []

    def sweep(problem, element, n, **options):  # stands in for the solves, which take minutes
        solved.append(problem)
        return [LockingPoint(problem, element, n, slenderness, 1.0, 1.0) for slenderness in example.SLENDERNESS]

    monkeypatch.setattr(example, "locking_sweep", sweep)
    monkeypatch.setattr(example, "save", lambda fig, *_: saved.append([ax.get_title(loc="left") for ax in fig.axes]))
    example.locking()
    assert list(dict.fromkeys(solved)) == ["scordelis_lo", "pinched_cylinder", "pinched_hemisphere"]
    assert saved == [["Scordelis-Lo roof, 8 x 8", "Pinched cylinder, 8 x 8", "Pinched hemisphere, 8 x 8"]]
