"""CLPT (penalty Kirchhoff constraint) on the curved obstacle-course shells.

The penalty CLPT has only been checked on flat plates. These tests record how it
holds up on singly and doubly curved shells, against the same problems under FSDT,
as the baseline a true Kirchhoff-Love element has to beat:

* MITC4 (Quad4) is free of shear locking with the penalty: CLPT and FSDT agree
  within 1% on all three shells.
* The curved Quad8 locks under the penalty on coarse meshes (its 2 x 2 shear rule is
  not enough at 1000 x the shear stiffness) and is still about 9% stiff on the
  pinched cylinder at 16 x 16.
* Tri3 (MITC3) locks badly under the penalty: 1-16% of the reference on the
  pinched cylinder and hemisphere at 16 x 16, so it is not checked here.
"""

import pytest

from laminate_constitutive_model import CLPTModel, FSDTModel
from shell_fem.verification.shell_benchmarks import PROBLEMS

CURVED = ("scordelis_lo", "pinched_cylinder", "pinched_hemisphere")


@pytest.mark.parametrize("problem", CURVED)
def test_mitc4_clpt_matches_fsdt_on_curved_shells(problem):
    fsdt = PROBLEMS[problem]("quad4", 16, kinematics=FSDTModel()).ratio
    clpt = PROBLEMS[problem]("quad4", 16, kinematics=CLPTModel()).ratio
    assert clpt == pytest.approx(fsdt, rel=0.01)


@pytest.mark.parametrize("problem, lower", [
    ("scordelis_lo", 0.99),
    ("pinched_cylinder", 0.90),   # 0.912: penalty locking that a Kirchhoff-Love element must remove
    ("pinched_hemisphere", 0.97),
])
def test_curved_quad8_clpt_baseline(problem, lower):
    ratio = PROBLEMS[problem]("quad8_curved", 16, kinematics=CLPTModel()).ratio
    assert lower <= ratio <= 1.01


def test_penalty_locks_the_coarse_curved_quad8():
    # 4 x 4 hemisphere: FSDT 0.81, CLPT 0.36 of the reference
    fsdt = PROBLEMS["pinched_hemisphere"]("quad8_curved", 4, kinematics=FSDTModel()).ratio
    clpt = PROBLEMS["pinched_hemisphere"]("quad8_curved", 4, kinematics=CLPTModel()).ratio
    assert clpt < 0.5 * fsdt
