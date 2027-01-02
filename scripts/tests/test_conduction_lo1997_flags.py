"""Lo et al. 1997 Fig. 2 dot selection without the source PDF or image libraries."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from conduction_lo1997_flags import flag_dots


class LoFlagsTest(unittest.TestCase):
    def test_below_floor_dot_cannot_veto_tracked_point_at_055_v(self):
        tracked = (320.2, 727.0, 7.074e-8)
        other = (321.5, 765.5, 1.686e-8)
        self.assertEqual(list(flag_dots("29", tracked, [other])), [(*tracked, "ok")])

    def test_two_dots_above_floor_at_060_v_are_excluded(self):
        tracked = (332.3, 709.5, 1.360e-7)
        other = (334.5, 725.5, 7.480e-8)
        self.assertEqual(
            list(flag_dots("29", tracked, [other])),
            [(*tracked, "double"), (*other, "double-second")],
        )

    def test_same_inclusive_floor_for_both_dots(self):
        tracked = (1, 2, 1e-7)
        for j, flag, pair in [(2.99e-8, "floor", "ok"), (3e-8, "ok", "double")]:
            dot = (1, 3, j)
            self.assertEqual(next(flag_dots("29", dot, []))[-1], flag)
            self.assertEqual(next(flag_dots("29", tracked, [dot]))[-1], pair)


if __name__ == "__main__":
    unittest.main()
