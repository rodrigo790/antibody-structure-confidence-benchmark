import numpy as np, unittest
from analysis import align


class GeometryTest(unittest.TestCase):
    def test_translated_and_displaced_loop(self):
        x = np.eye(4, 3)
        y = x + 4
        y[-1, 0] += 2
        mask = np.array([True, True, True, False])
        delta = align(x, y, mask) - y
        np.testing.assert_allclose(delta[:3], 0, atol=1e-8)
        self.assertAlmostEqual(np.linalg.norm(delta[-1]), 2)
