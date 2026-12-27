import importlib.resources
import unittest

import numpy as np
import pytest

from pyxtal import pyxtal
from pyxtal.descriptor import orientation_order

cif_path = importlib.resources.files("pyxtal") / "database" / "cifs"


class TestOrientationOrder(unittest.TestCase):
    def setUp(self):
        self.xtal = pyxtal(molecular=True)
        self.xtal.from_seed(str(cif_path / "aspirin.cif"), molecules=["aspirin"])

    def test_fcc(self):
        # Steinhardt, Nelson, Ronchetti, PRB 28, 784 (1983)
        order = orientation_order(self.xtal)
        order.dists = [
            np.array(
                [
                    [i, j, k]
                    for i in (-1, 0, 1)
                    for j in (-1, 0, 1)
                    for k in (-1, 0, 1)
                    if abs(i) + abs(j) + abs(k) == 2
                ],
                dtype=float,
            )
        ]
        np.testing.assert_allclose(order.get_parameters(), [0.19094, 0.57452], atol=1e-5)

    def test_max_CN(self):
        full = orientation_order(self.xtal)
        cut = orientation_order(self.xtal, max_CN=12)
        assert len(full.dists[0]) == 14
        np.testing.assert_allclose(cut.dists[0], full.dists[0][:12])

        full.dists = [full.dists[0][:12]]
        q = cut.get_parameters()
        assert np.isfinite(q).all()
        np.testing.assert_allclose(q, full.get_parameters())


def test_spherical_image():
    pytest.importorskip("pyshtools")
    xtal = pyxtal(molecular=True)
    xtal.from_seed(str(cif_path / "benzene.cif"), molecules=["benzene"])
    for model in ["molecule", "contact"]:
        sph = xtal.get_spherical_images(model=model, N=2000)
        np.testing.assert_allclose(sph.get_similarity(sph, M=1), 1.0, atol=1e-6)


if __name__ == "__main__":
    unittest.main()
