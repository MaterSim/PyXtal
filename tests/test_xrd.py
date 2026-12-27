# python -m unittest pyxtal/test_all.py
import importlib.util
import os
import unittest

import numpy as np

from pyxtal import pyxtal
from pyxtal.XRD import ATOMIC_SCATTERING_PARAMS, Similarity, check_pxrd_match, mod_pseudo_voigt

def resource_filename(package_name, resource_path):
    package_path = importlib.util.find_spec(package_name).submodule_search_locations[0]
    return os.path.join(package_path, resource_path)

cif_path = resource_filename("pyxtal", "database/cifs/")

class TestPXRD(unittest.TestCase):
    def test_scattering_params_tin_chlorine(self):
        # x-ray factors at sin(theta)/lambda = 0.4 from International Tables (1992)
        for symbol, z, expected in (("Sn", 50, 30.015), ("Cl", 17, 8.179)):
            coeffs = np.array(ATOMIC_SCATTERING_PARAMS[symbol])
            s2 = 0.4**2
            factor = z - 41.78214 * s2 * np.sum(coeffs[:, 0] * np.exp(-coeffs[:, 1] * s2))
            assert abs(factor / expected - 1) < 5e-3

    def test_similarity(self):
        C1 = pyxtal()
        C1.from_random(3, 227, ["C"], [8], sites=[["8a"]])
        xrd1 = C1.get_XRD()
        C2 = C1.subgroup_once(eps=1e-3)
        xrd2 = C1.get_XRD()
        p1 = xrd1.get_profile()
        p2 = xrd2.get_profile()
        s = Similarity(p1, p2, x_range=[15, 90])
        assert 0.9 < s.value < 1.001

        C2.apply_perturbation(1e-3, 1e-3)
        xrd3 = C2.get_XRD()
        xrd3.get_profile()
        s = Similarity(p1, p2, x_range=[15, 90])
        assert 0.95 < s.value < 1.001

    def test_match(self):
        dia = pyxtal()
        dia.from_prototype('diamond')
        xrd = dia.get_XRD()
        pxrd1 = xrd.get_profile(res=0.25, user_kwargs={"FWHM": 0.25})
        assert check_pxrd_match(dia, pxrd1) > 0.8
        sub = dia.subgroup_once(H=141, eps=0.025)
        sub = sub.subgroup_once(H=74, eps=0.01)
        sub = sub.subgroup_once(H=12, eps=0.01)
        assert check_pxrd_match(sub, pxrd1, s_tol=0.7) > 0.7

    def test_mod_pseudo_voigt(self):
        # high-angle side = low-angle side with A -> 1/A and eta_l <-> eta_h
        x = np.linspace(-0.5, 0.5, 101)
        A, eta_h, eta_l = 1.5, 0.3, 0.7
        y1 = mod_pseudo_voigt(x, 0.1, A, eta_h, eta_l, len(x))
        y2 = mod_pseudo_voigt(-x, 0.1, 1 / A, eta_l, eta_h, len(x))
        assert np.allclose(y1, y2)
        # single peak, decreasing on the high-angle side
        assert np.all(np.diff(y1[50:]) < 0)


if __name__ == "__main__":
    unittest.main()
