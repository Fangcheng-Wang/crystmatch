"""Run with python -m unittest discover -s tests."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import crystmatch as cm
from crystmatch.enumeration import Constraint, optimize_pct_local


identity = np.array([np.eye(3)] * 3, dtype=int)
pair = np.eye(3), np.array(['C', 'O']), np.array([[0.,0.,0.], [.25,.25,.25]])


class TestCrystmatch(unittest.TestCase):
    def test_standardize_imt_tied_rotations(self):
        eye = np.eye(3, dtype=int)
        group = np.array([eye, [[0,1,0], [1,0,0], [0,0,-1]]])

        def standard(h):
            return cm.standardize_imt((h, h, eye), group, group)

        # The rotation exchanges the first two axes but preserves the third.
        first = standard(np.diag([4,1,1]))
        np.testing.assert_array_equal(first, standard(np.diag([1,4,1])))
        self.assertFalse(np.array_equal(first, standard(np.diag([1,1,4]))))

    def test_quarter_translation(self):
        x = np.zeros((4,3))
        x[:,0] = np.arange(4) / 4
        a = np.diag([4.,1.1,1.2]), np.repeat('C', 4), x
        b = a[0], a[1], x + [.25,0,0]
        self.assertEqual(len(cm.primitive_shuffle(*cm.cryst_to_csm(a,b))[1]), 1)
        b[2][0,1] += 1
        self.assertEqual(len(cm.primitive_shuffle(*cm.cryst_to_csm(a,b))[1]), 4)

    def test_usp(self):
        slm = identity.copy()
        slm[2,0,1] = 1
        a, b1, b2 = cm.csm_to_cryst(pair, pair, slm, np.arange(2), np.zeros((3,2), int), orientation='uspfixed')
        for b in (b1,b2):
            f = b[0].T @ np.linalg.inv(a[0].T)
            self.assertLess(np.linalg.svd(f - np.eye(3), compute_uv=False)[1], 1e-12)

    def test_lll_and_npz(self):
        c = np.array([[1.,.49,0], [0,1,10], [0,0,1]])
        cell, q = cm.lll_reduce(c)
        np.testing.assert_allclose(cell, c @ q)
        np.testing.assert_allclose(cell[:,2], [.1,0,1])
        a = c.T, pair[1], pair[2]
        p = np.arange(2)
        ks = np.array([[0,0], [0,0], [0,1]])
        pct = cm.zip_pct(p,ks)
        table = cm.Table(np.zeros((1,1)), ['csm_id'])
        with TemporaryDirectory() as folder:
            path = Path(folder)/'test.npz'
            cm.save_npz(path, a, a, identity[None], np.array([0]), [cm.NPZ_ARR_COMMENT, pct[None]], table)
            with np.load(path, allow_pickle=True) as data:
                self.assertEqual(data['crystmatch_version'].item(), cm.__version__)
                np.testing.assert_array_equal(data['q_sup'][0], cm.lll_reduce(c, legacy=True)[1])
                old = {k:data[k] for k in data.files if k not in ('crystmatch_version','q_sup')}
            # A 2.1.4 reader interprets the stored integer images in the old basis.
            np.testing.assert_allclose(c @ cm.lll_reduce(c, legacy=True)[1] @ old['arr_1'][0,:,1:].T, cell @ ks)
            np.testing.assert_array_equal(cm.load_npz(path, verbose=False)[4][1][0], pct)
            np.savez(path, **old)
            np.testing.assert_array_equal(cm.load_npz(path, verbose=False)[4][1][0], pct)

    def test_disconnected_solutions(self):
        a = np.eye(3), np.array(['Ag','Al','C','O']), np.arange(12).reshape(4,3)/13.
        b = a[0], a[1], a[2].copy()
        b[2][2:,0] += .49
        for shift in (0,-1):
            seed = np.zeros((3,4), int)
            seed[0,2:] = shift
            found = cm.pct_fill(a, b, identity, .26, np.arange(4), seed)
            self.assertEqual(len(found), 2)
            self.assertEqual(set(found[:,0,2]), {0,-1})

    def test_integer_images(self):
        x = np.array([[0,0,0,-2,0,-1]])
        y = np.array([[0,0,0,0,0,1]])
        np.testing.assert_array_equal(cm.setdiff2d(x,y), x)
        self.assertEqual(len(cm.setdiff2d(x, np.vstack([x,y]))), 0)
        for cutoff, n in ((.5,7), (1.2,57)):
            self.assertEqual(len(cm.pct_fill(pair, pair, identity, cutoff, np.arange(2))), n)
        one = pair[0], pair[1][:1], pair[2][:1]
        np.testing.assert_array_equal(cm.pct_fill(one, one, identity, 0., np.array([0])), np.zeros((1,3,1), int))
        with self.assertRaises(ValueError):
            cm.pct_fill(one, one, identity, .1, np.array([1]))
        with self.assertRaises(ValueError):
            cm.pct_fill(one, one, identity, .1, np.array([0]), np.zeros((1,3), int))

    def test_single_species_rmsd(self):
        # Equal explicit weights exercise the general weighted assignment.
        rng = np.random.default_rng(71)
        for n in (1, 4, 16):
            species = np.repeat('C', n)
            a = rng.normal(size=(n, 3)).T
            b = rng.normal(size=(3, n))
            cell = np.array([[4., .6, .2], [0., 3., -.4], [0., 0., 2.]])
            for solve, args in ((cm.optimize_pct_fixed, ()), (optimize_pct_local, (a[:, 0]-b[:, 0],))):
                got = solve(cell, species, a, b, *args)
                ref = solve(cell, species, a, b, *args, weight_func={'C': 1.})
                self.assertAlmostEqual(got[0], ref[0], places=13)
                np.testing.assert_array_equal(got[1], ref[1])
                np.testing.assert_array_equal(got[2], ref[2])
                if args:
                    np.testing.assert_allclose(got[3], ref[3], atol=1e-14)

    def test_single_species_image_ties_and_constraints(self):
        cell, species = np.eye(3), np.repeat('C', 2)
        a = np.zeros((3, 2))
        b = np.array([[.5, 1.5], [0., 0.], [0., 0.]])
        distance, p, ks = cm.optimize_pct_fixed(cell, species, a, b)
        self.assertEqual(distance, .5)
        np.testing.assert_array_equal(p, [0, 1])
        np.testing.assert_array_equal(ks, [[-1, -2], [0, 0], [0, 0]])
        _, p, _ = cm.optimize_pct_fixed(cell, species, a, b, Constraint(set(), {(0, 0)}))
        np.testing.assert_array_equal(p, [1, 0])

    def test_invalid_constraints_and_empty_branches(self):
        c, species, x = pair
        for enforce, prevent in [({(0,1),(1,0)},set()), ({(0,0)},{(0,0)}), ({(0,0),(0,1)},set()),
                                 ({(0,0),(1,0)},set()), ({(-1,-1)},set()), (set(),{(.5,0)}), (set(),{(0,0)})]:
            with self.assertRaises(ValueError):
                cm.optimize_pct_fixed(c, species, x.T, x.T, Constraint(enforce,prevent))
        pcts, ds = cm.enumerate_pct(pair, pair, identity, .01, t_grid=4, verbose=0)
        self.assertEqual(len(pcts), 1)
        np.testing.assert_allclose(ds, 0., atol=1e-12)

    def test_poscar_scale(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/'POSCAR'
            for mode in ('Direct','Cartesian'):
                for scale in (2,-8):
                    path.write_text(f'C\n{scale}\n1 0 0\n0 1 0\n0 0 1\nC\n1\n{mode}\n.25 .25 .25\n')
                    cell, _, positions = cm.load_poscar(path, to_primitive=False, verbose=False)
                    np.testing.assert_allclose(positions @ cell, .5)
