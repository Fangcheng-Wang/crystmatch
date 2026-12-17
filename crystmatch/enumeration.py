# Copyright (C) 2024 Fangcheng Wang
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# SPDX-License-Identifier: GPL-3.0-or-later

"""Enumerate SLMs and CSMs."""

from itertools import product
from .utilities import *

__all__ = ["strain_energy_func", "standardize_imt", "enumerate_imt", "optimize_pct", "optimize_pct_fixed",
            "pct_fill", "murty_split", "cong_permutations", "enumerate_pct", "optimize_ct", "optimize_ct_fixed",
            "enumerate_rep_csm", "enumerate_all_csm"]

np.set_printoptions(suppress=True)
Constraint = namedtuple("Constraint", ["enforce", "prevent"])
IMPOSSIBLE_DISTANCE = 1e10
DELTA_K = np.mgrid[-1:1,-1:1,-1:1].reshape(3,1,1,-1)

def _sigma_weight(sigma: NDArray[np.float64]) -> NDArray[np.float64]:
    """Return the weight of a given (3,) array of singular values, which is proportional to the standard measure on R^9 
    """
    return np.abs(np.diff((np.array(sigma)[...,[[0,1,2],[1,2,0]]])**2, axis=-2).squeeze(axis=-2)).prod(axis=-1)

def strain_energy_func(
    elasticA: NDArray[np.float64],
    elasticB: NDArray[np.float64]
) -> Callable[[NDArray[np.float64], bool, NDArray[np.float64], NDArray[np.float64]], float]:
    """Return the strain energy density function.
    
    Parameters
    ----------
    elasticA, elasticB : (3, 3, 3, 3) arrays
        The rank-4 elastic tensors of the initial and final crystal structures, respectively.
    
    Returns
    -------
    strain : Callable
        A function that takes a deformation gradient `s` and returns the strain energy density.
    """
    if elasticA.shape != (3,3,3,3) or elasticB.shape != (3,3,3,3):
        raise ValueError("elasticA and elasticB must be (3,3,3,3) arrays")
    def strain(s, return_quadratic_form=False, u=None, vt=None):
        if return_quadratic_form:
            if u is None or vt is None: raise ValueError("u and v must be provided if return_quadratic_form is True")
            return 1/8 * (np.einsum('ijkl,mi,mj,nk,nl->mn', elasticA, vt, vt, vt, vt)
                        + np.einsum('ijkl,im,jm,kn,ln->mn', elasticB, u, u, u, u))
        else:
            s = np.array(s)
            u, sigma, vt = la.svd(s, compute_uv=True)
            return 1/2 * (np.einsum('ijkl,...mi,...mj,...nk,...nl,...m,...n->...', elasticA, vt, vt, vt, vt, sigma**0.5 - 1, sigma**0.5 - 1)
                        + np.einsum('ijkl,...im,...jm,...kn,...ln,...m,...n->...', elasticB, u, u, u, u, sigma**-0.5 - 1, sigma**-0.5 - 1))
    return strain

def _cube_to_so3(vec):
    """Map a vector in [0,1)^3 to SO(3), preserving the uniformity of distribution.
    """
    q0 = np.sqrt(1 - vec[0]) * np.sin(2 * np.pi * vec[1])
    q1 = np.sqrt(1 - vec[0]) * np.cos(2 * np.pi * vec[1])
    q2 = np.sqrt(vec[0]) * np.sin(2 * np.pi * vec[2])
    q3 = np.sqrt(vec[0]) * np.cos(2 * np.pi * vec[2])
    return Rotation.from_quat([q0,q1,q2,q3]).as_matrix()

def enumerate_imt(
    crystA: Cryst,
    crystB: Cryst,
    mu: int,
    max_strain: float,
    strain: Callable[[NDArray[np.float64], bool, NDArray[np.float64], NDArray[np.float64]], float] = rmss,
    tol: float = 1e-3,
    max_iter: int = 1000,
    verbose: int = 1
) -> NDArray[np.int32]:
    """Enumerate noncongruent SLMs of multiplicity `mu` with `strain <= max_strain`.

    Parameters
    ----------
    crystA : Cryst
        The initial crystal structure, usually obtained by `load_poscar`.
    crystB : Cryst
        The final crystal structure, usually obtained by `load_poscar`.
    mu : int
        The multiplicity of SLMs to enumerate.
    max_strain : float
        The maximum allowed value of `strain`, e.g. RMSS when `strain=rmss`.
    strain : Callable, optional
        How to quantify the strain, usually `rmss` or obtained via `strain_energy_func()`.
    tol : float, optional
        The tolerance for determining the pure rotation group of the crystal structures.
    max_iter : int, optional
        The initial maximum number of consecutive iterations without finding any new
        SLMs. This limit may be increased adaptively during the search.
    verbose : int, optional
        The level of verbosity.
    
    Returns
    -------
    slmlist : (N, 3, 3, 3) array of ints
        The IMTs enumerated, where N is the number of noncongruent IMTs found.
    """
    cA = crystA[0].T
    cB = crystB[0].T
    zA = crystA[2].shape[0]
    zB = crystB[2].shape[0]
    hA = all_hnfs(np.lcm(zA,zB) // zA * mu)
    hB = all_hnfs(np.lcm(zA,zB) // zB * mu)
    hA_inv = la.inv(hA)
    hB_inv = la.inv(hB)
    gA = get_pure_rotation(crystA, tol=tol)
    gB = get_pure_rotation(crystB, tol=tol)
    
    sobol6 = Sobol(6)
    if verbose >= 1:
        progress_bar = tqdm(total=max_iter, position=0, desc=f"\tμ={mu:d}", ncols=60, mininterval=0.5,
                            bar_format=f'{{desc}}: {{percentage:3.0f}}% |{{bar}}| [elapsed {{elapsed:5s}}, remaining {{remaining:5s}}]')
    slmlist = np.array([], dtype=int).reshape(-1,3,3,3)
    it = 0
    
    while it < max_iter:
        # generate a random `s0`
        rand6 = sobol6.random(1)
        u = _cube_to_so3(rand6[0,0:3])
        vt = _cube_to_so3(rand6[0,3:6])
        if strain == rmss: quad_form = np.eye(3) / (3 * max_strain**2)
        else: quad_form = strain(None, return_quadratic_form=True, u=u, vt=vt) / (max_strain * 1.0)
        # sampling `sigma - 1` in {x|quad_form(x,x)<1}
        size = 1000
        vec = np.random.normal(size=(size,3))
        mesh_ball = (np.random.uniform(low=0, high=1, size=size)**(1/3) / la.norm(vec, axis=1)).reshape(-1,1) * vec
        l = la.cholesky(quad_form)
        mesh_sigma = 1 + np.einsum('ij,kj->ki', la.inv(l.T), mesh_ball)
        max_weight = _sigma_weight(mesh_sigma).max()
        sigma0 = None
        while sigma0 is None:
            temp = mesh_sigma[np.random.randint(mesh_sigma.shape[0])]
            if np.random.rand() > _sigma_weight(temp) / max_weight: sigma0 = temp
        s0 = np.einsum('ij,j,jk->ik', u, sigma0, vt)
        
        # Round `s0`s to nearest integer matrix triplets
        q = np.transpose(np.dot(np.dot(hB_inv, la.inv(cB) @ s0 @ cA), hA), axes=(2,0,1,3)).round().astype(int)
        # Check determinants of `q`
        index1 = la.det(q.reshape(-1,3,3)).round().astype(int) == 1
        index1 = np.nonzero(index1)[0]
        index1 = np.unravel_index(index1, (hA.shape[0], hB.shape[0]))
        # Check strains
        index2 = np.nonzero(strain(cB @ hB[index1[1]] @ q[index1] @ hA_inv[index1[0]] @ la.inv(cA)) <= max_strain)[0]
        
        for i in index2:
            slm = (hA[index1[0][i]], hB[index1[1][i]], q[index1[0][i], index1[1][i]])
            slm = np.array(standardize_imt(slm, gA, gB), dtype=int)
            if not (slm == slmlist).all(axis=(1,2,3)).any():
                slmlist = np.concatenate((slmlist, slm.reshape(-1,3,3,3)))
                if it >= max_iter / 10: max_iter *= 2          # current max_iter is not safe.
                it = 0
                if verbose >= 1:
                    progress_bar.total = max_iter
                    progress_bar.n = 0
                    progress_bar.last_print_n = 0
                    progress_bar.refresh()
        it = it + 1
        if verbose >= 1: progress_bar.update(1)
    if verbose >= 1: progress_bar.close()
    return np.array(slmlist, dtype=int)

class _NoAssignment(ValueError):
    """A valid Murty node with no feasible permutation."""

def _punishment_matrix(z, prevent, l=2.0):
    """The punishment matrix for the given permutation constraint.
    """
    m = np.zeros((z,z))
    if not prevent: return m
    prevent_arr = np.array(list(prevent), dtype=int).reshape(-1,2)
    m[prevent_arr[:,0],prevent_arr[:,1]] = IMPOSSIBLE_DISTANCE**l
    return m

def optimize_pct_fixed(
    c: NDArray[np.float64],
    species: NDArray[np.str_],
    pA: NDArray[np.float64],
    pB: NDArray[np.float64],
    constraint: Constraint = Constraint(set(),set()),
    weight_func: Optional[Dict[str, float]] = None,
    l: float = 2.0
) -> tuple[float, NDArray[np.int32], NDArray[np.int32]]:
    """Minimize the shuffle distance with variable PCT and fixed overall translation.
    
    Parameters
    ----------
    c : (3, 3) array
        The base matrix of the shuffle lattice.
    species : (Z, ) array of str
        The species of each atom.
    pA, pB : (3, Z) array
        The fractional coordinates of the atoms in the initial and final structures, respectively.
    constraint : Constraint, optional
        Import `Constraint` from `crystmatch.enumeration`. Its `enforce` and `prevent` sets
        contain zero-based pairs `(i, j)` requiring or forbidding `p[i] == j`, respectively.
    weight_func : dict, optional
        The weight function, with keys as atomic species. If None, all atoms have the same weight.
    l : float, optional
        The l-norm to be used for distance calculation, must not be less than 1.

    Returns
    -------
    d_hat : float
        The least shuffle distance.
    p : (Z, ) array of ints
        The permutation part of the PCT with the least shuffle distance.
    ks : (3, Z) array of ints
        The class-wise translation part of the PCT with the least shuffle distance.

    Raises
    ------
    ValueError
        If the constraint is invalid or no species-preserving permutation satisfies it.
    """
    z = len(species)
    if pA.shape != (3,z) or pB.shape != (3,z): raise ValueError("Atom numbers do not match.")
    if (z and not constraint.enforce and not constraint.prevent and not weight_func
            and l == 2.0 and np.all(species == species[0])):
        # One species, no constraints: the full matrix is one assignment block.
        # Keep the same eight images and tie order, but only look up the
        # minimizing image for the Z pairs selected by the assignment.
        diff = pB[:, None, :] - pA[:, :, None]
        images = (diff % 1.0)[..., None] + DELTA_K
        cart = c @ images.reshape(3, -1)
        squared = (cart**2).sum(axis=0).reshape(z, z, 8)
        cost = squared.min(axis=2)
        rows, p = linear_sum_assignment(cost)
        if cost[rows, p].sum() >= IMPOSSIBLE_DISTANCE**2:
            raise _NoAssignment("No permutation satisfies the assignment constraints.")
        image = squared[rows, p].argmin(axis=1)
        ks = DELTA_K[:, 0, 0, image] - np.floor(diff[:, rows, p]).astype(int)
        return pct_distance(c, pA, pB, p, ks, min_t0=False), p, ks

    for i, j in constraint.enforce | constraint.prevent:
        if any(not isinstance(k, (int, np.integer)) or isinstance(k, bool) or not 0 <= k < z for k in (i,j)):
            raise ValueError("Constraint indices must be integers between 0 and Z-1.")
    if constraint.enforce & constraint.prevent: raise ValueError("An assignment cannot be both enforced and forbidden.")
    weights = [weight_func[s] for s in species] if weight_func else None
    
    p = np.ones(z, dtype=int) * z
    where_kij = np.ones((z,z), dtype=int) * z
    enforce = np.array(list(constraint.enforce), dtype=int).reshape(-1,2)
    if enforce.shape[0] > 0:
        rows, cols = enforce.T
        if len(set(rows)) != len(rows) or len(set(cols)) != len(cols):
            raise ValueError("Enforced assignments must be one-to-one.")
        if (species[rows] != species[cols]).any():
            raise ValueError("Enforced assignments must preserve atomic species.")
        p[rows] = cols
        diff_frac = (pB[:,enforce[:,1]] - pA[:,enforce[:,0]]).reshape(3,-1,1) % 1.0 + DELTA_K.reshape(3,1,8)
        norm_square = np.sum(np.tensordot(c, diff_frac, axes=(1,0))**2, axis=0)
        where_kij[enforce[:,0], enforce[:,1]] = np.argmin(norm_square, axis=1)
    punish = _punishment_matrix(z, constraint.prevent, l=l)
    
    for s in np.unique(species):
        row_ind = species == s
        row_ind[enforce[:,0]] = False
        if not row_ind.any(): continue      # all assignments of species s are enforced
        zz = np.sum(row_ind)
        col_ind = species == s
        col_ind[enforce[:,1]] = False
        diff_frac = (pB[:,col_ind].reshape(3,1,-1,1) - pA[:,row_ind].reshape(3,-1,1,1)) % 1.0 + DELTA_K
        norm_square = np.sum(np.tensordot(c, diff_frac, axes=(1,0))**2, axis=0)
        where_kij[np.ix_(row_ind, col_ind)] = np.argmin(norm_square, axis=2)
        cost_matrix = np.min(norm_square, axis=2) ** (l/2) + punish[np.ix_(row_ind, col_ind)]
        result = linear_sum_assignment(cost_matrix)[1]
        if cost_matrix[np.arange(zz),result].sum() >= IMPOSSIBLE_DISTANCE**l:         # all assignments of species s are prevented
            raise _NoAssignment("No permutation satisfies the assignment constraints.")
        p[row_ind] = np.nonzero(col_ind)[0][result]
        
    ks = (-np.floor(pB[:,p] - pA) + DELTA_K[:,0,0,where_kij[np.arange(z),p]]).round().astype(int)
    d = pct_distance(c, pA, pB, p, ks, weights=weights, l=l, min_t0=False)
    return d, p, ks

def optimize_pct_local(c, species, pA, pB, t, constraint=Constraint(set(),set()), weight_func=None, l=2.0):
    """
    """
    t0 = t.reshape(3,1)
    n_iter = 0
    weights = [weight_func[s] for s in species] if weight_func else None
    while True:
        n_iter += 1
        dh, p, ks = optimize_pct_fixed(c, species, pA, pB+t0, constraint=constraint, weight_func=weight_func, l=l)
        d, t0 = pct_distance(c, pA, pB, p, ks, weights=weights, l=l, return_t0=True)
        if dh - d < 1e-4: break
        if n_iter > 100: raise RecursionError("PCT optimization failed to converge. Please report this bug to wfc@pku.edu.cn.")
    return d, p, ks, t0

def optimize_pct(crystA, crystB, slm, constraint=Constraint(set(),set()), weight_func=None, l=2.0, t_grid=64):
    """Minimize the shuffle distance with variable PCT and overall translation.
    
    Parameters
    ----------
    crystA : cryst
        The initial crystal structure, usually obtained by `load_poscar`.
    crystB : cryst
        The final crystal structure, usually obtained by `load_poscar`.
    slm : slm
        The SLM, represented by a triplet of integer matrices like `(hA, hB, q)`.
    constraint : Constraint, optional
        The permutation constraint described in `optimize_pct_fixed`.
    weight_func : dict, optional
        The weight function, with keys as atomic species. If None, all atoms have the same weight.
    l : float, optional
        The l-norm to be used for distance calculation, must not be less than 1.
    t_grid : int, optional
        The number of Sobol-sequence trial translations used to initialize the optimization.

    Returns
    -------
    d : float
        The least shuffle distance found.
    p : (Z, ) array of ints
        The permutation part of the optimal PCT.
    ks : (3, Z) array of ints
        The class-wise translation part of the optimal PCT.
    t0 : (3, 1) array
        The optimal overall translation of the final structure.
    """
    crystA_sup, crystB_sup, c_sup_half, mA, mB = create_common_supercell(crystA, crystB, slm)
    f = frac_cell(mA, mB)
    species = crystA_sup[1]
    pA_sup = crystA_sup[2].T
    pB_sup = crystB_sup[2].T
    reslist = [optimize_pct_local(c_sup_half, species, pA_sup, pB_sup, t, constraint=constraint, weight_func=weight_func, l=l)
                for t in Sobol(3).random(t_grid) @ f.T]
    ind = np.argmin([res[0] for res in reslist])
    d, p, ks, t0 = reslist[ind]
    return d, p, ks, t0

def pct_fill(crystA, crystB, slm, max_d, p, ks0=None, weight_func=None, l=2.0, warning_threshold=5000):
    """Enumerate all class-wise translations for a fixed permutation below a distance cutoff.

    Parameters
    ----------
    crystA, crystB : cryst
        The initial and final crystal structures.
    slm : slm
        The SLM of the CSM.
    max_d : float
        The maximum allowed shuffle distance.
    p : (Z, ) array of ints
        The fixed permutation part of the PCT.
    ks0 : (3, Z) array of ints, optional
        A known valid translation. Fix the first column to that of `ks0`, or
        to zero if omitted, to remove the common integer translation.
    weight_func : dict, optional
        The weight function, with keys as atomic species. If None, all atoms have the same weight.
    l : float, optional
        The l-norm to be used for distance calculation.
    warning_threshold : int, optional
        Threshold above which a warning about the number of valid PCTs is printed.

    Returns
    -------
    valid : (N, 3, Z) array of ints
        All class-wise translations `ks` such that the PCT `(p, ks)` has shuffle
        distance not larger than `max_d`.

    Raises
    ------
    ValueError
        If `p` is not a species-preserving permutation, `ks0` is invalid or exceeds
        the cutoff, or the numeric inputs violate `max_d >= 0`, `l >= 1` or positive
        atomic weights. The cutoff, norm and weights must be finite.
    """
    crystA_sup, crystB_sup, c, _, _ = create_common_supercell(crystA, crystB, slm)
    species = crystA_sup[1]
    z = len(species)
    p = np.asarray(p)
    if not z or p.shape != (z,) or p.dtype.kind not in 'iu' or not np.array_equal(np.sort(p), np.arange(z)):
        raise ValueError("'p' must be a permutation of the integers from 0 to Z-1.")
    if not (crystB_sup[1][p] == species).all(): raise ValueError("Permutation does not preserve atomic species.")
    if not np.isfinite(max_d) or max_d < 0: raise ValueError("'max_d' must be finite and nonnegative.")
    if not np.isfinite(l) or l < 1: raise ValueError("The norm must be finite and at least 1.")
    weights = np.array([weight_func[s] for s in species], dtype=float) if weight_func is not None else np.ones(z)
    if not np.isfinite(weights).all() or (weights <= 0).any(): raise ValueError("Atomic weights must be finite and positive.")
    weights /= weights.sum()

    pA, pB = crystA_sup[2].T, crystB_sup[2].T
    vs = pB[:,p] - pA
    ks = np.zeros((3,z), dtype=int)
    tol = 1e-12 * max(1, max_d)
    if ks0 is not None:
        ks0 = np.asarray(ks0)
        if ks0.shape != (3,z) or ks0.dtype.kind not in 'iu': raise ValueError("'ks0' must be a (3,Z) integer array.")
        if pct_distance(c, pA, pB, p, ks0, weights=weights, l=l) > max_d + tol:
            raise ValueError("The shuffle distance of the given PCT already exceeds max_d.")
        ks[:,0] = ks0[:,0]

    # A bound on the weighted l-norm also bounds the RMSD. For l < 2
    # the largest possible ratio is reached at the least weighted atom.
    limit = (max_d + tol) ** 2
    if l < 2: limit *= weights.min() ** (1 - 2/l)
    inv_norm = la.norm(la.inv(c), axis=1)
    valid = []

    def extend(i, W, mean, S):
        # W, mean and S are the weight, fractional mean and Cartesian
        # weighted sum of squared deviations of atoms 0, ..., i-1.
        nonlocal warning_threshold
        if i == z:
            if l != 2 and pct_distance(c, pA, pB, p, ks, weights=weights, l=l) > max_d + tol: return
            if ks0 is not None and np.array_equal(ks, ks0): valid.insert(0, ks.copy())
            else: valid.append(ks.copy())
            if len(valid) > warning_threshold:
                print(f"\nWarning: Already filled {len(valid)} PCTs. Consider a smaller 'max_d'.")
                warning_threshold *= 4
            return

        # Adding atom i increases S by W*w/(W+w) times the squared distance
        # to the previous mean. Bound each fractional component of that ball.
        w = weights[i]
        factor = W * w / (W + w)
        center = mean - vs[:,i]
        radius = np.sqrt((limit - S) / factor) * inv_norm
        lo = np.ceil(center - radius - 1e-12).astype(int)
        hi = np.floor(center + radius + 1e-12).astype(int)
        for k in product(*(range(a,b+1) for a,b in zip(lo,hi))):
            delta = k - center
            r = c @ delta
            S1 = S + factor * (r @ r)
            if S1 > limit: continue
            ks[:,i] = k
            extend(i+1, W+w, mean + w/(W+w) * delta, S1)

    extend(1, weights[0], vs[:,0] + ks[:,0], 0.)
    return np.array(valid, dtype=int).reshape(-1,3,z)

def is_compatible(p, constraint):
    """
    """
    enforce = np.array(list(constraint.enforce), dtype=int).reshape(-1,2)
    prevent = np.array(list(constraint.prevent), dtype=int).reshape(-1,2)
    return (p[enforce[:,0]] == enforce[:,1]).all() and (p[prevent[:,0]] != prevent[:,1]).all()

def murty_split(node, p):
    """Split a Murty node into child constraints after accepting one permutation.

    Parameters
    ----------
    node : Constraint
        The current Murty node, containing enforced and forbidden assignments.
    p : (Z, ) array_like of ints
        A permutation compatible with `node`.

    Returns
    -------
    new_nodes : list of Constraint
        Child nodes produced by successively enforcing earlier assignments in `p`
        and forbidding the next one.
    """
    if not is_compatible(p, node): raise ValueError("The given permutation is not compatible with the given node.")
    new_nodes = []
    tuples = [(i,int(p[i])) for i in range(len(p))]
    for i in range(len(p) - 1):
        enforce = node.enforce | set(tuples[:i])
        prevent = node.prevent | {tuples[i]}
        if len({e[0] for e in enforce}) != len(enforce): continue       # conflict enforces in crystA
        if len({e[1] for e in enforce}) != len(enforce): continue       # conflict enforces in crystB
        if enforce & prevent: continue                                  # conflict enforce and prevent
        new_nodes.append(Constraint(enforce, prevent))
    return new_nodes

def cong_permutations(p, crystA, crystB, slm):
    """Return permutations congruent to `p` under common supercell translations.

    Parameters
    ----------
    p : (Z, ) array_like of ints
        The reference permutation.
    crystA, crystB : cryst
        The initial and final crystal structures.
    slm : slm
        The SLM defining the common supercell.

    Returns
    -------
    plist : (N, Z) array of ints
        The unique permutations congruent to `p`.
    """
    crystA_sup, crystB_sup, _, mA, mB = create_common_supercell(crystA, crystB, slm)
    pA_sup = crystA_sup[2].T
    pB_sup = crystB_sup[2].T
    tA = la.inv(mA) @ int_vec_inside(mA)
    tB = la.inv(mB) @ int_vec_inside(mB)
    lA = [np.nonzero((((pA_sup.reshape(3,1,-1) + tA[:,i].reshape(3,1,1) - pA_sup.reshape(3,-1,1))
                        .round(7) % 1.0) == 0).all(axis=0))[1] for i in range(tA.shape[1])]
    lB = [np.nonzero((((pB_sup.reshape(3,1,-1) + tB[:,j].reshape(3,1,1) - pB_sup.reshape(3,-1,1))
                        .round(7) % 1.0) == 0).all(axis=0))[1] for j in range(tB.shape[1])]
    return np.unique([kB[p[kA]] for kA in lA for kB in lB], axis=0)

def enumerate_pct(crystA, crystB, slm, max_d, weight_func=None, l=2.0, t_grid=16, non_cong=True, verbose=1, warning_threshold=5000):
    """Enumerate PCTs for a fixed SLM with shuffle distance below a cutoff.

    Parameters
    ----------
    crystA, crystB : cryst
        The initial and final crystal structures.
    slm : slm
        The SLM whose compatible PCTs are to be enumerated.
    max_d : float
        The maximum allowed shuffle distance.
    weight_func : dict, optional
        The weight function, with keys as atomic species. If None, all atoms have the same weight.
    l : float, optional
        The l-norm to be used for distance calculation.
    t_grid : int, optional
        The number of Sobol-sequence trial translations used in local optimization.
    non_cong : bool, optional
        If True, discard PCTs related by congruent permutations during the Murty search.
    verbose : int, optional
        The level of verbosity.
    warning_threshold : int, optional
        Threshold above which a warning about too many valid PCTs is printed during filling.

    Returns
    -------
    pctlist : (N, Z, 4) array of ints
        The enumerated PCTs encoded by `zip_pct`.
    dlist : (N,) array of floats
        The shuffle distances corresponding to `pctlist`.
    """
    crystA_sup, crystB_sup, c_sup_half, mA, mB = create_common_supercell(crystA, crystB, slm)
    f = frac_cell(mA, mB)
    species = crystA_sup[1]
    weights = [weight_func[s] for s in species] if weight_func else None
    pA_sup = crystA_sup[2].T
    pB_sup = crystB_sup[2].T

    if verbose >= 1:
        print(f"Enumerating bottom PCTs with d <= {max_d:.4f} ...")
        prob_solved = 0
        prob_total = 1
        progress_bar = tqdm(total=prob_total, position=prob_solved, desc="\tnodes", ncols=50, mininterval=0.5,
                            bar_format=f'{{desc}}: {{n_fmt:>2s}}/{{total_fmt:>2s}} |{{bar}}| [elapsed {{elapsed:5s}}]')
    bottom_pcts = []
    node_stack = [Constraint(set(),set())]
    split_stack = []
    sobol3 = Sobol(3)
    while node_stack:
        node = node_stack.pop(0)
        split = False
        for i, p in enumerate(split_stack):
            if is_compatible(p, node):
                split = True
                for new_node in murty_split(node, p):
                    node_stack.append(new_node)
                    if verbose >= 1: prob_total += 1
                split_stack.pop(i)
                break
        if not split:
            for t in sobol3.random(t_grid) @ f.T:
                try:
                    d, p, ks, _ = optimize_pct_local(c_sup_half, species, pA_sup, pB_sup, t, constraint=node, weight_func=weight_func, l=l)
                except _NoAssignment:
                    break       # This Murty branch is empty for every overall translation.
                if d <= max_d:
                    bottom_pcts.append(zip_pct(p, ks))
                    for new_node in murty_split(node, p):
                        node_stack.append(new_node)
                        if verbose >= 1: prob_total += 1
                    if non_cong:
                        for p_cong in cong_permutations(p, crystA, crystB, slm):
                            split_stack.append(p_cong)
                    break
        if verbose >= 1:
            prob_solved += 1
            progress_bar.total = prob_total
            progress_bar.n = prob_solved
            progress_bar.last_print_n = prob_solved
            progress_bar.refresh()
    if verbose >= 1:
        progress_bar.close()
        print(f"\tFound {len(bottom_pcts)} {'noncongruent bottom PCTs' if non_cong else 'bottom PCTs (may be congruent)'} with d <= {max_d}.")
        print(f"Filling non-bottom PCTs with d <= {max_d:.4f} ...")

    pctlist = np.array([], dtype=int).reshape(0, len(species), 4)
    dlist = []
    if verbose >= 1:
        progress_bar = tqdm(total=len(bottom_pcts), position=0, desc="\tbottom PCTs", ncols=70, mininterval=0.5,
                        bar_format=f'{{desc}}: {{n_fmt:>2s}}/{{total_fmt:>2s}} |{{bar}}| [elapsed {{elapsed:5s}}, remaining {{remaining:5s}}]')
    for pct in bottom_pcts:
        for ks in pct_fill(crystA, crystB, slm, max_d, pct[:,0], ks0=pct[:,1:].T, weight_func=weight_func, l=l, warning_threshold=warning_threshold):
            pctlist = np.concatenate([pctlist, [zip_pct(pct[:,0], ks)]], axis=0)
            dlist.append(pct_distance(c_sup_half, pA_sup, pB_sup, pct[:,0], ks, weights=weights, l=l))
        if verbose >= 1: progress_bar.update(1)
    if verbose >= 1:
        progress_bar.close()
        print(f"\tFound {len(pctlist)} {'noncongruent PCTs' if non_cong else 'PCTs (may be congruent)'} with d <= {max_d}.")
    return pctlist, np.array(dlist)

def optimize_ct_fixed(c, pA, pB, p, weights=None, l=2.0):
    """Minimize the shuffle distance with fixed permutation and fixed overall translation.

    Parameters
    ----------
    c : (3, 3) array
        The base matrix of the shuffle lattice.
    pA, pB : (3, Z) array
        The fractional coordinates of the atoms in the initial and final structures, respectively.
    p : (Z, ) array of ints
        The fixed permutation.
    weights : (Z, ) array of floats, optional
        The weights of each atom. If None, all atoms have the same weight.
    l : float, optional
        The l-norm to be used for distance calculation.

    Returns
    -------
    d_hat : float
        The least shuffle distance for the fixed overall translation.
    ks : (3, Z) array of ints
        The class-wise translations minimizing the distance.
    """
    k_grid = (-np.floor(pB[:,p] - pA).reshape(3,-1,1) + DELTA_K.reshape(3,1,-1)).round().astype(int)
    norm_square = (np.tensordot(c, (pB[:,p] - pA).reshape(3,-1,1) + k_grid, axes=(1,0))**2).sum(axis=0)
    ks = k_grid[:,np.arange(len(p)),np.argmin(norm_square, axis=1)]
    return pct_distance(c, pA, pB, p, ks, weights=weights, l=l, min_t0=False), ks

def optimize_ct_local(c, pA, pB, p, t, weights=None, l=2.0):
    """Locally optimize class-wise and overall translations for a fixed permutation.

    Parameters
    ----------
    c : (3, 3) array
        The base matrix of the shuffle lattice.
    pA, pB : (3, Z) array
        The fractional coordinates of the atoms in the initial and final structures, respectively.
    p : (Z, ) array of ints
        The fixed permutation.
    t : (3,) array_like
        The initial guess for the overall translation.
    weights : (Z, ) array of floats, optional
        The weights of each atom. If None, all atoms have the same weight.
    l : float, optional
        The l-norm to be used for distance calculation.

    Returns
    -------
    d : float
        The locally optimized shuffle distance.
    ks : (3, Z) array of ints
        The optimized class-wise translations.
    t0 : (3, 1) array
        The optimized overall translation.
    """
    t0 = t.reshape(3,1)
    n_iter = 0
    while True:
        n_iter += 1
        dh, ks = optimize_ct_fixed(c, pA, pB+t0, p, weights=weights, l=l)
        d, t0 = pct_distance(c, pA, pB, p, ks, weights=weights, l=l, return_t0=True)
        if dh - d < 1e-4: break
        if n_iter > 100: raise RecursionError("CT optimization failed to converge. Please report this bug to wfc@pku.edu.cn.")
    return d, ks, t0

def optimize_ct(crystA, crystB, slm, p, weight_func=None, l=2.0, t_grid=64):
    """Minimize the shuffle distance with fixed permutation and variable translations.

    Parameters
    ----------
    crystA, crystB : cryst
        The initial and final crystal structures.
    slm : slm
        The SLM of the CSM.
    p : (Z, ) array of ints
        The fixed permutation part of the PCT.
    weight_func : dict, optional
        The weight function, with keys as atomic species. If None, all atoms have the same weight.
    l : float, optional
        The l-norm to be used for distance calculation.
    t_grid : int, optional
        The number of Sobol-sequence trial translations used to initialize the optimization.

    Returns
    -------
    d : float
        The least shuffle distance found.
    ks : (3, Z) array of ints
        The class-wise translations minimizing the distance.
    t0 : (3, 1) array
        The optimal overall translation of the final structure.
    """
    crystA_sup, crystB_sup, c_sup_half, mA, mB = create_common_supercell(crystA, crystB, slm)
    f = frac_cell(mA, mB)
    species = crystA_sup[1]
    if not (crystB_sup[1][p] == species).all(): raise ValueError("The given permutation does not preserve atomic species.")
    weights = [weight_func[s] for s in species] if weight_func else None
    pA_sup = crystA_sup[2].T
    pB_sup = crystB_sup[2].T
    reslist = [optimize_ct_local(c_sup_half, pA_sup, pB_sup, p, t, weights=weights, l=l) for t in Sobol(3).random(t_grid) @ f.T]
    ind = np.argmin([res[0] for res in reslist])
    d, ks, t0 = reslist[ind]
    return d, ks, t0

def enumerate_rep_csm(crystA: Cryst, crystB: Cryst, max_mu: int, max_strain: float,
    strain: Callable[[NDArray[np.float64]], NDArray[np.float64]] = rmss, tol: float = 1e-3, max_iter: int = 1000,
    weight_func: Union[Dict[str, float], None] = None, l: float = 2.0, t_grid: int = 64, verbose: int = 1
) -> tuple[NDArray[np.int32], list[NDArray[np.int32]], NDArray[np.int32], NDArray[np.float64], NDArray[np.float64]]:
    """Return one representative CSM per distinct deformation gradient found within the multiplicity and strain bounds.
    
    Parameters
    ----------
    crystA : Cryst
        The initial crystal structure.
    crystB : Cryst
        The final crystal structure.
    max_mu : int
        The maximum multiplicity of the IMTs to be enumerated.
    max_strain : float
        The maximum value of the function `strain`.
    strain : Callable, optional
        How to quantify the strain, usually `rmss` or obtained via `strain_energy_func()`.
    tol : float, optional
        The tolerance for `spglib` symmetry detection.
    max_iter : int, optional
        Initial limit on consecutive iterations without a new SLM. See `enumerate_imt`.
    weight_func : dict, optional
        A dictionary of atomic weights for each species. If None, all atoms have the same weight.
    l : float, optional
        The exponent of the l-norm used for distance calculation.
    t_grid : int, optional
        The number of Sobol trial translations for PCT optimization.
    verbose : int, optional
        The level of verbosity.
    
    Returns
    -------
    slmlist : (N, 3, 3, 3) array of ints
        The SLMs of the representative CSMs, in CSM order.
    pct_arrs : list
        A list whose first element is the placeholder string `NPZ_ARR_COMMENT`, and
        whose remaining elements are `(N_mu, mu * lcm(Z_A, Z_B), 4)` arrays storing
        the representative PCTs of multiplicity `mu`.
    mulist : (N,) array of ints
        The multiplicities of the representative CSMs.
    strainlist : (N,) array of floats
        The `strain` values of the representative CSMs.
    d0list : (N, ) array of floats
        The shuffle distances of the representative CSMs.
    """
    
    # enumerate SLMs
    if verbose: print(f"\nEnumerating noncongruent SLMs for μ <= {max_mu} and {'rmss' if strain == rmss else 'w'} <= {max_strain:.4f} ...")
    slmlist = np.array([], dtype=int).reshape(0,3,3,3)
    for mu in range(1,max_mu+1):
        slmlist = np.concatenate([slmlist, enumerate_imt(crystA, crystB, mu, max_strain, strain=strain, tol=tol, max_iter=max_iter, verbose=verbose)], axis=0)
    slmlist = np.array(slmlist)
    if verbose: print(f"A total of {len(slmlist):d} noncongruent SLMs are enumerated:")
    if len(slmlist) == 0:
        print("Warning: No SLM is found. Try larger arguments for '--enumeration' or check if the input POSCARs are correct.")
    mulist = imt_multiplicity(crystA, crystB, slmlist)
    if verbose:
        print(f"\tμ   {' '.join(f'{i:5d}' for i in range(1,max_mu+1))}")
        print(f"\t#SLM{' '.join(f'{s:5d}' for s in np.bincount(mulist, minlength=max_mu+1)[1:])}")
    
    # exclude SLMs with the same deformation gradient
    _, ind = np.unique(deformation_gradient(crystA, crystB, slmlist).round(decimals=4), axis=0, return_index=True)
    slmlist = slmlist[ind]
    mulist = imt_multiplicity(crystA, crystB, slmlist)
    strainlist = strain(deformation_gradient(crystA, crystB, slmlist))
    
    # sort SLMs by 'mu' and then by 'w'
    ind = np.lexsort((strainlist.round(decimals=4), mulist))
    slmlist = slmlist[ind]
    mulist = mulist[ind]
    strainlist = strainlist[ind]
    if verbose:
        print(f"Among them, there are {len(slmlist):d} distinct deformation gradients:")
        print(f"\tμ0  {' '.join(f'{i:5d}' for i in range(1,max_mu+1))}")
        print(f"\t#S  {' '.join(f'{s:5d}' for s in np.bincount(mulist, minlength=max_mu+1)[1:])}")

    # computing representative CSMs
    pct_arrs = [NPZ_ARR_COMMENT]
    d0list = np.zeros(len(slmlist))
    if verbose: print(f"Computing representative CSMs (the one with the lowest d among all CSMs with the same deformation gradient):")
    n_digit = np.floor(np.log10(np.bincount(mulist).max(initial=1))).astype(int) + 1
    for mu in range(1, max_mu + 1):
        n_csm = np.sum(mulist == mu)
        if n_csm == 0:
            pct_arrs.append(np.array([], dtype=int).reshape(0, mu * np.lcm(len(crystA[1]), len(crystB[1])), 4))
            continue
        pctlist = []
        if verbose: 
            progress_bar = tqdm(total=n_csm, position=0, desc=f"\r\tμ={mu:d}", ncols=58+2*n_digit, mininterval=0.5,
                    bar_format=f'{{desc}}: {{n_fmt:>{n_digit}s}}/{{total_fmt:>{n_digit}s}} |{{bar}}| [elapsed {{elapsed:5s}}, remaining {{remaining:5s}}]')
        for i in range(n_csm):
            d, p, ks, _ = optimize_pct(crystA, crystB, slmlist[mulist == mu][i], weight_func=weight_func, l=l, t_grid=t_grid)
            d0list[np.sum(mulist < mu) + i] = d
            pctlist.append(zip_pct(p, ks))
            if verbose: progress_bar.update(1)
        if verbose: progress_bar.close()
        pctlist = np.array(pctlist, dtype=int)
        
        # sort CSMs by 'w' and then by 'd'
        ind = np.lexsort((d0list[mulist == mu].round(decimals=4), strainlist[mulist == mu].round(decimals=4)))
        slmlist[mulist == mu] = slmlist[mulist == mu][ind]
        mulist[mulist == mu] = mulist[mulist == mu][ind]
        strainlist[mulist == mu] = strainlist[mulist == mu][ind]
        d0list[mulist == mu] = d0list[mulist == mu][ind]
        pctlist = pctlist[ind]
        pct_arrs.append(pctlist)
    return slmlist, pct_arrs, mulist, strainlist, d0list

def enumerate_all_csm(crystA: Cryst, crystB: Cryst, max_mu: int, max_strain: float, max_d: float,
    strain: Callable[[NDArray[np.float64]], NDArray[np.float64]] = rmss, tol: float = 1e-3, max_iter: int = 1000,
    weight_func: Union[Dict[str, float], None] = None, l: float = 2.0, t_grid: int = 16, verbose: int = 1
) -> tuple[NDArray[np.int32], NDArray[np.int32], list[NDArray[np.int32]], NDArray[np.int32], NDArray[np.float64], NDArray[np.float64]]:
    """Enumerate CSMs within the multiplicity, strain and shuffle distance bounds.
    
    Parameters
    ----------
    crystA : Cryst
        The initial crystal structure.
    crystB : Cryst
        The final crystal structure.
    max_mu : int
        The maximum multiplicity.
    max_strain : float
        The maximum value of the function `strain`.
    max_d : float
        The maximum shuffle distance.
    strain : Callable, optional
        How to quantify the strain, usually `rmss` or obtained via `strain_energy_func()`.
    tol : float, optional
        The tolerance for `spglib` symmetry detection.
    max_iter : int, optional
        Initial limit on consecutive iterations without a new SLM. See `enumerate_imt`.
    weight_func : dict, optional
        A dictionary of atomic weights for each species. If None, all atoms have the same weight.
    l : float, optional
        The exponent of the l-norm used for distance calculation.
    t_grid : int, optional
        The number of Sobol trial translations for PCT optimization.
    verbose : int, optional
        The level of verbosity.
    
    Returns
    -------
    slmlist : (N, 3, 3, 3) array of ints
        The `N` SLMs found, including those with no CSM within the distance cutoff.
    slm_ind : (M,) array of ints
        For each of the `M` CSMs, `slm_ind[i]` indexes its SLM in `slmlist`.
    pct_arrs : list
        A list whose first element is the placeholder string `NPZ_ARR_COMMENT`, and
        whose remaining elements are `(N_mu, mu * lcm(Z_A, Z_B), 4)` arrays storing
        the PCTs of multiplicity `mu`.
    mulist : (M,) array of ints
        The multiplicities of the CSMs.
    strainlist : (M,) array of floats
        The `strain` values of the CSMs.
    dlist : (M,) array of floats
        The shuffle distances of the CSMs.
    """
    
    if verbose: print(f"\nEnumerating noncongruent CSMs for μ <= {max_mu}, {'rmss' if strain == rmss else 'w'} <= {max_strain:.4f}, and d <= {max_d:.4f} ...")
    zlcm = np.lcm(len(crystA[1]), len(crystB[1]))
    slmlist = np.array([], dtype=int).reshape(0,3,3,3)
    slm_ind = []
    pct_arrs = [NPZ_ARR_COMMENT]
    dlist = np.array([], dtype=float)

    slm_count = 0
    for mu in range(1, max_mu + 1):
        slmlist_mu = enumerate_imt(crystA, crystB, mu, max_strain, strain=strain, tol=tol, max_iter=max_iter, verbose=verbose)
        slmlist = np.concatenate([slmlist, slmlist_mu], axis=0)
        pct_arr = np.array([], dtype=int).reshape(0, zlcm * mu, 4)
        if verbose:
            n_slm_mu = len(slmlist_mu)
            progress_bar = tqdm(total=n_slm_mu, position=0, desc=f"\r\t  SLM", ncols=63, mininterval=0.5,
                    bar_format=f'{{desc}} {{n_fmt:>3s}}/{{total_fmt:>3s}} |{{bar}}| [elapsed {{elapsed:5s}}, remaining {{remaining:5s}}]')
        for slm in slmlist_mu:
            pcts, ds = enumerate_pct(crystA, crystB, slm, max_d, weight_func=weight_func, l=l, t_grid=t_grid, verbose=0, warning_threshold=100000)
            slm_ind += [slm_count] * pcts.shape[0]
            pct_arr = np.concatenate([pct_arr, pcts], axis=0)
            dlist = np.concatenate([dlist, ds], axis=0)
            slm_count += 1
            if verbose: progress_bar.update(1)
        if verbose: progress_bar.close()
        pct_arrs.append(pct_arr)
    
    slmlist = np.array(slmlist, dtype=int)
    slm_ind = np.array(slm_ind, dtype=int)
    mulist = imt_multiplicity(crystA, crystB, slmlist)[slm_ind]
    strainlist = strain(deformation_gradient(crystA, crystB, slmlist))[slm_ind]
    if verbose:
        print(f"\nA total of {slmlist.shape[0]:d} noncongruent SLMs and {slm_ind.shape[0]:d} CSMs are enumerated.")
    return slmlist, slm_ind, pct_arrs, mulist, strainlist, dlist