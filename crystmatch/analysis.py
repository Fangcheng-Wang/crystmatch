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

"""Save, load, analyze and visualize CSMs."""

from .utilities import *
from .utilities import _half_cell

__all__ = ["decompose_cryst", "csm_to_cryst", "cryst_to_csm", "csm_distance", "primitive_shuffle",
            "orient_matrix", "rot_usp", "miller_to_vec", "deviation_angle", "visualize_slmlist", "visualize_pctlist",
            "visualize_csm", "save_csv", "save_npz", "load_npz", "unzip_csm", "save_poscar", "nebmake", "save_xdatcar"]

np.set_printoptions(suppress=True)

def decompose_cryst(cryst_sup, tol=1e-3):
    """Compute the primitive cell and supercell transformation of a crystal structure.

    Parameters
    ----------
    cryst_sup : cryst
        The crystal structure to be decomposed, typically a supercell.
    tol : float, optional
        Tolerance for symmetry detection with `spglib`.

    Returns
    -------
    cryst_prim : cryst
        The primitive crystal structure associated with `cryst_sup`.
    m : (3, 3) array of ints
        The integer matrix satisfying `c_sup = c_prim @ m` and mapping primitive-cell
        fractional coordinates to those in `cryst_sup`.
    """
    sym = get_symmetry_dataset(cryst_to_spglib(cryst_sup), symprec=tol)
    c_prim = sym.primitive_lattice.T
    if la.det(c_prim) < 0: c_prim = - c_prim
    m = (la.inv(c_prim) @ cryst_sup[0].T).round().astype(int)
    ind_prim = np.unique(sym.mapping_to_primitive, return_index=True)[1]
    p_prim = (m @ cryst_sup[2].T[:,ind_prim]) % 1.0
    return (c_prim.T, cryst_sup[1][ind_prim], p_prim.T), m

def csm_to_cryst(crystA: Cryst, crystB: Cryst, slm: SLM, p: NDArray[np.int32], ks: NDArray[np.int32],
    orientation: Literal['norot', 'uspfixed'] = 'norot', use_medium_cell: bool = False,
    min_t0: bool = False, weight_func: Union[Dict[str, float], None] = None, l: float = 2.0
) -> Union[tuple[Cryst, Cryst], tuple[Cryst, Cryst, Cryst]]:
    """Convert the IMT and PCT representation of a CSM to a pair of crysts.
    
    Parameters
    ----------
    crystA, crystB : cryst
        The initial and final structures.
    slm : slm
        The SLM of the CSM.
    p : (Z, ) array of ints
        The permutation of the shuffle.
    ks : (3, Z) array of ints
        The lattice-vector translations of the shuffle.
    orientation : str, optional
        The orientation of the final structure, either 'norot' or 'uspfixed', which means that the deformation is rotation-free \
            or fixing the uniformly scaled plane (USP). When 'uspfixed', two final structures are returned since there are two USPs.
    use_medium_cell : bool, optional
        Whether to return the average cell of `crystA_sup` and `crystB_sup`.
    min_t0 : bool, optional
        Whether to use optimal translation of `crystB_sup_norot` to minimize the shuffle distance.
    weight_func : dict, optional
        The weight function used when minimizing the shuffle distance, with keys as atomic species. \
            If None, all atoms have the same weight.
    l : float, optional
        The l-norm to be used for distance calculation, must not be less than 1.
        
    Returns
    -------
    crystA_sup : cryst
        The initial structure.
    crystB_sup_norot : cryst
        The final structure, whose lattice vectors and atoms are matched to `crystA_sup` according to the CSM, with rotation-free orientation.
    crystB_sup_uspfixed_1, crystB_sup_uspfixed_2 : cryst
        The final structure, whose lattice vectors and atoms are matched to `crystA_sup` according to the CSM, with uniformly scaled plane fixed.
    """
    crystA_sup, crystB_sup, c_sup_half, _, _ = create_common_supercell(crystA, crystB, slm)
    speciesA = crystA_sup[1]
    speciesB = crystB_sup[1]
    if not (speciesA == speciesB[p]).all(): raise ValueError("The input permutation does not preserve the atomic species.")
    cA = crystA_sup[0].T
    cB = crystB_sup[0].T
    u, _, vT = la.svd(cB @ la.inv(cA), compute_uv=True)
    cB = (u @ vT).T @ cB
    pA_sup = crystA_sup[2].T
    pB_sup = crystB_sup[2].T
    if min_t0:
        weights = [weight_func[s] for s in speciesA] if weight_func else None
        pB_sup = pB_sup + pct_distance(c_sup_half, pA_sup, pB_sup, p, ks, weights=weights, l=l, return_t0=True)[1]
    if use_medium_cell:
        if not orientation == 'norot': raise ValueError("The 'use_medium_cell' option is only valid when 'orientation' is 'norot'.")
        return (c_sup_half.T, speciesA, pA_sup.T), (c_sup_half.T, speciesB[p], (pB_sup[:,p] + ks).T)
    elif orientation == 'norot':
        return crystA_sup, (cB.T, speciesB[p], (pB_sup[:,p] + ks).T)
    elif orientation == 'uspfixed':
        rH = rot_usp(deformation_gradient(crystA, crystB, slm))
        return crystA_sup, ((rH @ cB).T, speciesB[p], (pB_sup[:,p] + ks).T), ((rH.T @ cB).T, speciesB[p], (pB_sup[:,p] + ks).T)
    else: raise ValueError("'deformation' must be 'norot' or 'uspfixed'.")

def cryst_to_csm(crystA_sup, crystB_sup, tol=1e-3):
    """Recover the primitive structures and CSM representation from two matched supercells.

    Parameters
    ----------
    crystA_sup, crystB_sup : cryst
        The initial and final crystal structures with an explicit atom-to-atom correspondence.
    tol : float, optional
        Tolerance used to identify primitive cells and match fractional coordinates.

    Returns
    -------
    crystA : cryst
        The primitive cell of the initial crystal structure.
    crystB : cryst
        The primitive cell of the final crystal structure.
    slm : slm
        The IMT representation of the SLM.
    p : (Z, ) array of ints
        The permutation part of the PCT.
    ks : (3, Z) array of ints
        The class-wise lattice-vector translations of the PCT.
    """
    crystA, mA0 = decompose_cryst(crystA_sup, tol=tol)
    crystB, mB0 = decompose_cryst(crystB_sup, tol=tol)
    if not (mA0.dtype == int and mB0.dtype == int): raise ValueError("Both 'crystA' and 'crystB' must be primitive.")
    if not (la.det(mA0) > 0 and la.det(mB0) > 0): raise ValueError("The cell vectors must be right-handed.")
    hA, qA = hnf(mA0, return_q=True)
    hB, qB = hnf(mB0, return_q=True)
    q = (qB @ la.inv(qA)).round().astype(int)
    slm = np.array([hA, hB, q], dtype=int)
    
    crystA_sup_lll, crystB_sup_lll, _, _, _ = create_common_supercell(crystA, crystB, slm)
    pA = crystA_sup_lll[2].T
    pB = crystB_sup_lll[2].T
    pA0 = la.inv(crystA_sup_lll[0].T) @ crystA[0].T @ mA0 @ crystA_sup[2].T
    pB0 = la.inv(crystB_sup_lll[0].T) @ crystB[0].T @ mB0 @ crystB_sup[2].T
    # since pA0 -> pB0, we expect pA == pA0[:,p0] + ks0 -> pB[:,p] + ks == pB0[:,p0] + ks0
    p0 = np.nonzero(((pA.reshape(3,-1,1) - pA0.reshape(3,1,-1) + tol) % 1.0 < 2 * tol).all(axis=0))[1]
    p = np.nonzero(((pB.reshape(3,1,-1) - pB0[:,p0].reshape(3,-1,1) + tol) % 1.0 < 2 * tol).all(axis=0))[1]
    z = pA.shape[1]
    if (np.sort(p) != np.arange(z)).any() or (np.sort(p0) != np.arange(z)).any():
        raise ValueError("Failed to find the PCT representation. Please consider using a larger tolerance.")
    ks = (pB0[:,p0] - pA0[:,p0] + pA - pB[:,p]).round().astype(int)
    
    # assertion
    d1 = csm_distance(crystA_sup, crystB_sup, np.array([np.eye(3), np.eye(3), np.eye(3)]).round().astype(int),
                    np.arange(len(crystA_sup[1])), np.zeros_like(crystA_sup[2].T))
    d2 = csm_distance(crystA, crystB, slm, p, ks)
    assert np.abs(d1 - d2) < tol, "'cryst_to_csm' failed. Please report this bug to wfc@pku.edu.cn."
    return crystA, crystB, slm, p, ks

def csm_distance(crystA, crystB, slm, p, ks, weight_func=None, l=2.0, min_t0=True, return_t0=False):
    """Return the shuffle distance of a CSM.

    Parameters
    ----------
    crystA, crystB : cryst
        The initial and final crystal structures.
    slm : slm
        The SLM of the CSM.
    p : (Z, ) array of ints
        The permutation part of the PCT.
    ks : (3, Z) array of ints
        The class-wise lattice-vector translations of the PCT.
    weight_func : dict, optional
        The weight function used when calculating the shuffle distance, with keys as
        atomic species. If None, all atoms have the same weight.
    l : float, optional
        The l-norm to be used for distance calculation. Default is 2.0.
    min_t0 : bool, optional
        Whether to optimize the overall translation of the final structure.
    return_t0 : bool, optional
        Whether to also return the optimal overall translation.

    Returns
    -------
    d : float
        The shuffle distance of the CSM.
    t0 : (3, 1) array, optional
        The optimal overall translation. Only returned if `return_t0` is True.
    """
    crystA_sup, crystB_sup, c_sup_half, _, _ = create_common_supercell(crystA, crystB, slm)
    pA_sup = crystA_sup[2].T
    pB_sup = crystB_sup[2].T
    species = crystA_sup[1]
    weights = [weight_func[s] for s in species] if weight_func else None
    return pct_distance(c_sup_half, pA_sup, pB_sup, p, ks, weights=weights, l=l, min_t0=min_t0, return_t0=return_t0)

def _is_translation_element(t, pA, pB, p, ks):
    # since pA -> pB[:,p] + ks, we expect pA[:,pAt] + ksAt -> pB[:,p[pAt]] + ks[:,pAt] + ksAt == pB[:,pBt[p]] + ks + ksBt
    # Row i gives the atom j such that pA[:,i] + t == pA[:,j] + ksAt[:,i].
    pAt = np.nonzero(((pA.reshape(3,-1,1) + t.reshape(3,1,1) - pA.reshape(3,1,-1)).round(7) % 1.0 == 0).all(axis=0))[1]
    ksAt = (pA + t.reshape(3,1) - pA[:,pAt]).round().astype(int)
    pBt = np.nonzero(((pB.reshape(3,-1,1) + t.reshape(3,1,1) - pB.reshape(3,1,-1)).round(7) % 1.0 == 0).all(axis=0))[1]
    ksBt = (pB[:,p] + t.reshape(3,1) - pB[:,pBt[p]]).round().astype(int)
    return (p[pAt] == pBt[p]).all() and (ks[:,pAt] + ksAt == ks + ksBt).all()

def primitive_shuffle(crystA, crystB, slm0, p0, ks0):
    """Reduce a CSM to its primitive IMT and PCT representation, i.e., the representation with minimal multiplicity.

    Parameters
    ----------
    crystA, crystB : cryst
        The initial and final primitive crystal structures.
    slm0 : slm
        The original IMT representation of the SLM.
    p0 : (Z, ) array of ints
        The permutation part of the original PCT.
    ks0 : (3, Z) array of ints
        The class-wise lattice-vector translations of the original PCT.

    Returns
    -------
    slm : slm
        The IMT representation of the SLM with minimal multiplicity.
    p : (Z1, ) array of ints
        The permutation part of the new PCT.
    ks : (3, Z1) array of ints
        The class-wise lattice-vector translations of the new PCT.
    """
    crystA_sup0, crystB_sup0, _, mA0, mB0 = create_common_supercell(crystA, crystB, slm0)
    pA_sup0 = crystA_sup0[2].T
    pB_sup0 = crystB_sup0[2].T
    
    # identify translation elements
    tA = int_vec_inside(mA0)
    tA = la.inv(mA0) @ tA[:,(tA != 0).any(axis=0)]
    tB = int_vec_inside(mB0)
    tB = la.inv(mB0) @ tB[:,(tB != 0).any(axis=0)]
    common_list = np.array([t for t in set([tuple(x) for x in tA.T.round(7)]) & set([tuple(y) for y in tB.T.round(7)])])
    f = np.array([t for t in common_list if _is_translation_element(t, pA_sup0, pB_sup0, p0, ks0)]).T

    # identify primitive IMT
    hA0, hB0, q0 = slm0
    hA = hnf((mA0 @ np.hstack([np.eye(3), f.reshape(3,-1)])).round().astype(int), return_q=False)[:,:3]
    hB = hnf((mB0 @ np.hstack([np.eye(3), f.reshape(3,-1)])).round().astype(int), return_q=False)[:,:3]
    q = (la.inv(hB) @ hB0 @ q0 @ la.inv(hA0) @ hA).round().astype(int)
    slm = np.array([hA, hB, q], dtype=int)

    # calculate new PCT
    crystA_sup, crystB_sup, _, mA, mB = create_common_supercell(crystA, crystB, slm)
    pA_sup = crystA_sup[2].T
    pB_sup = crystB_sup[2].T
    z = pA_sup.shape[1]
    p = np.ones(z, dtype=int) * z
    ks = np.zeros((3,z), dtype=int)

    # find primitive-cell atoms in supercells
    iA, iA0 = np.nonzero((((la.inv(mA) @ mA0 @ pA_sup0).reshape(3,1,-1) - pA_sup.reshape(3,-1,1)).round(7) % 1.0 == 0).all(axis=0))
    iB, iB0 = np.nonzero((((la.inv(mB) @ mB0 @ pB_sup0).reshape(3,1,-1) - pB_sup.reshape(3,-1,1)).round(7) % 1.0 == 0).all(axis=0))
    iB0_to_iB = np.zeros_like(p0)
    iB0_to_iB[iB0] = iB
    for i in range(z):
        pi = iB0_to_iB[p0[iA0[iA == i]]]
        assert not np.diff(pi).any(), "'p0' is not a class function. Please report this bug to wfc@pku.edu.cn."
        p[i] = pi[0]
        i0 = iA0[iA == i][0]
        ksi = (la.inv(mB) @ mB0 @ (pB_sup0[:,p0[i0]] + ks0[:,i0]) - la.inv(mA) @ mA0 @ pA_sup0[:,i0]) - (pB_sup[:,p[i]] - pA_sup[:,i])
        assert (ksi.round(7) % 1.0 == 0).all(), "'ks0' is not integer. Please report this bug to wfc@pku.edu.cn."
        ks[:,i] = ksi.round().astype(int)
    return slm, p, ks
    
def orient_matrix(vi: ArrayLike, vf: ArrayLike, wi: ArrayLike, wf: ArrayLike) -> NDArray[np.float64]:
    """Rotation matrix `r` such that `r @ vi` || `vf` and `r @ wi` || `wf`.

    Parameters
    ----------
    vi, vf : (3,) array_like
        Vectors (cartesian coordinates) that satisfy `r @ vi` || `vf`.
    wi, wf : (3,) array_like
        Vectors (cartesian coordinates) that satisfy `r @ wi` || `wf`.
        
    Returns
    -------
    r : (3, 3) array
        A rotation matrix representing the given orientation relationship.
    """
    b = np.array([vi, np.cross(vi, wi), np.cross(vi, np.cross(vi, wi))]).T
    c = np.array([vf, np.cross(vf, wf), np.cross(vf, np.cross(vf, wf))]).T
    b = b * la.norm(b, axis=0).reshape(1,3) ** -1
    c = c * la.norm(c, axis=0).reshape(1,3) ** -1
    r = c @ b.T
    return r

def rot_usp(s):
    """Return the rotation associated with the uniformly scaled plane.

    Parameters
    ----------
    s : (3, 3) or (..., 3, 3) array
        One or more deformation-gradient matrices.

    Returns
    -------
    rH : (3, 3) or (..., 3, 3) array
        The rotation matrix, or matrices, describing the rotation of the uniformly
        scaled plane for each deformation gradient.
    """
    _, sigma, vT = la.svd(s, compute_uv=True)
    levi_civita = np.array([[[0,0,0],[0,0,-1],[0,1,0]],[[0,0,1],[0,0,0],[-1,0,0]],[[0,-1,0],[1,0,0],[0,0,0]]])
    v_cross = np.tensordot(vT[...,1,:], levi_civita, axes=(vT.ndim-2,0))
    s1 = sigma[...,0]
    s2 = sigma[...,1]
    s3 = sigma[...,2]
    theta = np.arctan(np.sqrt((s1**2 - s2**2) * (s2**2 - s3**2)) / (s1 * s3 + s2**2))
    if s.ndim == 2: return np.eye(3) + np.sin(theta) * v_cross + (1 - np.cos(theta)) * (v_cross @ v_cross)
    else: return np.eye(3).reshape(1,3,3) + np.sin(theta).reshape(-1,1,1) * v_cross + (1 - np.cos(theta)).reshape(-1,1,1) * (v_cross @ v_cross)

def miller_to_vec(cryst, hkl, tol=1e-3):
    """Convert Miller indices to cartesian coordinates.

    Parameters
    ----------
    cryst : cryst
        The crystal structure, usually obtained by `load_poscar`.
    hkl : (3,) array_like
        Miller indices.
    tol : float, optional
        Tolerance for determining the symmetry of the crystal.

    Returns
    -------
    vec : (3,) array
        Cartesian coordinates of the Miller index.
    """
    sym = get_symmetry_dataset(cryst_to_spglib(cryst), symprec=tol)
    c_conv = sym.std_rotation_matrix.T @ sym.std_lattice.T
    return c_conv @ np.array(hkl)

def deviation_angle(
    crystA: Cryst,
    crystB: Cryst,
    slmlist: NDArray[np.int32],
    r: NDArray[np.float64],
    orientation: Literal['norot', 'uspfixed']
) -> NDArray[np.float64]:
    """Calculate how much each SLM in `slmlist` differ from a given orientation relationship.

    Parameters
    ----------
    crystA : cryst
        The initial crystal structure, usually obtained by `load_poscar`.
    crystB : cryst
        The final crystal structure, usually obtained by `load_poscar`.
    slmlist : (N, 3, 3, 3) array of ints
        A list of SLMs, each represented by a triplet of integer matrices like `(hA, hB, q)`.
    r : (3, 3) array
        A rotation matrix representing the given orientation relationship.
    orientation : {'norot', 'uspfixed'}
        The convention used to compare the final structure orientation: rotation-free
        (`'norot'`) or uniformly-scaled-plane-fixed (`'uspfixed'`).

    Returns
    -------
    anglelist : (N,) array
        Contains rotation angles that measure the difference of each SLM and the given orientation.
    """
    assert la.det(r).round(decimals=4) == 1
    cA = crystA[0].T
    cB = crystB[0].T
    rA = cA @ get_pure_rotation(crystA) @ la.inv(cA)
    rB = cB @ get_pure_rotation(crystB) @ la.inv(cB)
    r_equiv = np.transpose(np.dot(np.dot(rB, r), rA), axes=(2,0,1,3)).reshape(-1,3,3)
    s = deformation_gradient(crystA, crystB, slmlist)
    u, _, vT = la.svd(s, compute_uv=True)
    rS = u @ vT
    if orientation == 'norot':
        anglelist = np.arccos(np.clip(0.5 * (-1 + np.amax(np.trace(np.dot(la.inv(r_equiv), rS), axis1=1, axis2=3), axis=0)), -1, 1))
    elif orientation == 'uspfixed':
        rH = rot_usp(s)
        rS = np.array([rS @ rH, rS @ rH.transpose([0,2,1])])       # rS.shape = (2, ..., 3, 3)
        anglelist = np.arccos(np.clip(0.5 * (-1 + np.amax(np.trace(np.dot(la.inv(r_equiv), rS), axis1=1, axis2=4), axis=(0,1))), -1, 1))
    else: raise ValueError("'deformation' must be 'norot' or 'uspfixed'.")
    return anglelist.round(decimals=7)

def visualize_slmlist(
    filename : Union[str, None],
    strainlist: ArrayLike,
    dlist: ArrayLike,
    colorlist: ArrayLike = None,
    cmap : colors.Colormap = plt.get_cmap('viridis'),
    cbarlabel: str = None
) -> None:
    """Create a scatter plot of CSM properties.

    Parameters
    ----------
    filename : str or None
        The output filename. If None, the figure is displayed instead of being saved.
    strainlist : array_like
        The strain values plotted on the x-axis.
    dlist : array_like
        The shuffle distances plotted on the y-axis.
    colorlist : array_like, optional
        Values used to color each point. If None, all points use the same color.
    cmap : matplotlib.colors.Colormap, optional
        The colormap used for the scatter plot.
    cbarlabel : str, optional
        The label shown beside the colorbar when `colorlist` is provided.

    Returns
    -------
    None
    """
    if len(dlist) == 0:
        raise ValueError("The CSM list is empty.")
    strainlist = np.array(strainlist)
    dlist = np.array(dlist)
    if colorlist is None:
        colorlist = np.zeros_like(strainlist)
        n0 = 0
    else:
        colorlist = np.array(colorlist)
        ind0 = colorlist==0
        n0 = np.sum(ind0)
    plt.figure(figsize=(6.4, 4.8))
    ax = plt.subplot()
    ind = np.argsort(colorlist)[::-1]
    sc = plt.scatter(strainlist[ind], dlist[ind], marker='+', c=colorlist[ind], cmap=cmap, s=20, lw=0.8)
    if n0 >= 1:
        print(f"\nThere are {n0:d} CSMs (indices: {', '.join(np.nonzero(ind0)[0].astype(str).tolist())}) with {cbarlabel}=0, emphasized by cyan crosses in the plot.")
        plt.scatter(strainlist[ind0], dlist[ind0], marker='x', color='#00ccff', s=12, lw=0.8)
    plt.xlabel("Strain", fontsize=13)
    plt.ylabel("Shuffle distance (Å)", fontsize=13)
    plt.xlim(0, np.max(strainlist) * 1.01)
    plt.ylim(min(0, np.min(dlist) - np.max(dlist)*0.01), np.max(dlist)*1.01)
    if (colorlist == 0).all():
        pass
    else:
        cbar = plt.colorbar(sc, aspect=40, ticks=np.unique(colorlist)) if colorlist.dtype == int else plt.colorbar(sc, aspect=40)
        if cbarlabel is not None:
            cbar.set_label(cbarlabel, fontsize=13)
    ax.tick_params(axis='both', which='major', labelsize=11)
    ax.tick_params(axis='both', which='minor', labelsize=8)
    if filename:
        plt.savefig(f"{filename}", bbox_inches='tight')
    else:
        plt.show()
    return

def visualize_pctlist(filename, pctlist, dlist):
    """Create a scatter plot of shuffle distances grouped by permutation.

    Parameters
    ----------
    filename : str or None
        The output filename. If None, the figure is displayed instead of being saved.
    pctlist : (N, Z, 4) array-like
        A list of PCT arrays, where the first column stores the permutation and the
        remaining columns store the class-wise translations.
    dlist : (N,) array-like
        The shuffle distances corresponding to `pctlist`.

    Returns
    -------
    None
    """
    _, ind = np.unique([pct[:,0] for pct in pctlist], axis=0, return_inverse=True)
    d_min = []
    for i in range(ind.max()+1):
        d_min.append(dlist[ind==i].min())
    a = np.argsort(d_min)
    aa = np.zeros_like(a)
    aa[a] = np.arange(len(a))
    _, ax = plt.subplots(figsize=(6.4, 4.8))
    ax.scatter(aa[ind], dlist, s=20, linewidths=1, c='r', marker='x')
    ax.set_xticks(np.arange(len(a)))
    ax.set_xticklabels([str(i+1) for i in range(len(a))])
    ax.set_xlabel("Permutation index", fontsize=13)
    ax.set_ylabel("Shuffle distance (Å)", fontsize=13)
    ax.grid(True, linestyle=':')
    if filename: plt.savefig(f"{filename}", bbox_inches='tight')
    else: plt.show()
    return

def cell_lines(c):
    line1 = c @ np.array([[0,0,0,0,0,1,1,0], [0,1,1,0,0,0,1,1], [0,0,1,1,0,0,0,0]])
    line2 = c @ np.array([[0,1,1], [0,0,0], [1,1,0]])
    line3 = c @ np.array([[0,1,1], [1,1,1], [1,1,0]])
    line4 = c @ np.array([[1,1], [0,1], [1,1]])
    return line1, line2, line3, line4

def colors_dark(i):
    """Returns the i-th dark color.

    Parameters
    ----------
    i : int
        Index of the color to return; must be between 0 and 8.

    Returns
    -------
    rgba : (4, ) tuple of float
        RGBA values of the i-th dark color.
    """
    if i > 8: raise ValueError('i must be between 0 and 8')
    return plt.get_cmap('Set1')(0.1 * i + 0.05)

def colors_light(i):
    """Returns the i-th light color.

    Parameters
    ----------
    i : int
        Index of the color to return; must be between 0 and 8.

    Returns
    -------
    rgba : (4, ) tuple of float
        RGBA values of the i-th light color.
    """
    if i > 8: raise ValueError('i must be between 0 and 8')
    return plt.get_cmap('Pastel1')(0.1 * i + 0.05)

def visualize_csm(
    crystA, crystB, slm, p, ks, weight_func=None, l=2.0, tol=1e-3,
    cluster_size=1.2, show_conventional=True, label=None
):
    """Interactively visualize the shuffling process of a CSM in 3D.

    Parameters
    ----------
    crystA, crystB : cryst
        The initial and final primitive crystal structures.
    slm : slm
        The SLM of the CSM.
    p : (Z, ) array of ints
        The permutation part of the PCT.
    ks : (3, Z) array of ints
        The class-wise lattice-vector translations of the PCT.
    weight_func : dict, optional
        The weight function used when determining the optimal overall translation.
    l : float, optional
        The l-norm used for distance calculation.
    tol : float, optional
        Tolerance for symmetry detection.
    cluster_size : float, optional
        Radius multiplier controlling how many periodic images are shown around the
        central cell.
    show_conventional : bool, optional
        Whether to display the conventional cell axes of each structure.
    label : str, optional
        Extra text shown in the lower-left corner of the left panel.

    Returns
    -------
    None
    """
    crystA_tmp, crystB_tmp = csm_to_cryst(crystA, crystB, slm, p, ks, orientation='norot', use_medium_cell=False, min_t0=False, weight_func=weight_func)
    crystA, crystB, slm, p, ks = cryst_to_csm(crystA_tmp, crystB_tmp, tol=tol)
    crystA_sup, crystB_sup, c_half, _, _ = create_common_supercell(crystA, crystB, slm)
    weights = [weight_func[s] for s in crystA_sup[1]] if weight_func else None
    species_unique, numbers, counts = np.unique(crystA_sup[1], return_inverse=True, return_counts=True)
    if numbers.max() > 8: raise ValueError("Too many (>8) atoms species to visualize.")
    cA = crystA_sup[0].T
    cB = crystB_sup[0].T
    u, _, vT = la.svd(cB @ la.inv(cA), compute_uv=True)
    cB = (u @ vT).T @ cB
    pA = crystA_sup[2].T
    pB = crystB_sup[2].T
    t_cl = pA // 1.0
    t_cen = np.average(pA % 1.0, weights=weights, axis=1, keepdims=True) - np.ones((3,1)) * 0.5
    t0 = pct_distance(c_half, pA, pB, p, ks, weights=weights, l=l, return_t0=True)[1]
    
    fig = plt.figure(figsize=(8,4))
    for left in [True, False]:
        c = cA if left else cB
        cooA = c @ (pA - t_cl - t_cen)
        cooB = c @ (pB[:,p] + ks - t_cl + t0 - t_cen)
        shuf = cooB - cooA
        center = c @ np.ones((3,1)) * 0.5
        radius = la.norm(c @ np.mgrid[0:2,0:2,0:2].reshape(3,-1) - center, axis=0).max() * cluster_size
        dcoo = c @ np.mgrid[-2:3,-2:3,-2:3].reshape(3,-1)
        dcoo = dcoo[:,(dcoo!=0).any(axis=0)]

        ax = fig.add_subplot(1, 2, 1 if left else 2, projection='3d')
        ax.set_facecolor('white')
        ax.set_proj_type('ortho')
        ax.grid(False)
        ax.xaxis.pane.fill = False
        ax.yaxis.pane.fill = False
        ax.zaxis.pane.fill = False
        ax.xaxis.line.set_color((1.0, 1.0, 1.0, 0.0))
        ax.yaxis.line.set_color((1.0, 1.0, 1.0, 0.0))
        ax.zaxis.line.set_color((1.0, 1.0, 1.0, 0.0))
        ax.xaxis.set_pane_color((1.0, 1.0, 1.0, 0.0))
        ax.yaxis.set_pane_color((1.0, 1.0, 1.0, 0.0))
        ax.zaxis.set_pane_color((1.0, 1.0, 1.0, 0.0))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_zticks([])

        for line in cell_lines(c):
            ax.plot(line[0], line[1], line[2], color='#cccccc', linestyle='--', linewidth=0.8)
        for i in range(numbers.max()+1):
            ind = numbers == i
            # cell content
            coo = cooA[:,ind] if left else cooB[:,ind]
            ax.scatter(coo[0], coo[1], coo[2], color=colors_dark(i), s=32)
            ax.quiver(cooA[0,ind], cooA[1,ind], cooA[2,ind], shuf[0,ind], shuf[1,ind], shuf[2,ind], color='#cccccc', arrow_length_ratio=0.5)
            # cluster
            coo = (coo.reshape(3,-1,1) + dcoo.reshape(3,1,-1)).reshape(3,-1)
            coo = coo[:, la.norm(coo - center, axis=0) < radius]
            ax.scatter(coo[0], coo[1], coo[2], color=colors_light(i), s=8)
        if show_conventional:
            cryst = crystA_sup if left else crystB_sup
            sym = get_symmetry_dataset(cryst_to_spglib(cryst), symprec=tol)
            c_conv = (u @ vT).T @ sym.std_rotation_matrix.T @ sym.std_lattice.T
            ax.quiver(np.zeros(3), np.zeros(3), np.zeros(3), c_conv[0], c_conv[1], c_conv[2], color=['#666666', '#888888', '#aaaaaa'], arrow_length_ratio=0.2)

        xlim = ax.get_xlim3d()
        ylim = ax.get_ylim3d()
        zlim = ax.get_zlim3d()
        ax.set_box_aspect((xlim[1]-xlim[0], ylim[1]-ylim[0], zlim[1]-zlim[0]))
        ax.text2D(0.05, 0.95, f"{'Initial' if left else 'Final'} structure ({sym.international})", fontsize=10, transform=ax.transAxes)
        if show_conventional:
            ax.text2D(0.05, 0.91, "Dark arrows represent its conventional", fontsize=8, transform=ax.transAxes)
            ax.text2D(0.620, 0.91, "a", color='#666666', fontsize=10, transform=ax.transAxes)
            ax.text2D(0.653, 0.91, "b", color='#888888', fontsize=10, transform=ax.transAxes)
            ax.text2D(0.689, 0.91, "c", color='#aaaaaa', fontsize=10, transform=ax.transAxes)
        if left:
            if label is not None: ax.text2D(0.05, 0.10, label, fontsize=8, transform=ax.transAxes)
            ax.text2D(0.05, 0.05, f"Light arrows represent the shuffle, whose period contains {len(p)} atoms:", fontsize=8, transform=ax.transAxes)
        else:
            for i, s in enumerate(species_unique):
                ax.text2D(0.05 + 0.1 * i, 0.05, f"{counts[i]:d}{s}", color=colors_dark(i), fontsize=8, transform=ax.transAxes)

    fig.subplots_adjust(left=0, bottom=0, right=1, top=1, wspace=0, hspace=0)
    plt.show()
    return

def _species_to_poscar(species: NDArray[np.str_]) -> tuple[NDArray[np.str_], NDArray[np.int32]]:
    _, sp_idx, sp_inv, sp_counts = np.unique(species, return_index=True, return_inverse=True, return_counts=True)
    if np.sum(np.diff(sp_inv) != 0) != sp_idx.shape[0] - 1:
        raise ValueError("Species array is ill-sorted. Please report this bug to wfc@pku.edu.cn.")
    return species[np.sort(sp_idx)], sp_counts

def save_csv(filename, table):
    """Save a summary table of CSM properties to a CSV file.

    Parameters
    ----------
    filename : str
        The name of the CSV file to create.
    table : Table
        A `(data, header)` pair containing the numeric table and the corresponding
        column names.

    Returns
    -------
    None
    """
    data, header = table
    if header[0] != 'csm_id': raise ValueError("The first column of the table must be 'csm_id'.")
    unit = {'csm_id': 1, 'slm_id': 1, 'mu': 1, 'period': 1, 'w': 1, 'rmss': 0.01, 'd': 1, 'angle': np.pi / 180}
    text = {'csm_id': 'csm_id', 'slm_id': '  slm_id', 'mu': '       μ', 'period': '  period', 'w': '       w', 'rmss': '  RMSS/%', 'd': '  RMSD/Å', 'angle': ' angle/°'}
    formatting = {'csm_id': '%8d', 'slm_id': '%8d', 'mu': '%8d', 'period': '%8d', 'w': '%8.1f', 'rmss': '%8.2f', 'd': '%8.4f', 'angle': '%8.3f'}
    np.savetxt(filename, data / np.array([unit[h] for h in header]).reshape(1,-1), fmt=','.join(formatting[h] for h in header), header=','.join(text[h] for h in header))
    return

def _change_cell_indices(species, m0, m):
    """Return a, d such that x_old[i] = x_new[a[i]] + d[i] in the new basis."""
    # Write each old primitive-cell translation as v_new + m @ shift.
    v = int_vec_inside(m0)
    det = v.shape[1]
    adj = (det * la.inv(m)).round().astype(int)
    shift = (adj @ v) // det
    v_new = v - m @ shift

    # int_vec_inside lists copies in lexicographic order. Then both cells
    # sort atoms stably by species, just as in create_common_supercell.
    new_copy = np.argsort(np.lexsort(v_new[::-1]))
    order = np.argsort(np.tile(species, det), kind='stable')
    copy, atom = np.divmod(order, len(species))
    a = np.argsort(order)[new_copy[copy] * len(species) + atom]
    return a, shift.T[copy]

def _npz_pcts(crystA, crystB, slmlist, slm_ind, pct_arrs, q_file=None, to_file=False):
    """Convert PCTs in place between the file basis and the current LLL basis."""
    if len(slmlist) == 0: return np.empty((0,3,3), dtype=int)
    # Each arr_mu follows slm_ind with other multiplicities skipped.
    rows = [[] for slm in slmlist]
    count = [0] * len(pct_arrs)
    mulist = imt_multiplicity(crystA, crystB, slmlist)
    for i in slm_ind:
        mu = mulist[i]
        rows[i].append(count[mu])
        count[mu] += 1

    # Unversioned archives use the old basis. Keep writing that basis so
    # that 2.1.4 can also read new archives, and record it explicitly.
    legacy = q_file is None
    if legacy:
        q_file = np.empty((len(slmlist),3,3), dtype=int)
    elif (q_file.shape != (len(slmlist),3,3) or not np.issubdtype(q_file.dtype, np.integer)
          or not (la.det(q_file).round() == 1).all()):
        raise ValueError("Invalid supercell basis in the NPZ archive.")

    for i, slm in enumerate(slmlist):
        c = _half_cell(crystA, crystB, slm)
        if legacy: q_file[i] = lll_reduce(c, legacy=True)[1]
        if not rows[i]: continue
        q_src, q_dst = q_file[i], lll_reduce(c)[1]
        if np.array_equal(q_src, q_dst): continue
        if to_file: q_src, q_dst = q_dst, q_src

        # Transform both the atom indices and their lattice-vector offsets.
        hA, hB, q = slm
        a, dA = _change_cell_indices(crystA[1], hA @ q_src, hA @ q_dst)
        b, dB = _change_cell_indices(crystB[1], hB @ q @ q_src, hB @ q @ q_dst)
        t = (la.inv(q_dst) @ q_src).round().astype(int)
        arr = pct_arrs[mulist[i]]
        old = arr[rows[i]]
        p = old[:,:,0]
        new = np.empty_like(old)
        new[:,a,0] = b[p]
        new[:,a,1:] = old[:,:,1:] @ t.T + dB[p] - dA
        arr[rows[i]] = new
    return q_file

def save_npz(filename, crystA, crystB, slmlist, slm_ind, pct_arrs, table):
    """Save CSM data and metadata to a `.npz` archive.

    The archive records `crystmatch_version` and the basis `q_sup` for each SLM.
    On disk, PCTs use the 2.1.4 basis for compatibility with older readers.

    Parameters
    ----------
    filename : str
        The name of the archive file to create.
    crystA, crystB : cryst
        The initial and final primitive crystal structures.
    slmlist : (N, 3, 3, 3) array of ints
        The list of SLMs stored in the archive.
    slm_ind : (M,) array of ints
        The indices mapping each stored CSM to its SLM in `slmlist`.
    pct_arrs : list of arrays
        The grouped PCT arrays, organized by multiplicity.
    table : Table
        A `(data, header)` pair containing summary information for the stored CSMs.

    Returns
    -------
    None
    """
    from . import __version__
    metadata = np.array([table.header, crystA, crystB], dtype=object)
    if not pct_arrs[0] == NPZ_ARR_COMMENT: raise ValueError("The first element of 'pct_arrs' should be a placeholder.")
    pct_arrs = [pct_arrs[0]] + [arr.copy() for arr in pct_arrs[1:]]
    q_file = _npz_pcts(crystA, crystB, slmlist, slm_ind, pct_arrs, to_file=True)
    np.savez(filename, *pct_arrs, metadata=metadata, slmlist=slmlist, slm_ind=slm_ind, table=table.data,
             crystmatch_version=__version__, q_sup=q_file)
    return

def load_npz(filename, verbose=True):
    """Load CSM data and metadata from a `.npz` archive.

    Convert PCTs to the current basis. For unversioned archives (through
    2.1.4), reconstruct the file basis with the legacy LLL algorithm.

    Parameters
    ----------
    filename : str
        The name of the archive file to read.
    verbose : bool, optional
        Whether to print a summary of the loaded content.

    Returns
    -------
    crystA : cryst
        The initial primitive crystal structure.
    crystB : cryst
        The final primitive crystal structure.
    slmlist : (N, 3, 3, 3) array of ints
        The stored SLMs.
    slm_ind : (M,) array of ints
        The indices mapping each stored CSM to an element of `slmlist`.
    pct_arrs : list of arrays
        The grouped PCT arrays, organized by multiplicity.
    table : Table
        A summary table loaded from the archive.
    """
    with np.load(filename, allow_pickle=True) as npz:
        header, crystA, crystB = npz['metadata']
        slmlist = npz['slmlist']
        slm_ind = npz['slm_ind']
        max_mu = len([f for f in npz.files if f.startswith('arr_')]) - 1
        pct_arrs = [npz[f'arr_{i}'] for i in range(max_mu+1)]
        data = npz['table']
        version = npz['crystmatch_version'].item() if 'crystmatch_version' in npz else None
        q_file = npz['q_sup'] if version else None
    _npz_pcts(crystA, crystB, slmlist, slm_ind, pct_arrs, q_file)
    if verbose:
        print(f"A total of {len(slmlist)} distinct SLMs and {len(slm_ind)} CSMs are loaded from {filename}.")
        print(f"\tμ   {' '.join(f'{mu:5d}' for mu in range(1,max_mu+1))}")
        print(f"\t#CSM{' '.join(f'{arr.shape[0]:5d}' for arr in pct_arrs[1:])}")
    return crystA, crystB, slmlist, slm_ind, pct_arrs, Table(data, header)

def unzip_csm(csm_ind, crystA, crystB, slmlist, slm_ind, pct_arrs):
    """Extract the SLM and PCT of one CSM from grouped archive arrays.

    Parameters
    ----------
    csm_ind : int
        The index of the CSM to extract.
    crystA, crystB : cryst
        The initial and final primitive crystal structures used to determine
        multiplicity.
    slmlist : (N, 3, 3, 3) array of ints
        The stored SLMs.
    slm_ind : (M,) array of ints
        The indices mapping each CSM to its SLM in `slmlist`.
    pct_arrs : list of arrays
        The grouped PCT arrays, organized by multiplicity.

    Returns
    -------
    slm : slm
        The SLM of the selected CSM.
    p : (Z, ) array of ints
        The permutation part of the PCT.
    ks : (3, Z) array of ints
        The class-wise lattice-vector translations of the PCT.
    """
    slm = slmlist[slm_ind[csm_ind]]
    mu = imt_multiplicity(crystA, crystB, slm)
    ind_arr = (imt_multiplicity(crystA, crystB, slmlist[slm_ind[:csm_ind]]) == mu).sum()
    p, ks = unzip_pct(pct_arrs[mu][ind_arr])
    return slm, p, ks

def save_poscar(
    filename: Union[str, None],
    cryst: Cryst,
    crystname: Union[str, None] = None
) -> None:
    """
    Save the crystal structure to a POSCAR file.

    Parameters
    ----------
    filename : str or None
        The name of the file to save, which must not already exist in the current
        directory. If `filename` is None, the POSCAR content is returned as a string
        instead of being written to disk.
    cryst : cryst
        The crystal structure to be saved, consisting of the lattice vectors, species, and positions.
    crystname : str, optional
        A system description to write to the comment line of the POSCAR file. If
        `crystname` is None, a blank comment line is used.

    Returns
    -------
    result : str or None
        The POSCAR content as a string when `filename` is None`; otherwise None after
        the file has been written.
    """
    species_name, species_counts = _species_to_poscar(cryst[1])
    content = crystname if crystname is not None else ""
    content += "\n1.0\n"
    content += "\n".join(f"{v[0]:.12f}\t{v[1]:.12f}\t{v[2]:.12f}" for v in cryst[0].tolist())
    content += "\n" + " ".join(species_name.tolist())
    content += "\n" + " ".join(str(n) for n in species_counts.tolist())
    content += "\nDirect\n"
    content += "\n".join(f"{p[0]:.12f}\t{p[1]:.12f}\t{p[2]:.12f}" for p in cryst[2].tolist())
    if filename is not None:
        f = open(filename, mode='x')
        f.write(content)
        f.close()
        return
    else:
        return content

def nebmake(crystA_sup, crystB_sup, n_im):
    """Interpolate crystal structures along a transition path.

    Parameters
    ----------
    crystA_sup, crystB_sup : cryst
        The initial and final crystal structures with the same atom ordering.
    n_im : int
        The number of intermediate images to generate.

    Returns
    -------
    crystlist : list of cryst
        The full list of interpolated structures, including both endpoints.
    """
    if not (crystA_sup[1] == crystB_sup[1]).all():
        raise ValueError("Atomic species of crystA and crystB must be the same.")
    if (not isinstance(n_im, int)) or n_im < 1:
        raise ValueError("Number of images must be a positive integer.")
    
    cA = crystA_sup[0].T
    cB = crystB_sup[0].T
    pA = crystA_sup[2].T
    pB = crystB_sup[2].T
    s = cB @ la.inv(cA)
    _, sigma, vT = la.svd(s)

    crystlist = []
    tlist = np.linspace(0, 1, n_im+2)
    for t in tlist:
        cI = vT.T @ np.diag(sigma ** t) @ vT @ cA
        pI = pA * (1-t) + pB * t
        crystlist.append((cI.T, crystA_sup[1], pI.T))
    return crystlist

def save_xdatcar(
    filename: str,
    crystA_sup: Cryst,
    crystB_sup: Cryst,
    n_im: int = 50,
    crystname: Union[str, None] = None
) -> None:
    """
    Save the linear interpolation between `crystA` and `crystB` to a single XDATCAR file.
    
    Parameters
    ----------
    filename : str
        The name of the file to save, must not already exist in current directory.
    crystA_sup, crystB_sup : cryst
        The initial and final crystal structures with specified atomic correspondence.
    n_im : int, optional
        Number of images to generate. Default is 50.
    crystname : str, optional
        A system description to write to the comment line of each XDATCAR frame. If
        `crystname` is None, the stem of `filename` is used.

    Returns
    -------
    None
    """
    crystlist = nebmake(crystA_sup, crystB_sup, n_im)
    content = crystname
    for i in range(n_im+2):
        if i > 0: content += '\n'
        if crystname:
            content += crystname
        else:
            content += filename.split(sep='.')[0]
        content += '\n1.0\n'
        content += '\n'.join(f'{v[0]:.12f}\t{v[1]:.12f}\t{v[2]:.12f}' for v in crystlist[i][0].tolist())
        species_name, species_counts = _species_to_poscar(crystA_sup[1])
        content += '\n' + ' '.join(species_name.tolist())
        content += '\n' + ' '.join(str(n) for n in species_counts.tolist())
        content += f'\nDirect configuration= {i+1:.0f}\n'
        content += '\n'.join(f'{p[0]:.12f}\t{p[1]:.12f}\t{p[2]:.12f}' for p in crystlist[i][2].tolist())
    f = open(filename, mode='x')
    f.write(content)
    f.close()
    return
