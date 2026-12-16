# Python API

| Data type | Structure | Description |
| --- | --- | --- |
| `cryst` | `(lattice, species, positions)` | The **rows** of `lattice` are the cell vectors. For `Z` atoms, `species` has shape `(Z,)` and `positions` contains fractional coordinates of shape `(Z, 3)`. |
| `slm` | `(hA, hB, q)` | A [sublattice match](https://arxiv.org/abs/2305.05278) (SLM) described by an integer-matrix triplet (IMT). Each matrix has shape `(3, 3)`. |
| PCT | `(p, ks)` | A permutation `p` of shape `(Z,)` and class-wise translations `ks` of shape `(3, Z)` in a supercell of `Z` atoms. |
| CSM | `(slm, p, ks)` | A crystal-structure match (CSM) between two given primitive structures. The SLM determines the supercells and the PCT determines the atom-to-atom correspondence. |

For the supercells returned by [`create_common_supercell`](#crystmatch.create_common_supercell), atom `i` in the initial supercell maps to fractional coordinates `crystB_sup[2][p[i]] + ks[:, i]` in the final supercell, before any overall translation.

## Reading a CSM from an NPZ file

In the [tutorial example](index.md#enumerating-representative-csms), each SLM has one representative CSM. In general, several CSMs can share an SLM. For a zero-based CSM index `i`, the corresponding SLM is `slmlist[slm_ind[i]]`.

```python
import crystmatch as cm

a, b, slmlist, slm_ind, pct_arrs, table = cm.load_npz("CSMLIST-m2s0.4.npz")
if len(slm_ind):
    slm, p, ks = cm.unzip_csm(0, a, b, slmlist, slm_ind, pct_arrs)
    slm, p, ks = cm.primitive_shuffle(a, b, slm, p, ks)
    print("Period in atoms", len(p))
    print("RMSD in Å", cm.csm_distance(a, b, slm, p, ks))
```

[`unzip_csm`](#crystmatch.unzip_csm) locates the PCT in `pct_arrs[mu]`, where `mu` is the multiplicity of the SLM. [`unzip_pct`](#crystmatch.unzip_pct) unpacks a single `(Z, 4)` array into `p` and `ks`.

The example uses equal weights and `l=2`. To reproduce a distance computed with other settings, pass the same `weight_func` and `l` to [`csm_distance`](#crystmatch.csm_distance). The stored values and column names are available as `table.data` and `table.header`.

::: crystmatch
    handler: python
    options:
        docstring_style: numpy
        show_root_heading: true
        show_source: false
        members_order: source
        show_submodules: false
