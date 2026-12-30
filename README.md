# Bi pseudopotential GTH-PBE0-q15 in CP2K: one missing number

Inputs, outputs and scripts behind a CP2K pull request that adds one missing number to the pseudopotential `GTH-PBE0-q15` of Bi (15 valence electrons: 5d, 6s, 6p) in `data/POTENTIAL_UZH_2026.1` and `data/POTENTIAL_UZH_2026.2`.

The d projector has two functions and needs three coefficients, h11, h12 and h22. The CP2K files have only h11 and h12, so CP2K aborts:

    A floating point type object was expected, found <Bi>

The missing value, h22 = -1.05687087357845, is in the original file of the pseudopotential, https://github.com/juerghutter/GTH/blob/master/PBE0/Bi/q15/GTH-PARAMETER (copy: `GTH-PARAMETER_original_Bi_q15`). All other numbers of the entry agree with that file.

![PBE0 equation of state of BiF3](figures/fig_bif3.png)

PBE0 total energy of cubic BiF3 (space group Fm-3m) against the lattice constant. "All electrons": FHI-aims, scalar-relativistic (atomic ZORA). "GTH-PBE0-q15": CP2K with the completed entry. Points: calculations; lines: cubic polynomials in V^(-2/3).

| BiF3, PBE0 | lattice constant (Å) | bulk modulus (GPa) |
|---|---|---|
| all electrons, FHI-aims | 5.711 | 146.2 |
| CP2K, GTH-PBE0-q15 completed | 5.719 | 145.0 |

## Folders

- `bi_atom/current_master`, `bi_atom/with_the_pull_request`: Bi atom with PBE0 before (CP2K aborts) and after.
- `cp2k_BiF3`: CP2K calculations of BiF3 with PBE (`*_start`) and PBE0, exact exchange with RI-RS. The folder names are the lattice constants divided by 5.654 Å. The energy is E(PBE, `large` basis) + [E(PBE0) - E(PBE)] (`medium` basis).
- `fhi_aims_BiF3`: the same with FHI-aims, `tight` and `intermediate` settings.
- `BASIS_Bi_F`: uncontracted Gaussian basis sets of the CP2K calculations.
- `regtest`: the new regression test, ten runs (0.33 to 0.41 s).
- `figures`: the figure and its script.
