# Changelog

## Unreleased
* `examples/06_gamess.py`: CAMM from GAMESS-US outputs (energies by rank and by pairs of atoms, rigid scan,
  potential and field, HF and MP2 moments).

## 0.3.0 (2026-12-29)
* New authors: K. M. Langner, W. Beker, P. Kędzierski. The repository moved to
  github.com/openmultipole/openmultipole.
* Renamed (camm-pyscf → openmultipole): the package `camm_pyscf` is now `openmultipole` and the class `DMTP` is `DistributedMultipoles`. The old
  names still work (`import camm_pyscf` with a `DeprecationWarning`).
* `read_gamess`: CAMM from GAMESS-US output files as `DistributedMultipoles` objects. This replaces pymolecule (K. M. Langner, W. Beker,
  P. Kędzierski), whose history is imported; `docs/gamess.md` lists the corresponding functions and the errors
  of pymolecule that affect results.
* `multipole_field`, `DistributedMultipoles.field`: electric field of a set of moments.
* `multipole_energy_pairs`: interaction energy resolved by pairs of sites and by the ranks of both moments.
* `rotate_moments` (and the rigid transformations of `DistributedMultipoles`) work above rank 4.
* Documentation: `docs/Theory.md` (definitions and formulas of all models) and `docs/References.md`.

## 0.2.1 (2026-12-10)
* `camm` and `cabmm` compute the moment integrals only for the rows (and, for bonds, the columns) of the
  basis functions of the atom or bond in question (`shls_slice`).  The total integral cost is now that of one
  set of moment integrals; about 30 times faster for a 32-atom molecule.

## 0.2.0 (2026-12-10)
* `DMTP` objects for distributed multipoles: rigid transformations (rotation of the Cartesian moment tensors,
  translation, Kabsch superposition onto a new structure), recentring, molecular moments, potentials,
  `interaction(A, B)` resolved by R^-(L+1) (Coulomb couplings for transition sets) and `rigid_scan`.
* New models: `cabmm` (cumulative atomic and bond multipole moments), `lmtp` (localized orbital multipoles,
  Boys/Pipek-Mezey/Edmiston-Ruedenberg), `esp_charges` (Merz-Kollman ESP charges; TrESP for transition
  densities with `nuclear=False`); `camm_dmtp` wraps `camm`.
* Reading and writing the 'coulomb' format of Coulomb.py/LIBBBG (`read_clmb`, `DMTP.write_clmb`), primitive
  and traceless forms, so that existing distributions (CAMM, ChelpG, SolCAMM, SolCHELPG, SolMMM) can be used;
  lossless `.npz` files (`DMTP.save`, `DMTP.load`).
* `electrostatic_potential(..., nuclear=False)` for densities without nuclei.

## 0.1.0 (2026-12-09)
First public version: CAMM/TrCAMM, multipole and exact electrostatic energies and potentials, relaxed and
unrelaxed TDDFT densities, spinor CAMM for two-component X2C, picture-change-corrected CAMM for sfX2C.
