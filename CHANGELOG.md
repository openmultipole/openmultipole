# Changelog

## Unreleased
* `pymolecule` (K. M. Langner, W. Beker, P. Kędzierski) is now a part of the library: it reads CAMM from GAMESS-US
  output files, gives them as `DMTP` objects and keeps the interface of the original scripts. The Fortran code is
  replaced by the functions of `camm_pyscf`. The PDB reader, the fitting of planes and the command line are left out.
  Corrected with respect to the original:
  * additive moments (`CUM=.FALSE.`) were used as if they were cumulative; they are now converted;
  * `energy2D` in the default truncation, `energy1D` with `full=1`, and all energies with `full=1` above rank 8;
  * the centre of mass, and therefore the additive and molecular moments about it; `createCAMM`; given origins;
  * output files with more than six geometries, which could not be read;
  * output files with moments at bond midpoints (`IBOND=1`), and saving and loading PYCAMM files;
  * asking for a higher rank than available is an error instead of a crash.
* `multipole_energy_pairs`: interaction energy resolved by pairs of sites and by the ranks of both moments.
* `rotate_moments` (and the rigid transformations of `DMTP`) work above rank 4.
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
