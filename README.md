# MoleditPy TURBOMOLE Input Generator Plugin

[![Tests](https://github.com/HiroYokoyama/moleditpy_turbomole_input_generator/actions/workflows/tests.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_turbomole_input_generator/actions/workflows/tests.yml)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_turbomole_input_generator?label=version)](https://github.com/HiroYokoyama/moleditpy_turbomole_input_generator/tags)

A plugin for MoleditPy that writes [TURBOMOLE](https://www.turbomole.org/) input for the molecule in
the editor: the `coord` and `control` files that make up a TURBOMOLE job
directory.

Open it from **Export → TURBOMOLE Input...** (or the Plugins menu),
choose the settings, preview the `control` and `coord` files, and save
the job directory.

## What it generates

| Setting | Choices |
|---|---|
| Method | HF (no `$dft` group), SVWN, BLYP, BP86, B3LYP, BHLYP, PBE, PBE0, TPSS, TPSSh (incl. the `_Gaussian` B3LYP/SVWN variants) — manual spellings only |
| Basis set | def2 family (SV(P), SVP, TZVP, TZVPP, QZVP, QZVPP) plus the older def-/bare families (def-SVP, def-TZVP, SVP, TZVP, QZVP, …) |
| Job type | Single point, geometry optimisation, frequencies |
| Dispersion | DFT-D3 (zero / BJ damping / BJ + three-body), DFT-D4 |
| RI approximation | `$rij` + `$ricore` + `jbas` in `$atoms`, MARI-J (`$marij`) |
| Correlated | RI-MP2, CC2, ADC(2), CCS, CIS, CIS(D) via `$ricc2`, with SCS/SOS (MP2), `$freeze`, `$maxcor`, `$excitations` |
| Excited states | TDDFT via escf: RPA (`$scfinstab rpas`/`rpat`) or TDA/CIS (`ciss`/`cist`), `urpa`/`ucis` for open shells, `$soes` |
| Open shell | `$uhf`, explicit `$closed shells` occupation (C1) |
| SCF help | `$scfdamp` for difficult cases |
| Solvent | COSMO (`$cosmo`, optional `epsilon=` / `solvent=`), COSMO-RS file (`$cosmo_out`) |
| Properties | Population analysis (`$pop npa` / `wiberg`), grid output (`$pointval`, incl. Gaussian cube via `fmt=cub`) |
| Charge / multiplicity | `$atomdens total_charge= unpaired=` |

The SCF density convergence is tightened automatically when a
correlated or TDDFT run is requested (`$denconv 1.0e-06` before ricc2,
`1.0e-07` before escf, as the manual recommends), unless you set
`$denconv` yourself in the settings object.

## Running the job

A TURBOMOLE job type is chosen by the program you run, not by a keyword
in `control`:

```bash
# Single point
dscf > dscf.out          # or: ridft > ridft.out   (with RI)

# Geometry optimisation (the jobex script)
jobex > jobex.out        # or: jobex -ri          (with RI)
jobex -level cc2 > jobex.out   # at the RI-MP2 or CC2 level

# Vibrational frequencies, after a converged SCF / optimisation
aoforce > aoforce.out    # HF and DFT
ricc2 > ricc2.out        # RI-MP2 and CC2: gradient first, then
NumForce -central -level cc2 > numforce.out

# Correlated single point (RI-MP2 / CC2 / ...), after the SCF
ricc2 > ricc2.out

# TDDFT excitation energies, after the SCF
escf > escf.out
```

## ⚠️ Coordinates are converted to bohr — read this

TURBOMOLE's `coord` file uses **bohr** (atomic units), while MoleditPy
works in Ångström, so the plugin converts the coordinates
(1 Å = 1.8897261246257702 bohr). This follows the manual's `x2t`
conversion route, but the manual states the bohr unit only indirectly,
and **v0.1.0 has not been tested against a real TURBOMOLE executable**
(no licence is available to the author). Please sanity-check the
geometry of your first calculation (e.g. compare a bond length in the
TURBOMOLE output with the editor) before trusting the inputs.

Every keyword the plugin emits was verified against the official
TURBOMOLE manual; see [design.md](design.md) for the verified table,
sources, and the list of deliberately excluded (unverified) keywords.

## Notes

- Hartree–Fock is requested by *omitting* the `$dft` group — there is
  no `functional hf` in TURBOMOLE.
- A ricc2 model (RI-MP2, CC2, ...) is always written with a
  Hartree–Fock reference, without `$dft` and dispersion. Geometry
  optimisation is offered for RI-MP2 and CC2, without RI-J, because
  ricc2 has no gradients for an RI-J reference.
- `jobex`'s default optimiser differs between TURBOMOLE versions
  (statpt in 8.0, aiopt in 8.1); the plugin does not promise one.
- The explicit `$closed shells` occupation is derived from the
  electron count (ΣZ − charge); for elements beyond Kr the def2 basis
  sets use ECPs, so check the occupation before running heavy-element
  systems.
- Functionals whose control-file spelling could not be verified
  verbatim in the manual (e.g. M06-2X, CAM-B3LYP, B97-D) are
  deliberately not offered.

## License

LGPL-3.0-or-later. See `LICENSE`, `COPYING` and `LICENSING.md`.
