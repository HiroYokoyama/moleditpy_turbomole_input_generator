# Design — TURBOMOLE Input Generator v0.1.0

Every keyword spelling emitted by this plugin was verified against the
official TURBOMOLE manual (`manual.turbomole.org`, v8.0/v8.1). The full
research notes are in
`~/workspace/qchem-turbomole-generators/design/turbomole_manual_scope.md`
(prepared 2026-11-28). No TURBOMOLE binary was run; nothing here is
tested against a real executable.

A TURBOMOLE job is a **directory**: a `control` file plus a `coord` file
(referenced via `$coord file=coord`). The job type is chosen by the
module run afterwards, not by a keyword.

## Verified scope (what the generator emits)

| Item | Spelling | Manual source |
|---|---|---|
| coord file | `$coord` … `x y z element` (lower-case symbol last) … `$end` | §3.1 (8.1), 8.1 example set |
| Fixed atoms | trailing `f` after the element symbol | §3.1 (8.1) |
| Charge / unpaired | `$atomdens total_charge=<n> unpaired=<m>` | §3.1 (8.1) |
| Title | `$title` + free-text line | §3.1 (8.1), §25.2.1 |
| Symmetry | `$symmetry c1` (default) | §3.1 / keyword lists |
| Basis (global) | `$atoms` + `basis =<name>` (name not preceded by atom symbol in the global part) | §25.2.1 (8.1) |
| Aux basis (RI) | `jbas =<name>` inside `$atoms`; same def2 name as the orbital basis is the manual's own pattern; if omitted, aux basis is auto-assigned from the orbital basis name | §25.2.1 (8.1), §5.11.2 (8.1) |
| Basis names | def2 family, all six: `def2-SV(P)`, `def2-SVP`, `def2-TZVP`, `def2-TZVPP`, `def2-QZVP`, `def2-QZVPP`; older families `def-SV(P)`, `def-SVP`, `def-TZVP`, `def-TZVPP`, `SV(P)`, `SVP`, `TZVP`, `TZVPP`, `QZVP`, `QZVPP` — verbatim | §4.2 (8.1) |
| HF | **no `$dft` group at all** — HF/SCF is the default | §3.3 (8.0), §3.1 (8.1) |
| DFT | `$dft` + `functional <name>` + `gridsize m3` (default) | §25.2.10/25.2.11 (8.0/8.1) |
| Functionals | the §25.2.10 "useful functionals" list verbatim: `s-vwn`, `s-vwn_Gaussian`, `b-lyp`, `b-p`, `b3-lyp`, `b3-lyp_Gaussian`, `bh-lyp`, `pbe`, `tpss`, `tpssh` | §25.2.10 (8.0) |
| PBE0 | emitted as `PBE0`, the exact case of the manual's §6.3 list (see flag below) | §6.3 (8.0) |
| Dispersion | `$disp3` (zero damping), `$disp3 -bj`, `$disp3 bj abc` (three-body), `$disp4`; only one dispersion keyword per control file | §6.8 (8.0) |
| SCF | `$scfconv <int>`, `$scfiterlimit <int>`, `$denconv <real>` | §25.2.10/25.2.11 |
| SCF damping | `$scfdamp start=1.500 step=0.050 min=0.500` — the values the manual suggests for difficult cases (defaults are .500/.050/.100) | §25.2.10 (8.0) |
| RI | `$rij` (current spelling) + `$ricore <MB>`; run with `ridft` / `jobex -ri` | §25.2.10/25.2.11, §3.1 (8.1) |
| MARI-J | bare `$marij` (its options have defaults); emitted only with RI on — the manual's MARI-J section ties it to the RI-J run | §25.2.10 (8.0) |
| Open shell | bare `$uhf` (directs a UHF run, overwrites closed-shell occupation) | §25.2.10 (8.0) |
| Occupation | `$closed shells` + `a 1-<nocc> ( 2)` in C1 (irrep label `a`), nocc from the electron count — see ECP flag below | §25.2.10 (8.0) |
| Correlated | `$ricc2` group with one model line: `mp2`, `cc2`, `adc(2)`, `ccs`, `cis`, `cis(d)`; Hartree-Fock reference (no `$dft`, no dispersion keyword); run module `ricc2` after the SCF | §25.2.23 (8.0), §9.3 (8.0) |
| Spin scaling | `scs` / `sos` lines inside `$ricc2` (MP2 only) | §25.2.23 (8.0) |
| ricc2 geoopt | `geoopt model=mp2` / `geoopt model=cc2` inside `$ricc2` when the job type is optimisation; run with `jobex -level cc2` (RI-MP2 too, §9.3), never with `-ri`: ricc2 gradients need a reference without RI-J. The other models are refused | §25.2.23 (8.0) |
| Frozen orbitals | `$freeze` + `defcore` (per-element default frozen core) or `implicit core=<n>`; correlated runs only | §25.2.4 (8.1), §9.3 (8.0) |
| ricc2 memory | `$maxcor <MB>`; correlated runs only | §9.3 (8.0), §25.2.23 (8.0) |
| ricc2 excitations | `$excitations` + `irrep=a multiplicity=1|3 nexc=<n>` (C1 irrep `a`) | §25.2.23 (8.0) |
| Correlating aux basis | **not emitted**: with `$cbas` absent the aux basis is auto-assigned with the same name as the orbital basis | §9.3 (8.0) |
| Auto `$denconv` | correlated run → `1.0e-06`, TDDFT run → `1.0e-07`, unless explicitly set (manual-recommended SCF tightening before ricc2 / escf) | §9.3 (8.0), §8.4 (8.1) |
| TDDFT (escf) | `$scfinstab rpas` (RPA, singlet) / `rpat` (triplet), `ciss` / `cist` (TDA), and `urpa` / `ucis` for a spin-unrestricted reference (§8.4.6, 8.0); `$soes` + `all <n>`; run module `escf` after the SCF | §25.2.20 (8.1), §8.4 (8.1) |
| COSMO | bare `$cosmo` (manual-recommended), optionally `epsilon=`, `solvent=`, `refind=` inside the group | §25.2.14 (8.0), §21.2 (8.0) |
| COSMO-RS | `$cosmo_out file=result.cosmo` on one line (the .cosmo file COSMOtherm reads); needs COSMO on | §25.2.15 (8.1) |
| Population | `$pop npa`, `$pop wiberg` (separate lines, as in the manual's example) | §25.2.31 (8.1) |
| Grid output | bare `$pointval` (density → td.plt), `$pointval fmt=cub` (Gaussian cube), `$pointval pot` (electrostatic potential) | §25.2.31 (8.1) |
| Optimisation | same control as SP + `$optimize` with documented defaults (`internal on`, `cartesian off`, §25.2.26) + `$forceapprox file=forceapprox` (§25.2.5); run with `jobex` / `jobex -ri` (§5.1) | as cited |
| Frequencies | post-SCF module run: `aoforce` (analytic, HF/DFT) or, for RI-MP2 and CC2, `NumForce -central -level cc2` after a `ricc2` run with the `geoopt` line (it needs the file `gradient`; ch. 15.1) | Ch. 15 (8.0), §25.2.17 |

The generator returns `{"coord": ..., "control": ...}` only: basis and
auxiliary basis are referenced by library name in `$atoms`, so no
separate `basis`/`auxbasis` files are required from the generator (in a
normal workflow those are written by `define`/the programs).

### Note on TDDFT verification

An earlier draft of this design excluded `$scfinstab` because it was
only found in a pre-8.0 appendix. That exclusion is superseded:
§25.2.20 of the **current** (8.1) manual is the escf keyword page and
documents `$scfinstab`, `$soes`, `$rpacor` and `$spectrum` directly, so
TDDFT via escf is included on current-manual evidence.

## Flags (read before trusting the output)

- **Å → bohr conversion is the highest-risk assumption.** `$coord`
  values are in bohr, but no single explicit manual sentence stating
  this was found; the unit follows from the manual's `x2t`
  xyz→coord conversion route and §3.1.1's bohr tolerance. The generator
  converts with 1 Å = 1.8897261246257702 bohr. **Confirm with a real
  TURBOMOLE run.**
- **`pbe0` lower-case is NOT verified.** §6.3 lists `PBE0`. The
  generator emits `PBE0` exactly as listed; it never emits `pbe0`.
- **No default optimiser is promised for `jobex`.** TURBOMOLE 8.0
  (§5.1) describes statpt as jobex's default; 8.1 (§5.3) names aiopt.
  The generator only documents `jobex` / `jobex -ri` / `jobex -level cc2`.
- **`$closed shells` counts all electrons.** The occupation is derived
  from ΣZ − charge, but def2 basis sets carry ECPs for elements beyond
  Kr, where the explicit occupation would overcount. The option is
  offered for light-element systems; check heavy-element inputs by
  hand. (The same caveat is in the README.)
- **`$marij` wording conflict.** The MARI-J section of §25.2.10 says it
  "requires setting of the `$ridft` keyword", while the RI section of
  the same page calls `$ridft` obsolete ("use $rij instead"). The
  generator emits `$rij` + `$marij` as separate keywords and never the
  obsolete `$ridft`.
- **`$soes` layout.** §25.2.20 documents `$soes all <n>`; the generator
  writes it in the group layout used by the manual's other multi-line
  groups (`$soes` line, then an indented `all <n>` line).

## Excluded / unverified (deliberately not emitted)

- `functional hf` — does not exist; HF is the no-`$dft` default.
- `$ridft` — obsolete spelling ("use $rij instead", §25.2.10).
- **Functionals listed by display name only** — §6.3 (8.0) names M06-2X,
  CAM-B3LYP, B2-PLYP, B97-D and others, but their control-file
  spellings were not found verbatim in the manual, so they are not
  offered (same rule that keeps `pbe0` lower-case out).
- Older dispersion forms `$disp` / `$olddisp` — documented in §6.8 but
  superseded by `$disp3`/`$disp4`; not offered.
- `$pointval mo <list>` — documented, but the MO list format was not
  verified verbatim; the density/ESP modes cover the famous uses.
- `$alpha shells` / `$beta shells` — documented (§25.2.10) but their
  per-irrep ranges need symmetry-adapted occupations the generator
  cannot derive in C1 beyond the closed-shell case; `$uhf` +
  `$atomdens unpaired=` cover open shells.
- DCOSMO-RS — the method exists (§21.2.2, 8.0) but its control
  keywords were not verified; only the COSMO-RS *output file*
  (`$cosmo_out`) is emitted.
- COSMO cavity expert parameters (`nppa`, `nspa`, `disex`, `routf`,
  `cavity closed`, …) — verified to exist (§25.2.14) but excluded from
  the UI; `$cosmo_atoms` radii are left to the manual defaults.
- `$rpacor` / `$spectrum` (escf memory / spectrum file) — documented
  (§25.2.20) but left at defaults; not exposed in v0.1.0.

## Alignment with the non-Pro input generators

References read read-only on 2026-11-28: the single-file generators in
the `moleditpy-plugins` registry repo (Psi4, NWChem, MOPAC, GAMESS
non-Pro — all one pattern) and the repo-based generators
`moleditpy_quantum_espresso_input_generator` and
`moleditpy_cp2k_input_generator` (cloned read-only). This plugin is a
standalone repo like the latter, so their package conventions take
precedence where the two generations differ.

Aligned:

- **Form factor** — package (`turbomole_input_generator/` with
  `generator.py` + `gui.py`), like QE/CP2K/VASP; not a single file.
- **Metadata** — `PLUGIN_`-prefixed fields in `__init__.py`, including
  `PLUGIN_CATEGORY = "Export"` and
  `PLUGIN_SUPPORTED_MOLEDITPY_VERSION` (the exact name both
  generations use).
- **Entry points** — both `run(main_window)` (host's automatic
  Plugins-menu item) and `initialize(context)`, as in QE/CP2K.
- **Menu registration** — `initialize()` registers
  `context.add_export_action("TURBOMOLE Input...", ...)` (Export
  menu), replacing the earlier `Extensions/...` menu action; a
  fallback to `add_menu_action` remains for hosts without it.
- **Molecule access** — `context.current_molecule` first, then
  `get_current_molecule()`, then the main window's `current_mol`
  (the single-file generators' route). RDKit-style molecules are
  read by duck-typing (`GetAtoms`/`GetConformer`), and charge /
  multiplicity are derived from formal charges and radical electrons
  with the Psi4 generator's parity rule (triplet O2 is not written
  as a singlet).
- **Dialog** — window title `"<PLUGIN_NAME> v<PLUGIN_VERSION>"` (QE
  style), min/max buttons + size grip (Psi4 style), titled
  `QGroupBox` sections with `QFormLayout`, live preview refreshed by
  every control, a "Reset/Refresh Preview" button, and a bold
  "Save ..." button.
- **README structure** — badges, "What it generates", "Running the
  job", caveats, notes, licence — following the QE README's shape.

Deliberate differences (with reasons):

- **Save flow is a directory picker, not `QFileDialog.getSaveFileName`.**
  A TURBOMOLE job is a directory whose files have fixed,
  program-mandated names (`coord`, `control` — no extensions), so
  there is no file name or extension to choose. This replaces the
  house default-name pattern (`<base>.dat`, `nwchem_job.nw`, …),
  which has no TURBOMOLE analogue.
- **Preview is read-only and tabbed (control / coord).** The
  single-file generators let users edit the one preview before
  saving; here two files must stay consistent with the settings, so
  both previews are generated views, not editors.
- **No presets / persisted settings in v0.1.0.** The single-file
  generators keep a presets JSON beside the plugin and QE/CP2K use
  context save/load handlers. This plugin starts stateless; which
  settings are worth persisting should follow real use.
- **No "Submit to Cluster" button.** Both reference generations can
  hand a *single file* to Job Manager's `submit_file`; a TURBOMOLE
  job is a directory, and Job Manager's directory submission route
  was not verified, so the button is omitted rather than faked.
- **Version scheme is semver `0.1.0`**, like the other repo-based
  generators (QE 0.14.0, CP2K 0.12.0), not the single-file
  generators' date versions (2026.11.14) — those are assigned by the
  registry for in-registry files.
- **Extra metadata fields kept** — `PLUGIN_SUPPORTED_PYTHON_VERSION`
  and `PLUGIN_LICENSE` are not in the QE/CP2K `__init__.py`, but the
  registry's plugins.json carries both fields, so keeping them costs
  nothing and matches the registry record.
