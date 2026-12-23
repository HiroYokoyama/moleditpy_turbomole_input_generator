"""Pure-Python TURBOMOLE input generation (no Qt imports).

A TURBOMOLE job is a *directory* of files, not a single input file: a
``coord`` file with the geometry and a ``control`` file that references it
via ``$coord file=coord``.  The job type is chosen by the module run
afterwards (``dscf``/``ridft`` for a single point, ``jobex`` for an
optimisation, ``aoforce``/``NumForce`` for frequencies, ``ricc2`` for
RI-MP2/CC2, ``escf`` for TDDFT), not by a keyword.

Every keyword spelling emitted here was verified against the official
TURBOMOLE manual (manual.turbomole.org, v8.0/v8.1); see ``design.md`` in
the repository root for the verified table, sources and the excluded
(unverified) list.

.. warning::
   ``$coord`` values are in **bohr**.  MoleditPy geometries are in
   Angstrom, so coordinates are converted with ``ANGSTROM_TO_BOHR``.
   The manual establishes the bohr unit through the ``x2t`` conversion
   route rather than one explicit sentence; this conversion is the
   plugin's highest-risk assumption and must be confirmed by a real
   TURBOMOLE run before the inputs are trusted blindly.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

#: Angstrom -> bohr conversion factor (1 / 0.529177210903).
ANGSTROM_TO_BOHR = 1.8897261246257702

#: Element symbols by atomic number (index 0 unused), for int inputs.
_ELEMENTS = [
    "",
    "h", "he",
    "li", "be", "b", "c", "n", "o", "f", "ne",
    "na", "mg", "al", "si", "p", "s", "cl", "ar",
    "k", "ca", "sc", "ti", "v", "cr", "mn", "fe", "co", "ni", "cu", "zn",
    "ga", "ge", "as", "se", "br", "kr",
    "rb", "sr", "y", "zr", "nb", "mo", "tc", "ru", "rh", "pd", "ag", "cd",
    "in", "sn", "sb", "te", "i", "xe",
    "cs", "ba", "la", "ce", "pr", "nd", "pm", "sm", "eu", "gd", "tb", "dy",
    "ho", "er", "tm", "yb", "lu", "hf", "ta", "w", "re", "os", "ir", "pt",
    "au", "hg", "tl", "pb", "bi", "po", "at", "rn",
]

#: UI label -> value of the ``functional`` line in the ``$dft`` group.
#: HF maps to None: there is no ``functional hf`` -- Hartree-Fock is the
#: default when the ``$dft`` group is omitted entirely.
#: Spellings are the manual's "useful functionals" list (section
#: 25.2.10, 8.0) verbatim, except "PBE0", which is emitted in the exact
#: case used by the manual's functional list (section 6.3); the
#: lower-case form "pbe0" was NOT verified verbatim on
#: manual.turbomole.org, so it is not used.
FUNCTIONALS = {
    "HF": None,
    "SVWN": "s-vwn",
    "SVWN (Gaussian)": "s-vwn_Gaussian",
    "BLYP": "b-lyp",
    "BP86": "b-p",
    "B3LYP": "b3-lyp",
    "B3LYP (Gaussian)": "b3-lyp_Gaussian",
    "BHLYP": "bh-lyp",
    "PBE": "pbe",
    "PBE0": "PBE0",
    "TPSS": "tpss",
    "TPSSh": "tpssh",
}

#: Basis set names, verbatim from the manual (section 4.2, 8.1): the
#: def2 family (six members) plus the famous older def-/bare families.
BASIS_SETS = [
    "def2-SV(P)", "def2-SVP", "def2-TZVP", "def2-TZVPP",
    "def2-QZVP", "def2-QZVPP",
    "def-SV(P)", "def-SVP", "def-TZVP", "def-TZVPP",
    "SV(P)", "SVP", "TZVP", "TZVPP", "QZVP", "QZVPP",
]

#: Job types understood by the generator.  "opt" and "freq" mostly change
#: the run instructions, not the control file (see design.md).
JOB_TYPES = ["sp", "opt", "freq"]

#: Dispersion correction modes (section 6.8, 8.0).  Only one dispersion
#: keyword may appear in a control file.
DISPERSION_MODES = ["none", "disp3", "disp3-bj", "disp3-bj-abc", "disp4"]

#: Correlated methods handled by the ricc2 module (section 25.2.23,
#: 8.0); the value is the model line inside the ``$ricc2`` group.
CORR_METHODS = ["none", "mp2", "cc2", "adc(2)", "ccs", "cis", "cis(d)"]

#: ricc2 models with ground-state gradients (section 25.2.23, 8.0), i.e.
#: the ones ``jobex -level cc2`` can optimise.
CORR_GRADIENT_METHODS = ("mp2", "cc2")

#: Spin-scaling modes inside ``$ricc2`` (MP2 only, section 25.2.23).
SCS_MODES = ["none", "scs", "sos"]

#: Frozen-orbital modes for correlated runs (section 25.2.4, 8.1).
FREEZE_MODES = ["none", "defcore", "implicit"]

#: TDDFT routes via the escf module (section 25.2.20, 8.1): the value is
#: the ``$scfinstab`` argument for singlet excitations.
TDDFT_MODES = ["none", "rpa", "tda"]

#: ``$pointval`` output modes (section 25.2.31, 8.1).
POINTVAL_MODES = ["none", "dens", "cube", "esp"]

#: Population analysis modes (section 25.2.31, 8.1).
POP_MODES = ["none", "npa", "wiberg", "both"]


def element_symbol(atom) -> str:
    """Return the lower-case element symbol for an atom spec.

    Accepts an element string ("C", "c"), an atomic number, or a mapping /
    object with an ``element`` / ``symbol`` entry.
    """
    if isinstance(atom, dict):
        atom = atom.get("element", atom.get("symbol"))
    elif not isinstance(atom, (str, int)):
        atom = getattr(atom, "element", getattr(atom, "symbol", atom))
    if isinstance(atom, int):
        if not 0 < atom < len(_ELEMENTS):
            raise ValueError(f"Unsupported atomic number: {atom}")
        return _ELEMENTS[atom]
    symbol = str(atom).strip().lower()
    if symbol not in _ELEMENTS:
        raise ValueError(f"Unsupported element symbol: {atom!r}")
    return symbol


def atomic_number(atom) -> int:
    """Return the atomic number for an atom spec (see element_symbol)."""
    return _ELEMENTS.index(element_symbol(atom))


def atom_xyz(atom) -> tuple[float, float, float]:
    """Extract (x, y, z) in Angstrom from a mapping or object atom spec."""
    if isinstance(atom, dict):
        if "xyz" in atom:
            x, y, z = atom["xyz"]
        else:
            x, y, z = atom["x"], atom["y"], atom["z"]
    else:
        xyz = getattr(atom, "xyz", None)
        if xyz is not None:
            x, y, z = xyz
        else:
            x, y, z = atom.x, atom.y, atom.z
    return float(x), float(y), float(z)


def total_electrons(atoms: Sequence, charge: int) -> int:
    """Total electron count (sum of atomic numbers minus charge)."""
    return sum(atomic_number(atom) for atom in atoms) - charge


@dataclass
class TurbomoleSettings:
    """Settings for one TURBOMOLE job (famous-only scope, v0.1.0)."""

    title: str = ""
    functional: str = "B3LYP"  # key of FUNCTIONALS; "HF" omits $dft; see reference
    basis: str = "def2-SVP"  # one of BASIS_SETS
    job: str = "sp"  # one of JOB_TYPES
    charge: int = 0
    multiplicity: int = 1
    symmetry: str = "c1"
    gridsize: str = "m3"  # $dft gridsize (manual default)
    scfconv: int = 7  # $scfconv (10^-scfconv Hartree)
    scfiterlimit: int | None = None  # $scfiterlimit, emitted if set
    denconv: float | None = None  # $denconv, emitted if set (see below)
    ri: bool = False  # $rij + $ricore + jbas in $atoms
    ricore: int = 500  # $ricore, MB, only used when ri is true
    marij: bool = False  # $marij (multipole-accelerated RI-J; needs ri)
    scfdamp: bool = False  # $scfdamp with the manual's difficult-case values
    uhf: bool = False  # $uhf (unrestricted SCF)
    closed_shells: bool = False  # explicit $closed shells occupation (C1)
    dispersion: str = "none"  # one of DISPERSION_MODES (not with ricc2)
    corr: str = "none"  # one of CORR_METHODS ($ricc2 model)
    scs: str = "none"  # one of SCS_MODES (MP2 only)
    freeze: str = "none"  # one of FREEZE_MODES (correlated runs)
    freeze_core: int = 0  # core orbitals for freeze == "implicit"
    maxcor: int | None = None  # $maxcor, MB (correlated runs)
    exc_states: int = 0  # $excitations nexc for ricc2 excited states
    exc_triplet: bool = False  # $excitations multiplicity=3 instead of 1
    tddft: str = "none"  # one of TDDFT_MODES (escf)
    tddft_triplet: bool = False  # rpat/cist instead of rpas/ciss
    tddft_nstates: int = 5  # $soes all <n>
    cosmo: bool = False  # $cosmo group
    cosmo_epsilon: float | None = None  # epsilon= inside $cosmo
    cosmo_solvent: str | None = None  # solvent= inside $cosmo
    cosmo_refind: float | None = None  # refind= inside $cosmo
    cosmo_out: bool = False  # $cosmo_out file=... (COSMO-RS input)
    pop: str = "none"  # one of POP_MODES ($pop)
    pointval: str = "none"  # one of POINTVAL_MODES ($pointval)
    fixed_atoms: tuple[int, ...] = field(default_factory=tuple)

    def validate(self) -> None:
        if self.functional not in FUNCTIONALS:
            raise ValueError(
                f"Unknown functional {self.functional!r}; "
                f"choose one of {sorted(FUNCTIONALS)}"
            )
        if self.basis not in BASIS_SETS:
            raise ValueError(
                f"Unknown basis set {self.basis!r}; choose one of {BASIS_SETS}"
            )
        if self.job not in JOB_TYPES:
            raise ValueError(f"Unknown job type {self.job!r}; choose one of {JOB_TYPES}")
        if self.multiplicity < 1:
            raise ValueError("Multiplicity must be >= 1")
        if not 1 <= self.scfconv <= 10:
            raise ValueError("$scfconv must be an integer between 1 and 10")
        if self.dispersion not in DISPERSION_MODES:
            raise ValueError(
                f"Unknown dispersion mode {self.dispersion!r}; "
                f"choose one of {DISPERSION_MODES}"
            )
        if self.corr not in CORR_METHODS:
            raise ValueError(
                f"Unknown correlated method {self.corr!r}; "
                f"choose one of {CORR_METHODS}"
            )
        if self.scs not in SCS_MODES:
            raise ValueError(f"Unknown SCS mode {self.scs!r}; choose one of {SCS_MODES}")
        if self.scs != "none" and self.corr != "mp2":
            raise ValueError("$ricc2 scs/sos are only valid with MP2")
        if self.job == "opt" and self.corr != "none":
            if self.corr not in CORR_GRADIENT_METHODS:
                raise ValueError(
                    "Geometry optimisation with ricc2 is available for RI-MP2 "
                    "and CC2 only. Optimise without a ricc2 model first, then "
                    f"run {self.corr} as a single point"
                )
        if self.job == "freq" and self.corr != "none":
            if self.corr not in CORR_GRADIENT_METHODS:
                raise ValueError(
                    "Frequencies with ricc2 are available for RI-MP2 and CC2 "
                    "only: NumForce needs their gradients"
                )
        if self.job in ("opt", "freq") and self.corr != "none":
            if self.ri:
                # The manual excludes RI-J references from ricc2 gradients
                # (only no RI, or RI-JK, which this plugin does not write).
                kind = "optimisations" if self.job == "opt" else "frequencies"
                raise ValueError(
                    f"RI-MP2 and CC2 {kind} need an SCF without RI-J. "
                    "Turn the RI approximation off"
                )
        if self.freeze not in FREEZE_MODES:
            raise ValueError(
                f"Unknown freeze mode {self.freeze!r}; choose one of {FREEZE_MODES}"
            )
        if self.freeze != "none" and self.corr == "none":
            raise ValueError("$freeze is only emitted for correlated (ricc2) runs")
        if self.freeze == "implicit" and self.freeze_core < 0:
            raise ValueError("$freeze implicit core count must be >= 0")
        if self.maxcor is not None and self.corr == "none":
            raise ValueError("$maxcor is only emitted for correlated (ricc2) runs")
        if self.exc_states < 0:
            raise ValueError("$excitations nexc must be >= 0")
        if self.exc_states and self.corr not in ("cc2", "adc(2)", "ccs", "cis", "cis(d)"):
            raise ValueError(
                "$excitations needs a ricc2 excited-state model "
                "(cc2, adc(2), ccs, cis or cis(d))"
            )
        if self.tddft not in TDDFT_MODES:
            raise ValueError(
                f"Unknown TDDFT mode {self.tddft!r}; choose one of {TDDFT_MODES}"
            )
        if self.tddft != "none" and self.tddft_triplet and self.unrestricted:
            raise ValueError(
                "TDDFT triplets are for closed-shell molecules. Excitations of "
                "an unrestricted reference are not separated by spin"
            )
        if self.tddft_nstates < 1:
            raise ValueError("$soes state count must be >= 1")
        if self.marij and not self.ri:
            raise ValueError("$marij is the multipole-accelerated RI-J and needs RI on")
        if self.cosmo_out and not self.cosmo:
            raise ValueError("$cosmo_out (COSMO-RS file) needs COSMO on")
        if self.closed_shells and self.multiplicity != 1:
            raise ValueError("$closed shells is a closed-shell occupation (mult. 1)")
        if self.pop not in POP_MODES:
            raise ValueError(f"Unknown $pop mode {self.pop!r}; choose one of {POP_MODES}")
        if self.pointval not in POINTVAL_MODES:
            raise ValueError(
                f"Unknown $pointval mode {self.pointval!r}; "
                f"choose one of {POINTVAL_MODES}"
            )

    @property
    def unpaired(self) -> int:
        """Number of unpaired electrons for $atomdens (multiplicity - 1)."""
        return self.multiplicity - 1

    @property
    def unrestricted(self) -> bool:
        """Whether the SCF reference is spin-unrestricted."""
        return self.uhf or self.multiplicity != 1

    @property
    def reference(self) -> str:
        """The SCF method written to ``control`` (a key of FUNCTIONALS).

        ricc2 is defined on an RHF or UHF reference, so a ricc2 model
        overrides *functional*: Kohn-Sham orbitals would not give the
        MP2, CC2, ... result that was asked for.
        """
        return "HF" if self.corr != "none" else self.functional

    def effective_denconv(self) -> float | None:
        """The $denconv to emit: explicit value wins; otherwise the
        manual-recommended tightened defaults apply -- 1e-6 or tighter
        before ricc2 (section 9.3) and 1e-7 before escf (section 8.4).
        """
        if self.denconv is not None:
            return self.denconv
        if self.tddft != "none":
            return 1e-7
        if self.corr != "none":
            return 1e-6
        return None


def format_coord(atoms: Sequence, fixed_atoms: Sequence[int] = ()) -> str:
    """Build the ``coord`` file text from atoms given in Angstrom.

    Coordinates are converted to bohr; element symbols are lower-case and
    come last on each line; fixed atoms get a trailing ``f``.
    """
    fixed = set(fixed_atoms)
    lines = ["$coord"]
    for idx, atom in enumerate(atoms):
        x, y, z = (v * ANGSTROM_TO_BOHR for v in atom_xyz(atom))
        line = (
            f"  {x:20.14f}  {y:20.14f}  {z:20.14f}  "
            f"{element_symbol(atom)}"
        )
        if idx in fixed:
            line += " f"
        lines.append(line)
    lines.append("$end")
    return "\n".join(lines) + "\n"


def format_control(atoms: Sequence, settings: TurbomoleSettings) -> str:
    """Build the ``control`` file text for *settings*.

    *atoms* is used for the explicit ``$closed shells`` occupation count
    (derived from the electron count); the control file otherwise only
    references the geometry via ``$coord file=coord``.
    """
    settings.validate()
    lines: list[str] = []
    lines.append("$title")
    lines.append(f"   {settings.title}" if settings.title else "   TURBOMOLE input")
    lines.append("$coord file=coord")
    lines.append(f"$symmetry {settings.symmetry}")
    lines.append("$atoms")
    lines.append(f"   basis ={settings.basis}")
    if settings.ri:
        # Same def2 name for the auxiliary basis is the manual's own
        # pattern; if jbas were omitted TURBOMOLE would assign the
        # auxiliary basis automatically from the orbital basis name.
        lines.append(f"   jbas  ={settings.basis}")
    if settings.charge != 0 or settings.unpaired != 0:
        lines.append(
            f"$atomdens total_charge={settings.charge} unpaired={settings.unpaired}"
        )
    if settings.uhf:
        lines.append("$uhf")
    if settings.closed_shells:
        electrons = total_electrons(atoms, settings.charge)
        if electrons <= 0 or electrons % 2:
            raise ValueError(
                "$closed shells needs a positive even electron count, "
                f"got {electrons}"
            )
        # C1 symmetry: the single irrep is labelled "a" (section 25.2.10).
        lines.append("$closed shells")
        lines.append(f"   a 1-{electrons // 2} ( 2)")
    functional = FUNCTIONALS[settings.reference]
    if functional is not None:
        lines.append("$dft")
        lines.append(f"   functional {functional}")
        lines.append(f"   gridsize {settings.gridsize}")
    # A correlated method describes dispersion itself: with ricc2 the
    # correction would only be counted on top of it.
    dispersion = settings.dispersion if settings.corr == "none" else "none"
    if dispersion == "disp3":
        lines.append("$disp3")
    elif dispersion == "disp3-bj":
        lines.append("$disp3 -bj")
    elif dispersion == "disp3-bj-abc":
        lines.append("$disp3 bj abc")
    elif dispersion == "disp4":
        lines.append("$disp4")
    if settings.ri:
        lines.append("$rij")
        lines.append(f"$ricore {settings.ricore}")
    if settings.marij:
        lines.append("$marij")
    if settings.scfdamp:
        # Values the manual suggests for difficult cases (defaults are
        # start=.500 step=.050 min=.100; section 25.2.10).
        lines.append("$scfdamp   start=1.500   step=0.050   min=0.500")
    lines.append(f"$scfconv {settings.scfconv}")
    if settings.scfiterlimit is not None:
        lines.append(f"$scfiterlimit {settings.scfiterlimit}")
    denconv = settings.effective_denconv()
    if denconv is not None:
        lines.append(f"$denconv {denconv:.1e}")
    if settings.corr != "none":
        lines.append("$ricc2")
        lines.append(f"   {settings.corr}")
        if settings.scs != "none":
            lines.append(f"   {settings.scs}")
        if settings.job != "sp" and settings.corr in CORR_GRADIENT_METHODS:
            lines.append(f"   geoopt model={settings.corr}")
        if settings.freeze == "defcore":
            lines.append("$freeze")
            lines.append("   defcore")
        elif settings.freeze == "implicit":
            lines.append("$freeze")
            lines.append(f"   implicit core={settings.freeze_core}")
        if settings.maxcor is not None:
            lines.append(f"$maxcor {settings.maxcor}")
        if settings.exc_states:
            lines.append("$excitations")
            lines.append(
                "   irrep=a multiplicity="
                f"{3 if settings.exc_triplet else 1} nexc={settings.exc_states}"
            )
    if settings.tddft != "none":
        if settings.unrestricted:
            lines.append(
                "$scfinstab urpa" if settings.tddft == "rpa" else "$scfinstab ucis"
            )
        elif settings.tddft == "rpa":
            lines.append(
                "$scfinstab rpat" if settings.tddft_triplet else "$scfinstab rpas"
            )
        else:
            lines.append(
                "$scfinstab cist" if settings.tddft_triplet else "$scfinstab ciss"
            )
        lines.append("$soes")
        lines.append(f"   all {settings.tddft_nstates}")
    if settings.cosmo:
        lines.append("$cosmo")
        if settings.cosmo_solvent:
            lines.append(f"   solvent={settings.cosmo_solvent}")
        if settings.cosmo_epsilon is not None:
            lines.append(f"   epsilon={settings.cosmo_epsilon:g}")
        if settings.cosmo_refind is not None:
            lines.append(f"   refind={settings.cosmo_refind:g}")
        if settings.cosmo_out:
            # COSMO-RS (COSMOtherm) input file (section 25.2.15).
            lines.append("$cosmo_out file=result.cosmo")
    if settings.pop in ("npa", "both"):
        lines.append("$pop npa")
    if settings.pop in ("wiberg", "both"):
        lines.append("$pop wiberg")
    if settings.pointval == "dens":
        lines.append("$pointval")
    elif settings.pointval == "cube":
        lines.append("$pointval fmt=cub")
    elif settings.pointval == "esp":
        lines.append("$pointval pot")
    if settings.job == "opt":
        # Documented defaults of the $optimize group (module relax),
        # written out explicitly; redundant internal coordinates stay on.
        lines.append("$optimize")
        lines.append("   internal  on")
        lines.append("   cartesian off")
        lines.append("$forceapprox file=forceapprox")
    lines.append("$end")
    return "\n".join(lines) + "\n"


def _check_atoms(atoms: Sequence, settings: TurbomoleSettings) -> None:
    """Refuse ghost atoms and a multiplicity the electrons cannot have."""
    if any(isinstance(atom, dict) and atom.get("ghost") for atom in atoms):
        raise ValueError(
            "The molecule has ghost atoms, which this plugin cannot write. "
            "Remove them, or use the jobbsse script of TURBOMOLE for a "
            "counterpoise correction"
        )
    electrons = total_electrons(atoms, settings.charge)
    if (
        electrons < 0
        or settings.unpaired > electrons
        or (electrons - settings.unpaired) % 2
    ):
        raise ValueError(
            f"Multiplicity {settings.multiplicity} is not possible with "
            f"{electrons} electrons (charge {settings.charge})"
        )


def generate(atoms: Sequence, settings: TurbomoleSettings) -> dict[str, str]:
    """Generate the job directory as a ``{filename: text}`` dict.

    Only ``coord`` and ``control`` are needed: the basis and auxiliary
    basis are referenced by library name inside ``$atoms``, so no
    separate ``basis``/``auxbasis`` files are emitted (those are written
    by ``define``/the programs themselves in a normal TURBOMOLE workflow).
    The ricc2 correlating auxiliary basis is likewise auto-assigned
    with the same name as the orbital basis when ``$cbas`` is absent
    (section 9.3), so no ``$cbas`` group is emitted either.
    """
    if not atoms:
        raise ValueError("Cannot generate TURBOMOLE input for an empty molecule")
    settings.validate()
    _check_atoms(atoms, settings)
    return {
        "coord": format_coord(atoms, settings.fixed_atoms),
        "control": format_control(atoms, settings),
    }


def run_commands(settings: TurbomoleSettings) -> list[str]:
    """Shell commands that run the generated job, per job type.

    The job type lives in the driver, not in the control file.  No
    specific default optimiser is promised for ``jobex``: TURBOMOLE 8.0
    describes statpt as the default while 8.1 names aiopt, so the
    generator deliberately does not pick one.
    """
    settings.validate()
    scf = "ridft" if settings.ri else "dscf"
    post: list[str] = []
    if settings.corr != "none":
        post.append("ricc2 > ricc2.out")
    if settings.tddft != "none":
        post.append("escf > escf.out")
    if settings.job == "sp":
        return [f"{scf} > {scf}.out"] + post
    if settings.job == "opt":
        if settings.corr != "none":
            # The default level of jobex is scf, which would optimise the
            # HF geometry. "cc2" is the level for every ricc2 gradient,
            # RI-MP2 too (sections 5.1 and 9.3, 8.0); $ricc2 geoopt names
            # the model, and each cycle runs ricc2, so no extra step.
            return ["jobex -level cc2 > jobex.out"] + post[1:]
        jobex = "jobex -ri" if settings.ri else "jobex"
        return [f"{jobex} > jobex.out"] + post
    if settings.job == "freq":
        # Frequencies are a post-SCF step: converge the SCF (or finish
        # the optimisation) first, then run aoforce.  The ricc2 models
        # have no analytic Hessian: NumForce differentiates the gradients
        # and needs the file "gradient" of the ricc2 run before it. Its
        # level is "cc2" for RI-MP2 too, as for jobex.
        if settings.corr != "none":
            commands = [post[0], "NumForce -central -level cc2 > numforce.out"]
            return [f"{scf} > {scf}.out"] + commands + post[1:]
        return [f"{scf} > {scf}.out", "aoforce > aoforce.out"] + post
    raise ValueError(f"Unknown job type {settings.job!r}")
