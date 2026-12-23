"""Tests for the pure-Python TURBOMOLE input generator."""

import pytest

from turbomole_input_generator.generator import (
    ANGSTROM_TO_BOHR,
    TurbomoleSettings,
    format_coord,
    generate,
    run_commands,
)

ATOMS = [
    {"element": "C", "x": 0.0, "y": 0.0, "z": 0.0},
    {"element": "H", "x": 1.0, "y": 0.0, "z": 0.0},
    {"element": "H", "x": 0.0, "y": 1.0, "z": 0.0},
]

GOLDEN_COORD = (
    "$coord\n"
    "      0.00000000000000      0.00000000000000      0.00000000000000  c\n"
    "      1.88972612462577      0.00000000000000      0.00000000000000  h\n"
    "      0.00000000000000      1.88972612462577      0.00000000000000  h\n"
    "$end\n"
)

GOLDEN_CONTROL_SP_B3LYP = (
    "$title\n"
    "   test\n"
    "$coord file=coord\n"
    "$symmetry c1\n"
    "$atoms\n"
    "   basis =def2-SVP\n"
    "$dft\n"
    "   functional b3-lyp\n"
    "   gridsize m3\n"
    "$scfconv 7\n"
    "$end\n"
)


def test_coord_golden_and_bohr_conversion():
    # 1 Angstrom must become 1.88972612462577 bohr in $coord.
    assert ANGSTROM_TO_BOHR == pytest.approx(1.8897261246257702)
    assert format_coord(ATOMS) == GOLDEN_COORD


def test_generate_returns_coord_and_control_only():
    files = generate(ATOMS, TurbomoleSettings(title="test"))
    assert set(files) == {"coord", "control"}
    assert files["coord"] == GOLDEN_COORD
    assert files["control"] == GOLDEN_CONTROL_SP_B3LYP


def test_hf_omits_dft_group():
    control = generate(ATOMS, TurbomoleSettings(functional="HF"))["control"]
    assert "$dft" not in control
    assert "functional" not in control


@pytest.mark.parametrize(
    "label,spelling",
    [
        ("BP86", "functional b-p"),
        ("B3LYP", "functional b3-lyp"),
        ("PBE", "functional pbe"),
        ("PBE0", "functional PBE0"),  # exact case of the manual's list
        ("TPSSh", "functional tpssh"),
    ],
)
def test_functional_spellings(label, spelling):
    control = generate(ATOMS, TurbomoleSettings(functional=label))["control"]
    assert spelling in control
    assert "functional pbe0" not in control  # lower-case form unverified


def test_ri_on_and_off():
    ri = generate(ATOMS, TurbomoleSettings(ri=True, ricore=500))["control"]
    assert "$rij" in ri
    assert "$ricore 500" in ri
    assert "jbas  =def2-SVP" in ri
    assert "$ridft" not in ri  # obsolete spelling must not be emitted

    no_ri = generate(ATOMS, TurbomoleSettings(ri=False))["control"]
    assert "$rij" not in no_ri
    assert "$ricore" not in no_ri
    assert "jbas" not in no_ri


def test_charge_and_unpaired_via_atomdens():
    control = generate(
        ATOMS, TurbomoleSettings(charge=-1, multiplicity=2)
    )["control"]
    assert "$atomdens total_charge=-1 unpaired=1" in control
    neutral = generate(ATOMS, TurbomoleSettings())["control"]
    assert "$atomdens" not in neutral


def test_fixed_atom_suffix():
    coord = format_coord(ATOMS, fixed_atoms=(0,))
    first_atom_line = coord.splitlines()[1]
    assert first_atom_line.endswith("c f")


def test_cosmo_bare_and_epsilon():
    bare = generate(ATOMS, TurbomoleSettings(cosmo=True))["control"]
    assert "$cosmo" in bare
    assert "epsilon=" not in bare
    with_eps = generate(
        ATOMS, TurbomoleSettings(cosmo=True, cosmo_epsilon=78.4)
    )["control"]
    assert "epsilon=78.4" in with_eps
    off = generate(ATOMS, TurbomoleSettings(cosmo=False))["control"]
    assert "$cosmo" not in off


def test_opt_adds_optimize_and_forceapprox():
    control = generate(ATOMS, TurbomoleSettings(job="opt"))["control"]
    assert "$optimize" in control
    assert "$forceapprox file=forceapprox\n" in control
    sp = generate(ATOMS, TurbomoleSettings(job="sp"))["control"]
    assert "$optimize" not in sp


def test_scf_keywords():
    control = generate(
        ATOMS, TurbomoleSettings(scfconv=8, scfiterlimit=100, denconv=1e-7)
    )["control"]
    assert "$scfconv 8" in control
    assert "$scfiterlimit 100" in control
    assert "$denconv 1.0e-07" in control


def test_run_commands():
    assert run_commands(TurbomoleSettings(job="sp")) == ["dscf > dscf.out"]
    assert run_commands(TurbomoleSettings(job="sp", ri=True)) == [
        "ridft > ridft.out"
    ]
    assert run_commands(TurbomoleSettings(job="opt", ri=True)) == [
        "jobex -ri > jobex.out"
    ]
    freq = run_commands(TurbomoleSettings(job="freq"))
    assert freq[-1] == "aoforce > aoforce.out"


def test_validation_errors():
    with pytest.raises(ValueError):
        generate(ATOMS, TurbomoleSettings(basis="6-31G*"))
    with pytest.raises(ValueError):
        generate(ATOMS, TurbomoleSettings(functional="M06-2X"))
    with pytest.raises(ValueError):
        generate(ATOMS, TurbomoleSettings(job="tddft"))
    with pytest.raises(ValueError):
        generate([], TurbomoleSettings())
    with pytest.raises(ValueError):
        generate(ATOMS, TurbomoleSettings(multiplicity=0))


def test_atomic_number_atoms():
    coord = format_coord([{"element": 8, "x": 0.0, "y": 0.0, "z": 0.0}])
    assert coord.splitlines()[1].endswith("  o")


WATER = [
    {"element": "O", "x": 0.0, "y": 0.0, "z": 0.0},
    {"element": "H", "x": 0.76, "y": 0.59, "z": 0.0},
    {"element": "H", "x": -0.76, "y": 0.59, "z": 0.0},
]


def _control(atoms=ATOMS, **kwargs):
    return generate(atoms, TurbomoleSettings(**kwargs))["control"]


def test_expansion_functional_spellings():
    expected = {
        "BLYP": "b-lyp",
        "BHLYP": "bh-lyp",
        "SVWN": "s-vwn",
        "SVWN (Gaussian)": "s-vwn_Gaussian",
        "B3LYP (Gaussian)": "b3-lyp_Gaussian",
        "TPSS": "tpss",
    }
    for label, spelling in expected.items():
        assert f"functional {spelling}" in _control(functional=label)


def test_pbe0_case_and_never_lowercase():
    control = _control(functional="PBE0")
    assert "functional PBE0" in control
    assert "functional pbe0" not in control


def test_expansion_basis_sets():
    for basis in ("def2-SV(P)", "def2-QZVPP", "def-SVP", "def-TZVP", "TZVP", "QZVPP"):
        assert f"basis ={basis}" in _control(basis=basis)


def test_dispersion_variants():
    assert "$disp3\n" in _control(dispersion="disp3")
    assert "$disp3 -bj" in _control(dispersion="disp3-bj")
    assert "$disp3 bj abc" in _control(dispersion="disp3-bj-abc")
    assert "$disp4" in _control(dispersion="disp4")
    assert "$disp" not in _control()


def test_ricc2_mp2_auto_denconv_and_run_command():
    settings = TurbomoleSettings(corr="mp2")
    control = generate(ATOMS, settings)["control"]
    assert "$ricc2\n   mp2" in control
    assert "$denconv 1.0e-06" in control
    assert "ricc2 > ricc2.out" in run_commands(settings)


def test_ricc2_cc2_freeze_defcore_and_maxcor():
    control = _control(corr="cc2", freeze="defcore", maxcor=2000)
    assert "$ricc2\n   cc2" in control
    assert "$freeze\n   defcore" in control
    assert "$maxcor 2000" in control


def test_freeze_implicit_core():
    control = _control(corr="mp2", freeze="implicit", freeze_core=1)
    assert "$freeze\n   implicit core=1" in control


def test_scs_only_with_mp2():
    assert "   scs" in _control(corr="mp2", scs="scs")
    assert "   sos" in _control(corr="mp2", scs="sos")
    with pytest.raises(ValueError):
        _control(corr="cc2", scs="scs")


def test_freeze_and_maxcor_require_corr():
    with pytest.raises(ValueError):
        _control(freeze="defcore")
    with pytest.raises(ValueError):
        _control(maxcor=1000)


def test_ricc2_geoopt_and_excitations():
    control = _control(corr="mp2", job="opt")
    assert "geoopt model=mp2" in control
    control = _control(corr="cc2", exc_states=3)
    assert "$excitations" in control
    assert "irrep=a multiplicity=1 nexc=3" in control
    with pytest.raises(ValueError):
        _control(corr="mp2", exc_states=3)


def test_tddft_rpa_and_tda_via_escf():
    settings = TurbomoleSettings(tddft="rpa", tddft_nstates=4)
    control = generate(ATOMS, settings)["control"]
    assert "$scfinstab rpas" in control
    assert "$soes\n   all 4" in control
    assert "$denconv 1.0e-07" in control
    assert "escf > escf.out" in run_commands(settings)
    triplet = _control(tddft="tda", tddft_triplet=True)
    assert "$scfinstab cist" in triplet


def test_marij_requires_ri():
    with pytest.raises(ValueError):
        _control(marij=True)
    control = _control(ri=True, marij=True)
    assert "$marij" in control


def test_scfdamp_and_uhf():
    control = _control(scfdamp=True, uhf=True)
    assert "$scfdamp   start=1.500   step=0.050   min=0.500" in control
    assert "$uhf" in control


def test_closed_shells_occupation_counts():
    # Water: 10 electrons -> 5 doubly occupied orbitals in C1 ("a").
    control = _control(atoms=WATER, closed_shells=True)
    assert "$closed shells\n   a 1-5 ( 2)" in control
    with pytest.raises(ValueError):
        # A single H atom has an odd electron count.
        _control(
            atoms=[{"element": "H", "x": 0.0, "y": 0.0, "z": 0.0}],
            closed_shells=True,
        )
    with pytest.raises(ValueError):
        _control(closed_shells=True, multiplicity=2)


def test_pointval_modes():
    assert "$pointval\n" in _control(pointval="dens")
    assert "$pointval fmt=cub" in _control(pointval="cube")
    assert "$pointval pot" in _control(pointval="esp")


def test_pop_modes():
    control = _control(pop="both")
    assert "$pop npa" in control
    assert "$pop wiberg" in control


def test_cosmo_out_requires_cosmo():
    with pytest.raises(ValueError):
        _control(cosmo_out=True)
    control = _control(cosmo=True, cosmo_out=True)
    assert "$cosmo_out file=result.cosmo\n" in control


@pytest.mark.parametrize("corr", ["mp2", "cc2"])
def test_correlated_optimisation_runs_jobex_at_the_ricc2_level(corr):
    # Plain jobex optimises at the scf level: ricc2 would only be a
    # single point on the HF geometry.
    settings = TurbomoleSettings(corr=corr, job="opt")
    assert run_commands(settings) == ["jobex -level cc2 > jobex.out"]
    assert f"geoopt model={corr}" in generate(ATOMS, settings)["control"]


def test_correlated_optimisation_keeps_the_tddft_step():
    settings = TurbomoleSettings(corr="mp2", job="opt", tddft="rpa")
    assert run_commands(settings) == [
        "jobex -level cc2 > jobex.out",
        "escf > escf.out",
    ]


def test_correlated_optimisation_refuses_an_rij_reference():
    settings = TurbomoleSettings(corr="cc2", job="opt", ri=True)
    with pytest.raises(ValueError, match="without RI-J"):
        generate(ATOMS, settings)
    with pytest.raises(ValueError, match="without RI-J"):
        run_commands(settings)
    # A single point on an RI-J reference is fine.
    assert run_commands(TurbomoleSettings(corr="cc2", ri=True)) == [
        "ridft > ridft.out",
        "ricc2 > ricc2.out",
    ]


@pytest.mark.parametrize("corr", ["adc(2)", "ccs", "cis", "cis(d)"])
def test_optimisation_refuses_ricc2_models_without_gradients(corr):
    settings = TurbomoleSettings(corr=corr, job="opt")
    with pytest.raises(ValueError, match="RI-MP2 and CC2 only"):
        generate(ATOMS, settings)
    with pytest.raises(ValueError, match="RI-MP2 and CC2 only"):
        run_commands(settings)


@pytest.mark.parametrize("corr", ["mp2", "cc2", "adc(2)", "ccs", "cis", "cis(d)"])
def test_ricc2_models_get_a_hartree_fock_reference(corr):
    # B3LYP is the default method, so this is what a user gets who only
    # picks the ricc2 model.
    control = _control(corr=corr, dispersion="disp3-bj")
    assert "$dft" not in control
    assert "functional" not in control
    assert "$disp" not in control
    assert f"$ricc2\n   {corr}\n" in control


@pytest.mark.parametrize("corr", ["mp2", "cc2"])
def test_correlated_frequencies_use_numforce(corr):
    # aoforce would give the frequencies of the HF reference.
    settings = TurbomoleSettings(corr=corr, job="freq")
    assert run_commands(settings) == [
        "dscf > dscf.out",
        "ricc2 > ricc2.out",
        "NumForce -central -level cc2 > numforce.out",
    ]
    assert f"geoopt model={corr}" in generate(ATOMS, settings)["control"]
    with pytest.raises(ValueError, match="frequencies need an SCF without RI-J"):
        generate(ATOMS, TurbomoleSettings(corr=corr, job="freq", ri=True))


@pytest.mark.parametrize("corr", ["adc(2)", "ccs", "cis", "cis(d)"])
def test_frequencies_refuse_ricc2_models_without_gradients(corr):
    with pytest.raises(ValueError, match="RI-MP2 and CC2 only"):
        run_commands(TurbomoleSettings(corr=corr, job="freq"))


def test_frequencies_keep_the_tddft_step():
    assert run_commands(TurbomoleSettings(job="freq", tddft="rpa")) == [
        "dscf > dscf.out",
        "aoforce > aoforce.out",
        "escf > escf.out",
    ]


@pytest.mark.parametrize("mode, keyword", [("rpa", "urpa"), ("tda", "ucis")])
def test_open_shell_tddft_uses_the_unrestricted_keywords(mode, keyword):
    triplet = _control(tddft=mode, multiplicity=3)
    assert f"$scfinstab {keyword}\n" in triplet
    assert f"$scfinstab {keyword}\n" in _control(tddft=mode, uhf=True)
    with pytest.raises(ValueError, match="closed-shell"):
        _control(tddft=mode, multiplicity=3, tddft_triplet=True)


@pytest.mark.parametrize(
    "charge, multiplicity", [(1, 1), (0, 2), (10, 3), (11, 2), (0, 13)]
)
def test_impossible_multiplicity_is_refused(charge, multiplicity):
    with pytest.raises(ValueError, match="is not possible with"):
        _control(atoms=WATER, charge=charge, multiplicity=multiplicity)


def test_ghost_atoms_are_refused():
    with pytest.raises(ValueError, match="ghost atoms"):
        generate([*WATER, {**ATOMS[0], "ghost": True}], TurbomoleSettings())
