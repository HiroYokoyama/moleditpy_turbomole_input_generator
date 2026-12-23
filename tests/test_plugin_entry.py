"""Entry-point and molecule-extraction tests (no Qt needed: the
package __init__ imports Qt lazily, inside _open_dialog only)."""

import turbomole_input_generator as plugin


class _FakeContext:
    """Records Export-menu registrations; carries a dict molecule."""

    def __init__(self, molecule=None):
        self.current_molecule = molecule
        self.export_actions = []

    def add_export_action(self, label, callback):
        self.export_actions.append((label, callback))


def test_initialize_registers_export_action():
    context = _FakeContext()
    plugin.initialize(context)
    assert [label for label, _ in context.export_actions] == ["TURBOMOLE Input..."]


def test_run_entry_point_exists():
    assert callable(plugin.run)


def test_extract_from_context_dict_molecule():
    molecule = {
        "atoms": [{"element": "H", "x": 0.0, "y": 0.0, "z": 0.0}],
        "charge": -1,
        "multiplicity": 2,
    }
    atoms, charge, multiplicity = plugin._extract_molecule(_FakeContext(molecule))
    assert len(atoms) == 1
    assert charge == -1
    assert multiplicity == 2


class _Pos:
    def __init__(self, x, y, z):
        self.x, self.y, self.z = x, y, z


class _FakeRDKitAtom:
    def __init__(self, symbol, number, radicals=0, formal_charge=0):
        self._symbol = symbol
        self._number = number
        self._radicals = radicals
        self._formal_charge = formal_charge

    def GetSymbol(self):
        return self._symbol

    def GetAtomicNum(self):
        return self._number

    def GetNumRadicalElectrons(self):
        return self._radicals

    def GetFormalCharge(self):
        return self._formal_charge


class _FakeConformer:
    def __init__(self, positions):
        self._positions = positions

    def GetAtomPosition(self, idx):
        return self._positions[idx]


class _FakeRDKitMol:
    """O2 with one radical electron per atom -> triplet, as Psi4's
    generator derives it (parity alone would give a singlet)."""

    def __init__(self):
        self._atoms = [
            _FakeRDKitAtom("O", 8, radicals=1),
            _FakeRDKitAtom("O", 8, radicals=1),
        ]
        self._conformer = _FakeConformer([_Pos(0.0, 0.0, 0.0), _Pos(1.21, 0.0, 0.0)])

    def GetAtoms(self):
        return self._atoms

    def GetConformer(self):
        return self._conformer


class _FakeMainWindow:
    current_mol = _FakeRDKitMol()


def test_extract_from_main_window_rdkit_mol():
    atoms, charge, multiplicity = plugin._extract_molecule(
        context=None, main_window=_FakeMainWindow()
    )
    assert [a["element"] for a in atoms] == ["O", "O"]
    assert atoms[1]["x"] == 1.21
    assert charge == 0
    assert multiplicity == 3


def test_extract_with_nothing_loaded():
    assert plugin._extract_molecule() == ([], 0, 1)
    assert plugin._extract_molecule(_FakeContext(None)) == ([], 0, 1)


class _LabelledAtom(_FakeRDKitAtom):
    """Atom that the XYZ Editor gave a label."""

    def __init__(self, symbol, number, label):
        super().__init__(symbol, number)
        self._label = label

    def HasProp(self, name):
        return name == "custom_symbol"

    def GetProp(self, name):
        return self._label


def test_ghost_atoms_are_marked_and_have_no_electrons():
    molecule = _FakeRDKitMol()
    molecule._atoms = [_LabelledAtom("H", 1, "H:"), _LabelledAtom("He", 2, "He1")]
    atoms, charge, multiplicity = plugin._atoms_from_rdkit_mol(molecule)
    assert [atom.get("ghost", False) for atom in atoms] == [True, False]
    assert (charge, multiplicity) == (0, 1)
