"""Plugin entry points and metadata for the TURBOMOLE Input Generator plugin.

House conventions follow the existing non-Pro MoleditPy input
generators: the repo-based ones (Quantum ESPRESSO / CP2K / VASP input
generators) for the package form, ``PLUGIN_*`` metadata, the dual
``run()`` + ``initialize()`` entry points and the Export-menu action,
and the single-file ones (Psi4 / NWChem / MOPAC) for deriving charge
and multiplicity from the molecule.  See design.md for the alignment
notes and the deliberate differences.
"""

import logging

logger = logging.getLogger(__name__)

PLUGIN_NAME = "TURBOMOLE Input Generator"
PLUGIN_VERSION = "0.1.4"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "Input generator for TURBOMOLE. Writes the coord and control files "
    "for HF and DFT single points, geometry optimisations (jobex), "
    "frequencies (aoforce), RI-MP2/CC2 (ricc2) and TDDFT (escf), with "
    "def2 basis sets, the RI approximation, dispersion and COSMO."
)
PLUGIN_CATEGORY = "Export"
PLUGIN_TAGS = ["DFT", "Generator"]
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.9"
PLUGIN_DEPENDENCIES = ["PySide6-Essentials"]
PLUGIN_LICENSE = "LGPL-3.0-or-later"

_context = None  # Stored from initialize() so callbacks can use the context


def _is_ghost(atom):
    """Whether the XYZ Editor marked this atom as a ghost (C:, C-Bq, Bq)."""
    if not (hasattr(atom, "HasProp") and atom.HasProp("custom_symbol")):
        return False
    symbol = atom.GetProp("custom_symbol").strip().upper()
    return symbol == "BQ" or symbol.endswith((":", "-BQ"))


def _atoms_from_rdkit_mol(mol):
    """(atoms, charge, multiplicity) from an RDKit-style molecule.

    Duck-typed (no RDKit import): uses GetAtoms()/GetConformer() when
    present.  Charge is the sum of formal charges; multiplicity follows
    the single-file generators' rule -- explicit radical electrons set
    it, and electron parity settles what they leave open (so triplet
    O2 is not written as a singlet).
    """
    atoms = []
    conformer = mol.GetConformer()
    total_electrons = 0
    unpaired = 0
    charge = 0
    for idx, atom in enumerate(mol.GetAtoms()):
        pos = conformer.GetAtomPosition(idx)
        atoms.append(
            {
                "element": atom.GetSymbol(),
                "x": float(pos.x),
                "y": float(pos.y),
                "z": float(pos.z),
            }
        )
        if _is_ghost(atom):
            # Refused by the generator, with the reason in the preview.
            atoms[-1]["ghost"] = True
            continue
        total_electrons += atom.GetAtomicNum()
        unpaired += atom.GetNumRadicalElectrons()
        charge += atom.GetFormalCharge()
    total_electrons -= charge
    if (total_electrons - unpaired) % 2 != 0:
        unpaired = unpaired + 1 if unpaired == 0 else unpaired - 1
    return atoms, charge, unpaired + 1


def _coerce_molecule(molecule):
    """Normalise any host molecule representation to (atoms, charge, mult)."""
    if molecule is None:
        return [], 0, 1
    if hasattr(molecule, "GetAtoms") and hasattr(molecule, "GetConformer"):
        try:
            return _atoms_from_rdkit_mol(molecule)
        except Exception as exc:  # noqa: BLE001  # pragma: no cover - host object guard
            logger.warning("%s: could not read the molecule: %s", PLUGIN_NAME, exc)
            return [], 0, 1
    if isinstance(molecule, dict):
        atoms = molecule.get("atoms") or []
        charge = molecule.get("charge") or 0
        multiplicity = molecule.get("multiplicity") or 1
    else:
        atoms = getattr(molecule, "atoms", []) or []
        charge = getattr(molecule, "charge", 0) or 0
        multiplicity = getattr(molecule, "multiplicity", 1) or 1
    return list(atoms), int(charge), int(multiplicity)


def _extract_molecule(context=None, main_window=None):
    """Best-effort (atoms, charge, multiplicity) from the host.

    Preference order follows the repo-based generators: the context's
    ``current_molecule`` first, then a ``get_current_molecule()``
    getter, then the main window's ``current_mol`` (the route the
    single-file generators use).  Returns ([], 0, 1) when nothing is
    loaded.
    """
    molecule = None
    if context is not None:
        try:
            molecule = getattr(context, "current_molecule", None)
        except Exception:  # noqa: BLE001  # pragma: no cover - host API guard
            molecule = None
        if molecule is None:
            getter = getattr(context, "get_current_molecule", None)
            if getter is not None:
                try:
                    molecule = getter()
                except Exception:  # noqa: BLE001  # context may raise when nothing is loaded
                    molecule = None
    if molecule is None and main_window is not None:
        molecule = getattr(main_window, "current_mol", None)
    return _coerce_molecule(molecule)


def _main_window(context, main_window=None):
    if main_window is not None:
        return main_window
    if context is not None:
        getter = getattr(context, "get_main_window", None)
        if getter is not None:
            try:
                return getter()
            except Exception:  # noqa: BLE001  # pragma: no cover - host API guard
                return None
    return None


def _open_dialog(context=None, main_window=None):
    from PySide6.QtWidgets import QMessageBox

    parent = _main_window(context, main_window)
    atoms, charge, multiplicity = _extract_molecule(context, parent)
    if not atoms:
        QMessageBox.warning(
            parent,
            PLUGIN_NAME,
            "No molecule is currently loaded.",
        )
        return
    from .gui import TurbomoleInputDialog

    dialog = TurbomoleInputDialog(parent, atoms, charge, multiplicity)
    dialog.exec()


def run(main_window):
    """Entry point for the host's automatic Plugins-menu item.

    Safe alongside the entry registered in initialize(): that one goes
    to the Export menu, while a module exposing ``run`` is listed
    under Plugins, so the two do not collide.
    """
    _open_dialog(main_window=main_window)


def initialize(context):
    """Initialize the TURBOMOLE Input Generator plugin.

    Registers an Export-menu action, like the other repo-based
    non-Pro input generators (falling back to a plain menu action on
    hosts without add_export_action).
    """
    global _context
    _context = context

    def show_dialog():
        _open_dialog(context=context)

    add_export_action = getattr(context, "add_export_action", None)
    if add_export_action is not None:
        add_export_action("TURBOMOLE Input...", show_dialog)
    else:  # pragma: no cover - older host fallback
        context.add_menu_action(
            "Extensions/TURBOMOLE Input Generator",
            show_dialog,
        )
