"""Metadata checks that do not require Qt (the package __init__ is lazy)."""

import ast
from pathlib import Path

INIT = (
    Path(__file__).resolve().parent.parent
    / "turbomole_input_generator"
    / "__init__.py"
)


def _metadata():
    tree = ast.parse(INIT.read_text(encoding="utf-8"))
    values = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target = node.targets[0]
            if isinstance(target, ast.Name) and target.id.startswith("PLUGIN_"):
                values[target.id] = ast.literal_eval(node.value)
    return values


def test_plugin_metadata():
    meta = _metadata()
    assert meta["PLUGIN_NAME"] == "TURBOMOLE Input Generator"
    assert meta["PLUGIN_VERSION"] == "0.1.0"
    assert meta["PLUGIN_LICENSE"] == "LGPL-3.0-or-later"
    assert meta["PLUGIN_SUPPORTED_MOLEDITPY_VERSION"] == ">=5.0.0, <6.0.0"


def test_plugin_category_is_export():
    # House convention of the repo-based non-Pro input generators.
    assert _metadata()["PLUGIN_CATEGORY"] == "Export"
