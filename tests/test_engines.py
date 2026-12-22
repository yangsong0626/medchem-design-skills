"""Behavioral end-to-end tests for all 7 medchem design engines and combine_designs."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from rdkit import Chem

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = REPO_ROOT / "scripts"
IBUPROFEN = "CC(C)Cc1ccc(C(C)C(=O)O)cc1"
BENZAMIDE = "Cc1ccc(NC(=O)c2ccccc2)cc1"
ETHER_LINKED = "c1ccccc1CCOc2ccc(Cl)cc2"
ACETANILIDE = "CCOc1ccc(Cl)cc1NC(=O)C"
PIPERIDINE_UREA = "O=C(Nc1ccccc1)N1CCCCC1"


def _run_script(script_name: str, args: list[str]) -> subprocess.CompletedProcess:
    cmd = [sys.executable, str(SCRIPTS / script_name), *args]
    res = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True, check=False)
    assert res.returncode == 0, f"{script_name} failed:\nSTDOUT: {res.stdout}\nSTDERR: {res.stderr}"
    return res


def _read_valid_smiles(sdf_path: Path) -> list[str]:
    assert sdf_path.exists() and sdf_path.stat().st_size > 0
    supplier = Chem.SDMolSupplier(str(sdf_path), sanitize=True)
    smiles: list[str] = []
    for mol in supplier:
        assert mol is not None, f"Invalid/unsanitizable molecule in {sdf_path}"
        smiles.append(Chem.MolToSmiles(mol, canonical=True))
    return smiles


def test_bioisosteres_and_combine_pipeline(tmp_path: Path) -> None:
    bio_sdf = tmp_path / "bio.sdf"
    walk_sdf = tmp_path / "walk.sdf"
    merged_sdf = tmp_path / "merged.sdf"
    merged_csv = tmp_path / "merged.csv"

    _run_script("bioisosteres.py", [IBUPROFEN, "-o", str(bio_sdf)])
    _run_script("atom_walk.py", [IBUPROFEN, "--mode", "n-walk,f-walk", "--scope", "aromatic", "-o", str(walk_sdf)])

    bio_smiles = _read_valid_smiles(bio_sdf)
    walk_smiles = _read_valid_smiles(walk_sdf)
    assert len(bio_smiles) >= 5
    assert len(walk_smiles) >= 2

    _run_script("combine_designs.py", [str(bio_sdf), str(walk_sdf), "-o", str(merged_sdf), "--csv", str(merged_csv)])
    merged_smiles = _read_valid_smiles(merged_sdf)
    assert len(merged_smiles) == len(set(merged_smiles))
    assert len(merged_smiles) >= len(bio_smiles)
    assert merged_csv.exists() and "smiles," in merged_csv.read_text(encoding="utf-8")


def test_all_other_design_engines_produce_valid_sdf(tmp_path: Path) -> None:
    cases = [
        ("cyclize.py", [ACETANILIDE, "--linker-atom", "C,O", "--min-ring-size", "5", "--max-ring-size", "6"]),
        ("fragment_replace.py", [BENZAMIDE, "--size-tolerance", "2"]),
        ("ring_morph.py", [PIPERIDINE_UREA, "--mode", "all"]),
        ("linker_design.py", [ETHER_LINKED, "--mode", "all"]),
        ("deconstruct.py", [IBUPROFEN, "--mode", "prune"]),
    ]
    for script, args in cases:
        out_sdf = tmp_path / f"{script}.sdf"
        _run_script(script, [*args, "-o", str(out_sdf)])
        smiles = _read_valid_smiles(out_sdf)
        assert len(smiles) >= 1, f"{script} produced 0 analogs"
