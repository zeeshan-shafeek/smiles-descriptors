import json
import subprocess
import sys
from pathlib import Path

import pytest

from src.descriptors import parse_smiles


PROJECT_ROOT = Path(__file__).resolve().parents[1]
CLI = [sys.executable, str(PROJECT_ROOT / "src" / "descriptors.py")]

DESCRIPTOR_KEYS = {
    "smiles",
    "canonical_smiles",
    "inchi_key",
    "molecular_formula",
    "molecular_weight",
    "logp",
    "tpsa",
    "num_h_donors",
    "num_h_acceptors",
    "num_rotatable_bonds",
    "qed",
    "lipinski_violations",
}


def run_cli(*args, input_text=None):
    return subprocess.run(
        [*CLI, *args],
        input=input_text,
        capture_output=True,
        text=True,
        cwd=PROJECT_ROOT,
    )


def test_ethanol_descriptor_values():
    result = parse_smiles("CCO")

    assert set(result) == DESCRIPTOR_KEYS
    assert result["smiles"] == "CCO"
    assert result["canonical_smiles"] == "CCO"
    assert result["inchi_key"] == "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
    assert result["molecular_formula"] == "C2H6O"
    assert result["molecular_weight"] == pytest.approx(46.069)
    assert result["logp"] == pytest.approx(-0.0014)
    assert result["tpsa"] == pytest.approx(20.23)
    assert result["num_h_donors"] == 1
    assert result["num_h_acceptors"] == 1
    assert result["num_rotatable_bonds"] == 0
    assert result["qed"] == pytest.approx(0.4068079656553945)
    assert result["lipinski_violations"] == 0


def test_caffeine_descriptor_values_match_readme_example():
    result = parse_smiles("Cn1cnc2n(C)c(=O)n(C)c(=O)c12")

    assert set(result) == DESCRIPTOR_KEYS
    assert result["canonical_smiles"] == "Cn1c(=O)c2c(ncn2C)n(C)c1=O"
    assert result["inchi_key"] == "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
    assert result["molecular_formula"] == "C8H10N4O2"
    assert result["molecular_weight"] == pytest.approx(194.194)
    assert result["logp"] == pytest.approx(-1.0293)
    assert result["tpsa"] == pytest.approx(61.82)
    assert result["num_h_donors"] == 0
    assert result["num_h_acceptors"] == 3
    assert result["num_rotatable_bonds"] == 0
    assert result["qed"] == pytest.approx(0.5384628262372215)
    assert result["lipinski_violations"] == 0


def test_invalid_smiles_returns_error_record():
    assert parse_smiles("ABC") == {
        "smiles": "ABC",
        "error": "Invalid SMILES",
    }


def test_empty_or_whitespace_smiles_returns_error_record():
    assert parse_smiles("") == {"smiles": "", "error": "Empty SMILES string"}
    assert parse_smiles("   ") == {"smiles": "", "error": "Empty SMILES string"}


def test_surrounding_quotes_are_not_silently_rewritten():
    assert parse_smiles('"CCO"') == {
        "smiles": '"CCO"',
        "error": "Invalid SMILES",
    }


def test_canonical_consistency_for_equivalent_benzene_smiles():
    aromatic = parse_smiles("c1ccccc1")
    kekule = parse_smiles("C1=CC=CC=C1")

    assert aromatic["canonical_smiles"] == "c1ccccc1"
    assert kekule["canonical_smiles"] == "c1ccccc1"


def test_batch_mixed_success_and_errors_are_explicit():
    inputs = ["CCO", "ABC", "O"]
    results = [parse_smiles(smiles) for smiles in inputs]

    assert [result["smiles"] for result in results] == inputs
    assert results[0]["canonical_smiles"] == "CCO"
    assert results[1] == {"smiles": "ABC", "error": "Invalid SMILES"}
    assert results[2]["canonical_smiles"] == "O"


def test_cli_single_smiles_outputs_descriptor_json_and_success():
    result = run_cli("--smiles", "CCO")

    assert result.returncode == 0
    data = json.loads(result.stdout)
    assert data["canonical_smiles"] == "CCO"
    assert data["molecular_formula"] == "C2H6O"
    assert data["inchi_key"] == "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"


def test_cli_file_input_outputs_list_and_fails_when_any_record_is_invalid(tmp_path):
    file_path = tmp_path / "test.smi"
    file_path.write_text("CCO\nO\nABC\n")

    result = run_cli("--input", str(file_path))

    assert result.returncode == 1
    data = json.loads(result.stdout)
    assert [record["smiles"] for record in data] == ["CCO", "O", "ABC"]
    assert data[0]["canonical_smiles"] == "CCO"
    assert data[1]["canonical_smiles"] == "O"
    assert data[2] == {"smiles": "ABC", "error": "Invalid SMILES"}


def test_cli_default_help_arg_does_not_mask_piped_input():
    result = run_cli("--help", input_text="CCO\n")

    assert result.returncode == 0
    data = json.loads(result.stdout)
    assert data["smiles"] == "CCO"
    assert data["canonical_smiles"] == "CCO"


def test_cli_pretty_output_is_valid_indented_json():
    result = run_cli("--smiles", "CCO", "--pretty")

    assert result.returncode == 0
    assert result.stdout.startswith("{\n  ")
    assert json.loads(result.stdout)["canonical_smiles"] == "CCO"
