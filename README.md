# smiles-descriptors

A Dockerized Python CLI that takes one or more SMILES strings and returns a small, curated set of molecular descriptors as JSON. It wraps the RDKit cheminformatics toolkit to calculate physicochemical properties and drug-likeness indicators in a single container.

## Quick Start

Follow these commands to get up and running:

1. **Build the Docker Image**:
   ```bash
   docker build -t smiles-descriptors .
   ```

2. **Run on a Single SMILES**:
   ```bash
   docker run --rm smiles-descriptors --smiles "CCO"
   ```

3. **Run in Batch Mode (Piping Input)**:
   ```bash
   echo CCO | docker run --rm -i smiles-descriptors
   # Or using a file:
   docker run --rm -v "$(pwd):/data" smiles-descriptors --input /data/examples/molecules.smi
   ```

## Example Output

Here is the pretty-printed JSON output for caffeine (`Cn1cnc2n(C)c(=O)n(C)c(=O)c12`):

```json
{
  "smiles": "Cn1cnc2n(C)c(=O)n(C)c(=O)c12",
  "canonical_smiles": "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
  "inchi_key": "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
  "molecular_formula": "C8H10N4O2",
  "molecular_weight": 194.19399999999996,
  "logp": -1.0293,
  "tpsa": 61.82,
  "num_h_donors": 0,
  "num_h_acceptors": 3,
  "num_rotatable_bonds": 0,
  "qed": 0.5384628262372215,
  "lipinski_violations": 0
}
```

## Usage

You can view the command-line interface helper menu by running:
```bash
docker run --rm smiles-descriptors --help
```

| Flag | Short | Description |
| --- | --- | --- |
| `--smiles` | `-s` | Process a single SMILES string. |
| `--input` | `-i` | Path to a `.smi` file with one SMILES per line. |
| `--output` | `-o` | Path to write the JSON output instead of stdout. |
| `--pretty` | | Format the emitted JSON with indentation. |
| `--help` | `-h` | Display the CLI help documentation and exit. |

## Why These Descriptors?

The selected 11 descriptors represent the core properties needed to evaluate Lipinski's Rule of Five and general drug-likeness. Physicochemical features such as molecular weight, logP, TPSA, and hydrogen-bonding capacities strongly dictate a molecule's pharmacokinetics, while the QED score provides a integrated estimate of drug-likeness to help guide early-stage lead optimization.

## Design Notes

* **Non-Root Container**: The container runs under a non-privileged dedicated user `appuser` for enhanced security.
* **Pinned Versions**: Dependencies in `requirements.txt` are pinned to specific versions to guarantee deterministic and reproducible runs.
* **Structured Error Records**: Validations are graceful; invalid or empty SMILES result in structured JSON error blocks (e.g., `{"smiles": "ABC", "error": "Invalid SMILES"}`) rather than crashing the execution.
* **Exit Codes**: The CLI returns exit code `1` if one or more SMILES strings in a batch fail to parse, and `0` otherwise.

## What's Out of Scope

To remain lightweight and focused, the following features are explicitly out of scope:
* 3D conformer generation and spatial geometry descriptors.
* Molecular fingerprints (e.g., Morgan, MACCS).
* Substructure / SMARTS filtering (e.g., PAINS, Brenk).
* Multiprocessing or parallel execution.
* Configuration files or custom logging systems.
* Web API or microservice endpoints.

## Development

To run the test suite locally, ensure you have your virtual environment activated and run:
```bash
pip install -r requirements-dev.txt
pytest tests/
```

To build the image locally for testing:
```bash
docker build -t smiles-descriptors .
```

## License

This project is licensed under the MIT License. See the `LICENSE` file for details.
