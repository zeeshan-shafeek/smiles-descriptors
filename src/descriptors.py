from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, Lipinski, QED, inchi
import json
import sys
import argparse
from rdkit import RDLogger

RDLogger.DisableLog('rdApp.*')

def parse_smiles(smiles: str):
    smiles_clean = smiles.strip() if smiles else ""

    if not smiles_clean:
        return {
            "smiles": smiles_clean,
            "error": "Empty SMILES string"
        }

    mol = Chem.MolFromSmiles(smiles_clean)

    if mol is None:
        return {
            "smiles": smiles_clean,
            "error": "Invalid SMILES"
        }

    canonical_smiles = Chem.MolToSmiles(mol)
    inchi_key = inchi.MolToInchiKey(mol)
    molecular_formula = rdMolDescriptors.CalcMolFormula(mol)
    molecular_weight = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    h_donors = Lipinski.NumHDonors(mol)
    h_acceptors = Lipinski.NumHAcceptors(mol)
    rotatable_bonds = Lipinski.NumRotatableBonds(mol)
    qed_score = QED.qed(mol)

    lipinski_violations = 0
    if molecular_weight > 500:
        lipinski_violations += 1
    if logp > 5:
        lipinski_violations += 1
    if h_donors > 5:
        lipinski_violations += 1
    if h_acceptors > 10:
        lipinski_violations += 1

    return {
        "smiles": smiles_clean,
        "canonical_smiles": canonical_smiles,
        "inchi_key": inchi_key,
        "molecular_formula": molecular_formula,
        "molecular_weight": molecular_weight,
        "logp": logp,
        "tpsa": tpsa,
        "num_h_donors": h_donors,
        "num_h_acceptors": h_acceptors,
        "num_rotatable_bonds": rotatable_bonds,
        "qed": qed_score,
        "lipinski_violations": lipinski_violations
    }

def format_output(results, pretty=False):
    if pretty:
        return json.dumps(results, indent=2)
    return json.dumps(results)

def print_output(results, pretty=False):
    sys.stdout.write(format_output(results, pretty) + "\n")

def read_smi_file(path):
    smiles_list = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            smiles_list.append(line)
    return smiles_list

def read_stdin():
    return [line.strip() for line in sys.stdin if line.strip()]

def parse_args():
    parser = argparse.ArgumentParser()

    parser.add_argument("-s", "--smiles", help="Single SMILES input")
    parser.add_argument("-i", "--input", help="Input .smi file path")
    parser.add_argument("-o", "--output", help="Output file path")
    parser.add_argument("--pretty", action="store_true", help="Pretty JSON output")

    return parser.parse_args()


if __name__ == "__main__":

    # The Docker image uses "--help" as its default CMD. When stdin is piped
    # into the container, keep that default from masking the piped SMILES input.
    if len(sys.argv) == 2 and sys.argv[1] in ("--help", "-h") and not sys.stdin.isatty():
        sys.argv.pop()

    args = parse_args()

    smiles_list = []

    if args.smiles:
        smiles_list = [args.smiles]

    elif args.input:
        smiles_list = read_smi_file(args.input)

    elif not sys.stdin.isatty():
        smiles_list = read_stdin()

    else:
        smiles_list = []

    results = []
    has_error = False

    for s in smiles_list:
        result = parse_smiles(s)
        results.append(result)
        if "error" in result:
            has_error = True

    if len(results) == 1:
        output = format_output(results[0], args.pretty)
    else:
        output = format_output(results, args.pretty)

    if args.output:
        with open(args.output, "w") as f:
            f.write(output + "\n")
    else:
        print(output)

    sys.exit(1 if has_error else 0)
