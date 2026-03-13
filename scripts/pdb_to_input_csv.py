import argparse
import csv
from collections import OrderedDict
from datetime import datetime
from pathlib import Path


THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "MSE": "M",
    "SEC": "U",
    "PYL": "O",
    "ASX": "B",
    "GLX": "Z",
    "XLE": "J",
    "UNK": "X",
}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract chain sequences from PDB file(s) into AlphaFlow-style CSV rows."
    )
    parser.add_argument(
        "input_path",
        type=Path,
        help="Input PDB file or a directory containing PDB files",
    )
    parser.add_argument(
        "--chains",
        nargs="+",
        default=["A", "B"],
        help="Chain IDs to export (default: A B)",
    )
    parser.add_argument(
        "--outcsv",
        type=Path,
        default=None,
        help="Output CSV path (default: <pdb_stem>_chains.csv)",
    )
    return parser.parse_args()


def to_one_letter(resname):
    return THREE_TO_ONE.get(resname.upper(), "X")


def parse_release_date(lines):
    for line in lines:
        if not line.startswith("HEADER"):
            continue
        raw_date = line[50:59].strip()
        if not raw_date:
            return ""
        try:
            return datetime.strptime(raw_date, "%d-%b-%y").strftime("%Y-%m-%d")
        except ValueError:
            return ""
    return ""


def parse_pdb_id(lines, pdb_path):
    for line in lines:
        if not line.startswith("HEADER"):
            continue
        pdb_id = line[62:66].strip()
        if pdb_id:
            return pdb_id.lower()
    return pdb_path.stem.lower()


def parse_seqres(lines):
    chain_to_resnames = OrderedDict()
    for line in lines:
        if not line.startswith("SEQRES"):
            continue
        chain_id = line[11].strip()
        if not chain_id:
            continue
        residues = line[19:70].split()
        chain_to_resnames.setdefault(chain_id, []).extend(residues)

    return {
        chain_id: "".join(to_one_letter(resname) for resname in residues)
        for chain_id, residues in chain_to_resnames.items()
    }


def parse_atom_sequences(lines):
    chain_to_residues = OrderedDict()
    for line in lines:
        if not line.startswith("ATOM"):
            continue
        chain_id = line[21].strip()
        if not chain_id:
            continue

        resname = line[17:20].strip()
        resseq = line[22:26].strip()
        icode = line[26].strip()
        residue_key = (resseq, icode)

        chain_to_residues.setdefault(chain_id, OrderedDict())
        if residue_key not in chain_to_residues[chain_id]:
            chain_to_residues[chain_id][residue_key] = resname

    return {
        chain_id: "".join(to_one_letter(resname) for resname in residues.values())
        for chain_id, residues in chain_to_residues.items()
    }


def build_rows(pdb_path, chains):
    lines = pdb_path.read_text().splitlines()
    pdb_id = parse_pdb_id(lines, pdb_path)
    release_date = parse_release_date(lines)

    seqres_sequences = parse_seqres(lines)
    atom_sequences = parse_atom_sequences(lines)

    rows = []
    for chain_id in chains:
        sequence = seqres_sequences.get(chain_id) or atom_sequences.get(chain_id)
        if not sequence:
            continue

        name = f"{pdb_id}_{chain_id}"
        rows.append(
            {
                "name": name,
                "seqres": sequence,
                "release_date": release_date,
                "msa_id": name,
                "seqlen": len(sequence),
            }
        )
    return rows


def write_csv(rows, outcsv):
    with outcsv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["name", "seqres", "release_date", "msa_id", "seqlen"],
        )
        writer.writeheader()
        writer.writerows(rows)


def iter_pdb_files(input_path):
    if input_path.is_file():
        return [input_path]

    pdb_files = []
    for pattern in ("*.pdb", "*.ent", "*.pdb1"):
        pdb_files.extend(input_path.glob(pattern))
    return sorted(path for path in pdb_files if path.is_file())


def default_output_path(input_path):
    if input_path.is_file():
        return input_path.with_name(f"{input_path.stem}_chains.csv")
    return input_path / "pdb_chains.csv"


def main():
    args = parse_args()
    outcsv = args.outcsv or default_output_path(args.input_path)
    pdb_files = iter_pdb_files(args.input_path)

    rows = []
    for pdb_path in pdb_files:
        rows.extend(build_rows(pdb_path, args.chains))

    write_csv(rows, outcsv)
    print(f"Wrote {len(rows)} rows from {len(pdb_files)} PDB file(s) to {outcsv}")


if __name__ == "__main__":
    main()