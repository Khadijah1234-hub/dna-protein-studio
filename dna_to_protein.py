#!/usr/bin/env python3
"""Transcribe a set of DNA sequences to mRNA and translate them into proteins.

Input DNA is assumed to be the coding (sense) strand, written 5' to 3'.

Usage:
    python dna_to_protein.py                          # run built-in examples
    python dna_to_protein.py genes.fasta              # translate a FASTA file
    python dna_to_protein.py genes.fasta -o out.fasta # also save the proteins
    python dna_to_protein.py genes.fasta --frame 2    # start at the 2nd base
    python dna_to_protein.py genes.fasta --to-stop    # end at first stop codon
    python dna_to_protein.py genes.fasta --plot charts # save protein charts
"""

import argparse
import sys

# Standard genetic code. Codons are generated in the order T, C, A, G
# for each of the three positions; '*' marks a stop codon.
BASES = "TCAG"
AMINO_ACIDS = (
    "FFLLSSSSYY**CC*W"  # codons starting with T
    "LLLLPPPPHHQQRRRR"  # codons starting with C
    "IIIMTTTTNNKKSSRR"  # codons starting with A
    "VVVVAAAADDEEGGGG"  # codons starting with G
)
CODON_TABLE = {
    first + second + third: AMINO_ACIDS[16 * i + 4 * j + k]
    for i, first in enumerate(BASES)
    for j, second in enumerate(BASES)
    for k, third in enumerate(BASES)
}

# A, C, G, T plus the IUPAC ambiguity codes
VALID_BASES = set("ACGTRYSWKMBDHVN")


def clean_sequence(sequence):
    """Remove whitespace, upper-case, convert RNA (U) to DNA (T), validate."""
    sequence = "".join(sequence.split()).upper().replace("U", "T")
    invalid = set(sequence) - VALID_BASES
    if invalid:
        raise ValueError(f"invalid characters: {', '.join(sorted(invalid))}")
    return sequence


def transcribe(sequence):
    """Return the mRNA for a coding-strand DNA sequence (T becomes U)."""
    return clean_sequence(sequence).replace("T", "U")


def translate(sequence, frame=1, to_stop=False):
    """Translate one DNA sequence into a protein sequence.

    frame   : 1, 2 or 3 (position of the first base to read)
    to_stop : if True, end translation at the first stop codon

    Codons containing ambiguous bases become 'X'.
    Leftover bases that do not form a full codon are ignored.
    """
    if frame not in (1, 2, 3):
        raise ValueError("frame must be 1, 2 or 3")

    sequence = clean_sequence(sequence)
    protein = []

    for start in range(frame - 1, len(sequence) - 2, 3):
        amino_acid = CODON_TABLE.get(sequence[start:start + 3], "X")
        if amino_acid == "*" and to_stop:
            break
        protein.append(amino_acid)

    return "".join(protein)


def translate_set(sequences, frame=1, to_stop=False):
    """Translate a dictionary of {name: DNA} into {name: protein}.

    An invalid sequence is reported and skipped, so one bad record
    does not stop the rest.
    """
    proteins = {}
    for name, dna in sequences.items():
        try:
            proteins[name] = translate(dna, frame, to_stop)
        except ValueError as error:
            print(f"Skipping '{name}': {error}", file=sys.stderr)
    return proteins


def read_fasta(path):
    """Read a FASTA file into a dictionary of {name: sequence}."""
    records = {}
    name = None

    with open(path, encoding="utf-8-sig") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].strip() or f"sequence_{len(records) + 1}"
                if name in records:
                    raise ValueError(f"duplicate sequence name: {name}")
                records[name] = []
            elif name is None:
                raise ValueError(f"line {line_number}: sequence found before a '>' header")
            else:
                records[name].append(line)

    if not records:
        raise ValueError("no sequences found in the file")
    return {name: "".join(parts) for name, parts in records.items()}


def format_fasta(records, width=60):
    """Format {name: sequence} as FASTA text."""
    lines = []
    for name, sequence in records.items():
        lines.append(f">{name}")
        lines.extend(sequence[i:i + width] for i in range(0, len(sequence), width))
    return "\n".join(lines) + "\n"


def format_report(sequences, proteins):
    """Show the DNA, mRNA and protein for every translated sequence."""
    blocks = []
    for name, protein in proteins.items():
        dna = clean_sequence(sequences[name])
        blocks.append(
            f">{name}\n"
            f"DNA:     {dna}\n"
            f"mRNA:    {transcribe(dna)}\n"
            f"Protein: {protein}\n"
        )
    return "\n".join(blocks)


def main():
    parser = argparse.ArgumentParser(description="Translate DNA sequences to proteins.")
    parser.add_argument("fasta", nargs="?", help="input FASTA file (optional)")
    parser.add_argument("-o", "--output", help="save proteins to this FASTA file")
    parser.add_argument("--frame", type=int, choices=(1, 2, 3), default=1,
                        help="reading frame (default: 1)")
    parser.add_argument("--to-stop", action="store_true",
                        help="end each protein at the first stop codon")
    parser.add_argument("--plot", metavar="FOLDER",
                        help="save protein charts (PNG) in this folder")
    args = parser.parse_args()

    if args.fasta:
        try:
            sequences = read_fasta(args.fasta)
        except (OSError, ValueError) as error:
            sys.exit(f"Error reading {args.fasta}: {error}")
    else:
        sequences = {
            "seq1": "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG",
            "seq2": "ATGTTTGGCAAATAA",
            "seq3_rna": "AUGGAAUUCUAG",
            "seq4_ambiguous": "ATGNNNGGGTAA",
        }

    proteins = translate_set(sequences, args.frame, args.to_stop)
    if not proteins:
        sys.exit("No sequences could be translated.")

    print(format_report(sequences, proteins), end="")

    if args.output:
        try:
            with open(args.output, "w", encoding="utf-8") as handle:
                handle.write(format_fasta(proteins))
        except OSError as error:
            sys.exit(f"Error writing {args.output}: {error}")
        print(f"\nSaved {len(proteins)} protein sequence(s) to {args.output}")

    if args.plot:
        # Imported here so the translator still works without matplotlib
        try:
            import protein_visuals
        except ImportError as error:
            sys.exit(f"Charts need protein_visuals.py and matplotlib: {error}")
        try:
            paths = protein_visuals.save_plots(proteins, args.plot)
        except OSError as error:
            sys.exit(f"Error saving charts: {error}")
        print(f"\nSaved {len(paths)} chart(s) to {args.plot}")


if __name__ == "__main__":
    main()
