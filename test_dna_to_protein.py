"""Test every function in dna_to_protein.py using one specific DNA sequence.

Keep this file in the same folder as dna_to_protein.py, then run:
    python test_dna_to_protein.py      (terminal or VS Code)
    %run test_dna_to_protein.py        (Jupyter Notebook)

`assert` means "check that this is true". If a check fails,
Python stops with an AssertionError.
"""

import os
import sys
import tempfile

# STEP 0: import our own script as a library.
# The file name is dna_to_protein.py, so we import dna_to_protein (no ".py").
# "as dp" gives it a short nickname, so we write dp.translate(...)
import dna_to_protein as dp

# The sequence used in every test below (39 bases = 13 codons)
NAME = "test_gene"
DNA = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"

# The answers we expect for this sequence
EXPECTED_MRNA = "AUGGCCAUUGUAAUGGGCCGCUGAAAGGGUGCCCGAUAG"
EXPECTED_PROTEIN = "MAIVMGR*KGAR*"

print("Imported the library from:", dp.__file__)
print("Test sequence:", DNA)


print("\n--- 1. CODON_TABLE ---")
first_codon = DNA[0:3]
print(first_codon, "->", dp.CODON_TABLE[first_codon])
assert dp.CODON_TABLE[first_codon] == "M"


print("\n--- 2. clean_sequence ---")
# The same sequence, typed messily: small letters, spaces and a line break
messy = "atggccattg taatgggccg\nctgaaagggt gcccgatag"
cleaned = dp.clean_sequence(messy)
print("Before:", repr(messy))
print("After: ", cleaned)
assert cleaned == DNA


print("\n--- 3. transcribe ---")
mrna = dp.transcribe(DNA)
print("mRNA:", mrna)
assert mrna == EXPECTED_MRNA


print("\n--- 4. translate ---")
protein = dp.translate(DNA)
print("Whole sequence:", protein)
assert protein == EXPECTED_PROTEIN

short_protein = dp.translate(DNA, to_stop=True)
print("Up to 1st stop:", short_protein)
assert short_protein == "MAIVMGR"

frame2 = dp.translate(DNA, frame=2)
frame3 = dp.translate(DNA, frame=3)
print("Frame 2:       ", frame2)
print("Frame 3:       ", frame3)
assert frame2 == "WPL*WAAERVPD"
assert frame3 == "GHCNGPLKGCPI"


print("\n--- 5. translate_set ---")
# A set (dictionary) of sequences: our gene, plus a damaged copy
sequences = {NAME: DNA, "damaged_gene": DNA + "ZZZ"}
proteins = dp.translate_set(sequences)  # skips the damaged copy with a warning
print(proteins)
assert proteins == {NAME: EXPECTED_PROTEIN}


# The last four functions work with files, so we use a temporary folder.
# It is deleted automatically when the indented block ends.
with tempfile.TemporaryDirectory() as folder:
    input_file = os.path.join(folder, "input.fasta")
    output_file = os.path.join(folder, "output.fasta")

    # Save our sequence in FASTA format, split over two lines
    with open(input_file, "w", encoding="utf-8") as handle:
        handle.write(f">{NAME}\n{DNA[:20]}\n{DNA[20:]}\n")

    print("\n--- 6. read_fasta ---")
    records = dp.read_fasta(input_file)
    print(records)
    assert records == {NAME: DNA}

    print("\n--- 7. format_fasta ---")
    fasta_text = dp.format_fasta(proteins, width=5)  # 5 letters per line
    print(fasta_text, end="")
    assert fasta_text == ">test_gene\nMAIVM\nGR*KG\nAR*\n"

    print("\n--- 8. format_report ---")
    report = dp.format_report(records, proteins)
    print(report, end="")
    assert report == (
        f">{NAME}\n"
        f"DNA:     {DNA}\n"
        f"mRNA:    {EXPECTED_MRNA}\n"
        f"Protein: {EXPECTED_PROTEIN}\n"
    )

    print("\n--- 9. main ---")
    # sys.argv holds the words typed in the terminal. We fill it in ourselves
    # so main() behaves as if we typed this command, then restore it.
    original_argv = sys.argv
    sys.argv = ["dna_to_protein.py", input_file, "-o", output_file]
    try:
        dp.main()
    finally:
        sys.argv = original_argv

    with open(output_file, encoding="utf-8") as handle:
        saved = handle.read()
    print("\nSaved file contains:")
    print(saved, end="")
    assert saved == f">{NAME}\n{EXPECTED_PROTEIN}\n"

print("\nAll tests passed.")
