"""A simple window for dna_to_protein.py.

Keep this file in the same folder as dna_to_protein.py, then run:
    python dna_gui.py
"""

import contextlib
import io
import os
import tempfile
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from tkinter.scrolledtext import ScrolledText

import dna_to_protein as dp

EXAMPLE = """>seq1
ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG
>seq2
ATGTTTGGCAAATAA
"""

FILE_TYPES = [("FASTA files", "*.fasta *.fa *.fna *.txt"), ("All files", "*.*")]


def parse_input(text):
    """Turn the text in the input box into {name: sequence}."""
    text = text.strip()
    if not text:
        raise ValueError("Paste a DNA sequence or open a FASTA file first.")

    if not text.startswith(">"):
        return {"sequence_1": text}  # plain DNA without a name line

    # read_fasta reads from a file, so save the text to a temporary one
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "input.fasta")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(text)
        return dp.read_fasta(path)


class TranslatorApp:
    def __init__(self, root):
        self.proteins = {}

        root.title("DNA to Protein Translator")
        root.geometry("820x640")
        root.minsize(640, 480)

        frame = ttk.Frame(root, padding=12)
        frame.pack(fill="both", expand=True)
        frame.columnconfigure(0, weight=1)
        frame.rowconfigure(1, weight=1)  # input box grows with the window
        frame.rowconfigure(4, weight=2)  # results box grows more

        # Input area
        ttk.Label(frame, text="DNA coding strand (plain sequence or FASTA):").grid(
            row=0, column=0, sticky="w")
        self.input_box = ScrolledText(frame, height=8, wrap="char", font="TkFixedFont")
        self.input_box.grid(row=1, column=0, sticky="nsew", pady=(4, 8))

        # Options and buttons
        controls = ttk.Frame(frame)
        controls.grid(row=2, column=0, sticky="ew")

        ttk.Button(controls, text="Open file", command=self.open_file).pack(side="left")
        ttk.Button(controls, text="Example", command=self.load_example).pack(
            side="left", padx=6)

        ttk.Label(controls, text="Reading frame:").pack(side="left", padx=(10, 4))
        self.frame_choice = tk.IntVar(value=1)
        ttk.Combobox(controls, textvariable=self.frame_choice, values=(1, 2, 3),
                     width=3, state="readonly").pack(side="left")

        self.to_stop = tk.BooleanVar(value=False)
        ttk.Checkbutton(controls, text="End at first stop codon",
                        variable=self.to_stop).pack(side="left", padx=12)

        ttk.Button(controls, text="Translate", command=self.translate).pack(side="right")

        # Results area
        ttk.Label(frame, text="Results:").grid(row=3, column=0, sticky="w", pady=(10, 0))
        self.output_box = ScrolledText(frame, height=14, wrap="char",
                                       font="TkFixedFont", state="disabled")
        self.output_box.grid(row=4, column=0, sticky="nsew", pady=(4, 8))
        # Lets you select and copy results even though the box is read-only
        self.output_box.bind("<Button-1>", lambda event: self.output_box.focus_set())

        bottom = ttk.Frame(frame)
        bottom.grid(row=5, column=0, sticky="ew")
        self.status = ttk.Label(bottom, text="Ready")
        self.status.pack(side="left")
        ttk.Button(bottom, text="Save proteins", command=self.save).pack(side="right")
        ttk.Button(bottom, text="Clear", command=self.clear).pack(side="right", padx=6)

    def set_input(self, text):
        self.input_box.delete("1.0", "end")
        self.input_box.insert("1.0", text)

    def set_output(self, text):
        self.output_box.configure(state="normal")
        self.output_box.delete("1.0", "end")
        self.output_box.insert("1.0", text)
        self.output_box.configure(state="disabled")

    def load_example(self):
        self.set_input(EXAMPLE)
        self.set_output("")
        self.status.configure(text="Example loaded. Click Translate.")

    def open_file(self):
        path = filedialog.askopenfilename(filetypes=FILE_TYPES)
        if not path:  # the user pressed Cancel
            return
        try:
            with open(path, encoding="utf-8-sig") as handle:
                text = handle.read()
        except (OSError, UnicodeError) as error:
            messagebox.showerror("Could not open file", str(error))
            return
        self.set_input(text)
        self.set_output("")
        self.status.configure(text=f"Opened {os.path.basename(path)}")

    def translate(self):
        """Translate the input. Returns True if at least one sequence worked."""
        self.proteins = {}
        self.set_output("")

        try:
            sequences = parse_input(self.input_box.get("1.0", "end"))
        except (OSError, ValueError) as error:
            self.status.configure(text="Nothing translated")
            messagebox.showerror("Input problem", str(error))
            return False

        # translate_set prints its warnings, so capture them to show in the window
        warnings = io.StringIO()
        with contextlib.redirect_stderr(warnings):
            self.proteins = dp.translate_set(
                sequences, self.frame_choice.get(), self.to_stop.get())

        report = dp.format_report(sequences, self.proteins)
        if warnings.getvalue():
            report = warnings.getvalue() + "\n" + report
        self.set_output(report)

        skipped = len(sequences) - len(self.proteins)
        self.status.configure(
            text=f"Translated: {len(self.proteins)}   Skipped: {skipped}")
        return bool(self.proteins)

    def save(self):
        # Translate again so the saved file matches what is on screen now
        if not self.translate():
            return
        path = filedialog.asksaveasfilename(
            defaultextension=".fasta", initialfile="proteins.fasta",
            filetypes=FILE_TYPES)
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8") as handle:
                handle.write(dp.format_fasta(self.proteins))
        except OSError as error:
            messagebox.showerror("Could not save file", str(error))
            return
        self.status.configure(text=f"Saved to {os.path.basename(path)}")

    def clear(self):
        self.proteins = {}
        self.set_input("")
        self.set_output("")
        self.status.configure(text="Ready")


def main():
    root = tk.Tk()
    TranslatorApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
