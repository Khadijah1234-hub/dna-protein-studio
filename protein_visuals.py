"""Protein analysis and charts, shared by dna_to_protein.py and dna_app.py.

All analysis uses the protein up to the first stop codon.
Needs matplotlib:  python -m pip install matplotlib
"""

import os
import re
from html import escape

from matplotlib.figure import Figure
from matplotlib.patches import Patch

# Residue groups by side chain: (letters, colour)
GROUPS = {
    "Nonpolar": ("AVILMFWPG", "#f2a600"),
    "Polar": ("STNQCY", "#00b894"),
    "Positive": ("KRH", "#257de0"),
    "Negative": ("DE", "#ec4647"),
}

# Kyte-Doolittle hydrophobicity scale (positive = water-avoiding)
KYTE_DOOLITTLE = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Average mass of each amino acid inside a chain, in daltons
RESIDUE_MASS = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "Q": 128.1307, "E": 129.1155, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
}
WATER = 18.0153
UNKNOWN_COLOR = "#9a9a9a"
INK = "#191919"
QUIET = "#666666"


def first_chain(protein):
    """Return the part of a protein before the first stop (*)."""
    return protein.split("*")[0]


def residue_color(residue):
    for letters, color in GROUPS.values():
        if residue in letters:
            return color
    return UNKNOWN_COLOR


def summarise(protein):
    """Basic facts about a protein. Values that cannot be worked out are None."""
    chain = first_chain(protein)
    known = [aa for aa in chain if aa in KYTE_DOOLITTLE]
    unknown = len(chain) - len(known)

    mass = None
    if chain and not unknown:
        mass = sum(RESIDUE_MASS[aa] for aa in chain) + WATER

    gravy = None  # GRAVY = average hydrophobicity
    if known:
        gravy = sum(KYTE_DOOLITTLE[aa] for aa in known) / len(known)

    return {"length": len(chain), "unknown": unknown, "mass": mass, "gravy": gravy}


def composition(protein):
    """Count each known amino acid: {letter: count}, most common first."""
    chain = first_chain(protein)
    counts = {aa: chain.count(aa) for aa in KYTE_DOOLITTLE if aa in chain}
    return dict(sorted(counts.items(), key=lambda item: (-item[1], item[0])))


def hydrophobicity(protein, window=9):
    """Sliding-window average. Returns (positions, scores).

    A window longer than the protein is shortened to fit.
    Unknown residues (X) are left out of each average.
    """
    chain = first_chain(protein)
    window = max(1, min(window, len(chain)))
    positions, scores = [], []
    for start in range(len(chain) - window + 1):
        values = [KYTE_DOOLITTLE[aa] for aa in chain[start:start + window]
                  if aa in KYTE_DOOLITTLE]
        positions.append(start + (window + 1) / 2)  # middle of the window
        scores.append(sum(values) / len(values) if values else float("nan"))
    return positions, scores


def colored_sequence_html(protein):
    """The whole protein as coloured blocks, one per amino acid."""
    blocks = []
    for position, aa in enumerate(protein, start=1):
        color = "#d9d9d9" if aa == "*" else residue_color(aa)
        text = "white" if color in ("#257de0", "#ec4647") else INK
        blocks.append(
            f'<span title="Position {position}: {escape(aa)}" style="display:inline-block;'
            f"width:2em;margin:2px;padding:5px 0;text-align:center;border-radius:8px;"
            f"font-family:monospace;font-weight:800;color:{text};background:{color};"
            f'box-shadow:0 2px 5px {color}88">{escape(aa)}</span>'
        )
    legend = "".join(
        f'<span style="margin-right:16px"><span style="display:inline-block;width:10px;'
        f'height:10px;background:{color};margin-right:6px"></span>{name}</span>'
        for name, (_, color) in GROUPS.items()
    )
    return f'<div style="line-height:2.4">{"".join(blocks)}</div><div>{legend}</div>'


def _new_chart(title):
    figure = Figure(figsize=(8, 3.6), dpi=150, facecolor="white", layout="constrained")
    axes = figure.subplots()
    axes.set_title(title, loc="left", color=INK, fontsize=12, fontweight="bold")
    axes.spines[["top", "right"]].set_visible(False)
    axes.spines[["left", "bottom"]].set_color("#bbbbbb")
    axes.tick_params(colors=QUIET)
    return figure, axes


def composition_figure(protein):
    """Bar chart of how often each amino acid appears."""
    counts = composition(protein)
    figure, axes = _new_chart("Amino acid composition")
    if not counts:
        axes.text(0.5, 0.5, "No amino acids before the first stop",
                  ha="center", va="center", transform=axes.transAxes, color=QUIET)
        return figure

    axes.bar(list(counts), list(counts.values()), width=0.7,
             color=[residue_color(aa) for aa in counts])
    axes.set_ylabel("Count", color=QUIET)
    axes.set_ylim(0, max(counts.values()) * 1.35)  # room for the legend
    axes.yaxis.get_major_locator().set_params(integer=True)
    axes.legend(
        handles=[Patch(color=color, label=name) for name, (_, color) in GROUPS.items()],
        ncols=4, frameon=False, fontsize=8, loc="upper right", labelcolor=INK)
    return figure


def hydrophobicity_figure(protein, window=9):
    """Line chart of hydrophobicity along the protein."""
    length = len(first_chain(protein))
    used = max(1, min(window, length))
    positions, scores = hydrophobicity(protein, window)
    figure, axes = _new_chart(f"Hydrophobicity (Kyte-Doolittle, window {used})")
    if not positions:
        axes.text(0.5, 0.5, "No amino acids before the first stop",
                  ha="center", va="center", transform=axes.transAxes, color=QUIET)
        return figure

    axes.axhline(0, color="#999999", linewidth=1, linestyle="--")
    # Warm shading above zero (water-avoiding), cool shading below (water-loving)
    for above, color in ((True, "#f2a600"), (False, "#257de0")):
        axes.fill_between(positions, scores, 0, interpolate=True, color=color, alpha=0.35,
                          where=[(score >= 0) == above for score in scores])
    axes.plot(positions, scores, color="#6a4ce2", linewidth=2,
              marker="o" if len(positions) < 40 else None, markersize=5)
    axes.set_xlim(0.5, length + 0.5)
    axes.xaxis.get_major_locator().set_params(integer=True)
    axes.set_xlabel("Amino acid position", color=QUIET)
    axes.set_ylabel("Higher = more hydrophobic", color=QUIET)
    return figure


def save_plots(proteins, folder, window=9):
    """Save both charts for every protein as PNG files. Returns the file paths."""
    os.makedirs(folder, exist_ok=True)
    paths = []
    for number, (name, protein) in enumerate(proteins.items(), start=1):
        # Keep file names safe; the number stops two names from clashing
        safe = re.sub(r"[^A-Za-z0-9_-]+", "_", name)[:50]
        for kind, figure in (
            ("composition", composition_figure(protein)),
            ("hydrophobicity", hydrophobicity_figure(protein, window)),
        ):
            path = os.path.join(folder, f"{number}_{safe}_{kind}.png")
            figure.savefig(path)
            paths.append(path)
    return paths
