"""A designed web interface for the DNA to protein translator.

Keep this file with dna_to_protein.py and protein_visuals.py, then run:
    python -m pip install --upgrade streamlit matplotlib
    python -m streamlit run dna_app.py

The app opens in your web browser. Press Ctrl+C in the terminal to stop it.
"""

import json
import os
import re
import tempfile
import urllib.error
import urllib.request

import streamlit as st

import dna_to_protein as dp
import protein_visuals as pv

EXAMPLE = """>seq1
ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG
>longer_example
ATGAAAGCTCTGATTGTTCTGGGTCTGGTGCTGCTGAGCGTTACCGTTCAGGGCAAAGTGTTTGAACGTTGCGAACTGGCGCGTACCTAA
"""

VIEWER_SCRIPT = "https://cdn.jsdelivr.net/npm/3dmol@2.5.5/build/3Dmol-min.js"

# Background and text colour for each base
BASE_COLORS = {
    "A": ("#00b894", "#191919"), "T": ("#ec4647", "white"), "U": ("#ec4647", "white"),
    "G": ("#f2a600", "#191919"), "C": ("#257de0", "white"),
}
MAX_COLORED_BASES = 3000  # very long sequences would slow the page down

# Page colours. See-through backgrounds work in both light and dark mode.
STYLE = """
<style>
.stApp {
  background-image:
    radial-gradient(circle at 15% 10%, rgba(124,58,237,.16), transparent 40%),
    radial-gradient(circle at 90% 25%, rgba(236,72,153,.15), transparent 40%),
    radial-gradient(circle at 60% 95%, rgba(20,184,166,.18), transparent 45%);
  background-attachment: fixed;
}
[data-testid="stHeader"] { background: transparent; }
[data-testid="stSidebar"] {
  background-image: linear-gradient(180deg, rgba(124,58,237,.22),
                    rgba(236,72,153,.14), rgba(20,184,166,.20));
}
.hero {
  background: linear-gradient(120deg, #6d28d9, #be185d, #c2410c, #6d28d9);
  background-size: 300% 300%; animation: flow 12s ease infinite;
  padding: 30px 34px; border-radius: 22px; margin-bottom: 20px; color: white;
  box-shadow: 0 12px 30px rgba(190,24,93,.35);
}
.hero-title { font-size: 2.4rem; font-weight: 900; }
@keyframes flow { 0%,100% { background-position: 0% 50% } 50% { background-position: 100% 50% } }
@media (prefers-reduced-motion: reduce) { .hero { animation: none } }
.cards { display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr));
         gap: 14px; margin: 8px 0 14px; }
.card { border-radius: 18px; padding: 16px 20px; color: white;
        box-shadow: 0 8px 20px rgba(0,0,0,.18); transition: transform .15s; }
.card:hover { transform: translateY(-4px); }
.card-label { font-size: .9rem; font-weight: 600; }
.card-value { font-size: 2.1rem; font-weight: 900; }
.card-note { font-size: .75rem; }
button[role="tab"], [data-testid="stTab"] {
  background: rgba(124,58,237,.14); border-radius: 999px; padding: 4px 18px; margin-right: 6px;
}
button[role="tab"][aria-selected="true"], [data-testid="stTab"][aria-selected="true"] {
  background: linear-gradient(90deg, #6d28d9, #be185d);
}
button[role="tab"][aria-selected="true"] *, [data-testid="stTab"][aria-selected="true"] * {
  color: white !important;
}
[data-testid="stDownloadButton"] button {
  background: linear-gradient(90deg, #6d28d9, #be185d); color: white; border: 0;
  border-radius: 999px; font-weight: 700;
}
</style>
"""


def parse_input(text):
    """Turn pasted or uploaded text into {name: sequence}."""
    text = text.strip()
    if not text:
        raise ValueError("Paste a DNA sequence or upload a FASTA file.")
    if not text.startswith(">"):
        return {"sequence_1": text}

    # read_fasta reads from a file, so save the text to a temporary one
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "input.fasta")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(text)
        return dp.read_fasta(path)


@st.cache_data(show_spinner="Downloading structure...")
def fetch_structure(pdb_id):
    """Download a structure from the RCSB Protein Data Bank."""
    url = f"https://files.rcsb.org/download/{pdb_id}.cif"
    with urllib.request.urlopen(url, timeout=30) as response:
        return response.read().decode("utf-8")


def viewer_html(data, file_format, style):
    """A small web page that draws the structure with 3Dmol.js."""
    styles = {
        "Cartoon": {"cartoon": {"color": "spectrum"}},
        "Sticks": {"stick": {}},
        "Spheres": {"sphere": {"scale": 0.8}},
    }
    # Escape "<" so file contents cannot break out of the script
    safe_data = json.dumps(data).replace("<", "\\u003c")
    return f"""
    <style>body {{ margin: 0 }}</style>
    <div id="viewer" style="width:100%;height:480px;position:relative;box-sizing:border-box;
         overflow:hidden;border:1px solid #ddd;border-radius:12px;background:white"></div>
    <script src="{VIEWER_SCRIPT}"></script>
    <script>
      const box = document.getElementById("viewer");
      if (typeof $3Dmol === "undefined") {{
        box.textContent = "The 3D viewer could not load. Check your internet connection.";
      }} else {{
        const viewer = $3Dmol.createViewer(box, {{backgroundColor: "white"}});
        viewer.addModel({safe_data}, "{file_format}");
        viewer.setStyle({{}}, {json.dumps(styles[style])});
        viewer.zoomTo();
        viewer.render();
      }}
    </script>
    """


def show_header():
    st.markdown(STYLE, unsafe_allow_html=True)
    st.markdown(
        '<div class="hero"><div class="hero-title">🧬 DNA to Protein Studio</div>'
        "<div>Transcribe, translate and explore your proteins</div></div>",
        unsafe_allow_html=True,
    )


def show_cards(dna_length, facts):
    """Four coloured summary cards."""
    mass = "n/a" if facts["mass"] is None else f"{facts['mass'] / 1000:.2f} kDa"
    gravy = "n/a" if facts["gravy"] is None else f"{facts['gravy']:.2f}"
    cards = [
        ("🧬 DNA bases", dna_length, "total length", "#6d28d9", "#a21caf"),
        ("🔗 Amino acids", facts["length"], "up to first stop", "#1d4ed8", "#0e7490"),
        ("⚖️ Approx. mass", mass, "of that protein", "#be185d", "#c2410c"),
        ("💧 GRAVY score", gravy, "above 0 = hydrophobic", "#047857", "#0f766e"),
    ]
    html = "".join(
        f'<div class="card" style="background:linear-gradient(135deg,{start},{end})">'
        f'<div class="card-label">{label}</div><div class="card-value">{value}</div>'
        f'<div class="card-note">{note}</div></div>'
        for label, value, note, start, end in cards
    )
    st.markdown(f'<div class="cards">{html}</div>', unsafe_allow_html=True)


def show_bases(sequence):
    """Show DNA or RNA with a colour for each base, plus a copy box."""
    blocks = []
    for base in sequence[:MAX_COLORED_BASES]:
        background, text = BASE_COLORS.get(base, ("#9a9a9a", "#191919"))
        blocks.append(
            f'<span style="display:inline-block;width:1.6em;margin:1px;padding:3px 0;'
            f"text-align:center;border-radius:6px;font-family:monospace;font-weight:800;"
            f'background:{background};color:{text}">{base}</span>'
        )
    st.html(f'<div style="line-height:2.1">{"".join(blocks)}</div>')
    if len(sequence) > MAX_COLORED_BASES:
        st.caption(f"Colours show the first {MAX_COLORED_BASES} bases. "
                   "The copy box has the full sequence.")
    with st.expander("Copy as plain text"):
        st.code(sequence, language=None, wrap_lines=True)


def sidebar_inputs():
    """Collect the DNA text and options from the left panel."""
    with st.sidebar:
        st.header("Input")
        upload = st.file_uploader("Upload a FASTA file",
                                  type=["fasta", "fa", "fna", "txt"])
        if upload is None:
            text = st.text_area("Or paste coding-strand DNA", EXAMPLE, height=220)
        else:
            try:
                text = upload.getvalue().decode("utf-8-sig")
            except UnicodeDecodeError:
                st.error("This file is not plain text.")
                text = ""
            st.caption("Using the uploaded file. Remove it to paste text instead.")

        st.header("Options")
        frame = st.radio("Reading frame", [1, 2, 3], horizontal=True)
        to_stop = st.toggle("End protein at first stop codon")
        window = st.slider("Hydrophobicity window", 3, 21, 9, step=2)
    return text, frame, to_stop, window


def structure_tab(protein):
    st.info("The 3D model comes from the PDB ID or file you provide. "
            "It is **not** calculated from your DNA, so check that it is the same protein.")

    chain = "".join(aa for aa in pv.first_chain(protein) if aa != "X")
    if chain:
        st.markdown("**To predict a structure for your protein**, copy this sequence into "
                    "[AlphaFold Server](https://alphafoldserver.com), download the results, "
                    "unzip them and upload a `.cif` file below. "
                    "Very short peptides may not give a useful model.")
        st.code(chain, language=None, wrap_lines=True)
        if "X" in pv.first_chain(protein):
            st.warning("Unknown residues (X) were removed, so this is not the exact protein.")

    source = st.radio("Structure source", ["PDB ID", "Upload file"], horizontal=True)
    data, file_format = None, "cif"

    if source == "PDB ID":
        pdb_id = st.text_input("Protein Data Bank ID", placeholder="e.g. 1UBQ (ubiquitin)")
        pdb_id = pdb_id.strip().upper()
        if pdb_id:
            if not re.fullmatch(r"[0-9][A-Z0-9]{3}", pdb_id):
                st.error("A PDB ID is 4 characters and starts with a number.")
            else:
                try:
                    data = fetch_structure(pdb_id)
                except (urllib.error.URLError, TimeoutError, UnicodeDecodeError) as error:
                    st.error(f"Could not download {pdb_id}: {error}")
    else:
        structure = st.file_uploader("Structure file", type=["pdb", "cif"])
        if structure is not None:
            data = structure.getvalue().decode("utf-8", errors="replace")
            file_format = "pdb" if structure.name.lower().endswith(".pdb") else "cif"

    if data:
        style = st.radio("Style", ["Cartoon", "Sticks", "Spheres"], horizontal=True)
        st.iframe(viewer_html(data, file_format, style), height=500)
        st.caption("Drag to rotate. Scroll to zoom.")


def main():
    st.set_page_config(page_title="DNA to Protein Studio", page_icon="🧬", layout="wide")
    show_header()
    text, frame, to_stop, window = sidebar_inputs()

    try:
        sequences = parse_input(text)
    except (OSError, ValueError) as error:
        st.warning(str(error))
        return

    # Translate one at a time so each warning can be shown on the page
    proteins = {}
    for name, dna in sequences.items():
        try:
            proteins[name] = dp.translate(dna, frame, to_stop)
        except ValueError as error:
            st.warning(f"Skipped '{name}': {error}")
    if not proteins:
        st.error("No sequences could be translated.")
        return

    name = st.selectbox(f"Choose a sequence ({len(proteins)} translated)", list(proteins))
    protein = proteins[name]
    dna = dp.clean_sequence(sequences[name])
    facts = pv.summarise(protein)

    show_cards(len(dna), facts)

    sequence_view, charts, structure_view, downloads = st.tabs(
        ["🔤 Sequences", "📊 Protein charts", "🔮 3D structure", "⬇️ Download"])

    with sequence_view:
        st.subheader("Protein")
        if protein:
            st.html(pv.colored_sequence_html(protein))
        else:
            st.write("This sequence is too short to give a protein.")
        st.subheader("DNA")
        show_bases(dna)
        st.subheader("mRNA")
        show_bases(dp.transcribe(dna))

    with charts:
        st.caption("Charts and measurements use the protein up to the first stop codon.")
        st.pyplot(pv.composition_figure(protein))
        st.pyplot(pv.hydrophobicity_figure(protein, window))
        with st.expander("See the counts as a table"):
            st.table([{"Amino acid": aa, "Count": count}
                      for aa, count in pv.composition(protein).items()])

    with structure_view:
        structure_tab(protein)

    with downloads:
        st.download_button("Download all proteins (FASTA)",
                           dp.format_fasta(proteins), "proteins.fasta")
        st.download_button("Download full report (text)",
                           dp.format_report(sequences, proteins), "report.txt")


if __name__ == "__main__":
    main()
