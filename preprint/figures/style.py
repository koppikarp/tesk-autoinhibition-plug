"""Shared Nature/preprint styling and Okabe-Ito + Deep Red palette for TESK1/TESK2 figures.

Typography calibrated 1:1 to XeLaTeX/Tectonic 7.0 in width:
  - Helvetica for regular text (7.0-8.5 pt)
  - Menlo for monospace strings (motifs, residues, accessions)
  - Computer Modern (mathtext.fontset='cm') for math symbols
  - Pure black (#000000) for all text and borders; pure white (#FFFFFF) backgrounds.
"""
from pathlib import Path
from fignimble import Labels, Style

FIG_DIR = Path(__file__).resolve().parent
PREPRINT_DIR = FIG_DIR.parent
DEEPDIVE_DIR = PREPRINT_DIR.parent
RES_DIR = DEEPDIVE_DIR / "results"
DATA_DIR = DEEPDIVE_DIR / "data"
TD_DIR = DATA_DIR / "triage_tesk"

PAL = {
    # Okabe-Ito bases + Deep Red primary accent
    "blue": "#0072B2",         # Okabe-Ito Blue (TESK1 / Kinase core)
    "blue_lt": "#EDF5FA",
    "green": "#009E73",        # Okabe-Ito Bluish Green (14-3-3 switch / WT docked)
    "green_lt": "#E7F6F2",
    "orange": "#E69F00",       # Okabe-Ito Orange (TESK2 / Secondary signal)
    "orange_lt": "#FDF6E8",
    "purple": "#CC79A7",       # Okabe-Ito Reddish Purple (LIMK1/2 paralog control)
    "purple_lt": "#FBF5F8",
    "red": "#A50F15",          # Deep Red primary accent (Autoinhibitory Plug / hotspots / ddG)
    "red_lt": "#F8ECEC",
    # Non-text structural elements ONLY
    "gray": "#AEB8C0",
    "gray_lt": "#D6DDE3",
    "ink": "#000000",          # Pure black text, axes, borders
    "white": "#FFFFFF",
}

STYLE = Style.journal(
    "nature",
    font="Helvetica",
    size=7.2,
    linewidth=0.65,
    labels=Labels.journal("nature", case="upper"),
    palette=[
        PAL["red"],
        PAL["blue"],
        PAL["green"],
        PAL["orange"],
        PAL["purple"],
        PAL["gray"],
    ],
    despine=True,
    rc={
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Helvetica Neue", "Arial"],
        "font.monospace": ["Menlo", "Courier"],
        "mathtext.fontset": "cm",
        "text.hinting": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "text.color": "#000000",
        "axes.labelcolor": "#000000",
        "xtick.color": "#000000",
        "ytick.color": "#000000",
        "axes.edgecolor": "#000000",
        "figure.facecolor": "#FFFFFF",
        "axes.facecolor": "#FFFFFF",
    },
)
