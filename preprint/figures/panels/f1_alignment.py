"""Figure 1, Panel D: Chordate plug alignment and human/rodent 14-3-3 numbering table."""
from style import PAL


def draw(fig):
    ax = fig.add_subplot(111)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    rows = [
        ("H. sapiens TESK1 (Q15569)", "376-TPVNPFSLREDLRGGKIKLLDTPS", "pSer437", PAL["red_lt"]),
        ("R. norvegicus TESK1 (Q63572)", "376-TPVNPFSLREDLRGGKIKLLDTPC", "pSer439", PAL["white"]),
        ("M. musculus TESK1 (O70146)", "376-TPVNPFSLREDLRGGKIKLLDTPC", "pSer439", PAL["white"]),
        ("G. gallus TESK1", "    TPVNPFSLREDLRGGKIKLLDTPS", "Conserved", PAL["white"]),
        ("H. sapiens TESK2 (Q96S53)", "397-TPVNPFSARQDLMGGKIKFFDLPS", "pSer456", PAL["red_lt"]),
        ("X. tropicalis TESK2", "    TPVNPFSARQDLMGGKIKFFDLPS", "Conserved", PAL["white"]),
        ("D. rerio TESK2", "    TPVNPFSARQDLKGGKIKFFDLPS", "Conserved", PAL["white"]),
        ("B. lanceolatum (A0A8J9YXQ4)", "348-TAVNPFSTIEHLKGGRTKLLDNPS", "Absent (>550 Myr)", PAL["orange_lt"]),
    ]

    ax.text(0.00, 0.94, "Taxon / Accession", fontsize=6.8, fontweight="bold", color=PAL["ink"])
    ax.text(0.39, 0.94, "Autoinhibitory Plug", fontsize=6.8, fontweight="bold", color=PAL["ink"])
    ax.text(0.81, 0.94, "14-3-3", fontsize=6.8, fontweight="bold", color=PAL["ink"])
    ax.plot([0.00, 1.00], [0.90, 0.90], color=PAL["ink"], lw=0.8)

    y0 = 0.81
    for i, (tx, mot, s14, bg) in enumerate(rows):
        yy = y0 - i * 0.105
        if bg != PAL["white"]:
            ax.fill_between([0.00, 1.00], yy - 0.032, yy + 0.052, color=bg, edgecolor="none", zorder=0)
        ax.plot([0.00, 1.00], [yy - 0.038, yy - 0.038], color=PAL["gray_lt"], lw=0.4, zorder=1)
        is_key = "sapiens" in tx or "lanceolatum" in tx
        ax.text(0.00, yy, tx, fontsize=5.8, family="monospace", fontweight="bold" if is_key else "normal", color=PAL["ink"])
        ax.text(0.39, yy, mot, fontsize=5.8, family="monospace", fontweight="bold" if is_key else "normal", color=PAL["red"])
        ax.text(0.81, yy, s14, fontsize=6.0, family="monospace" if "pSer" in s14 else "sans-serif", color=PAL["ink"])

    ax.set_title("Chordate plug conservation & numbering reconciliation", fontsize=8.0, fontweight="bold", pad=5)
