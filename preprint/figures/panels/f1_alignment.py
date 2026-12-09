"""Figure 1, Panel D: Chordate plug alignment and human/rodent 14-3-3 numbering table."""
from style import PAL


def draw(fig):
    ax = fig.add_subplot(111)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    rows = [
        ("H. sapiens TESK1 (Q15569)", "376-TRVNPFSLREDLRGGKIKLLDTPS", "pSer437", PAL["red_lt"]),
        ("R. norvegicus TESK1 (Q63572)", "376-TRVNPFSLREDLRGGKIKLLDTPC", "pSer439", PAL["white"]),
        ("M. musculus TESK1 (O70146)", "376-TRVNPFSLREDLRGGKIKLLDTPC", "pSer439", PAL["white"]),
        ("G. gallus TESK1 (R4GJB8)", "412-PRVNPFSQREDLKGGKIKLFDIPS", "Conserved", PAL["white"]),
        ("H. sapiens TESK2 (Q96S53)", "397-PKVNPFSARQDLMGGKIKFFDLPS", "pSer456", PAL["red_lt"]),
        ("X. tropicalis TESK2 (Q0V9Q5)", "355-RKVNPFSAREDLKG-RIKFFDMPS", "Conserved", PAL["white"]),
        ("D. rerio TESK2 (A2VCY1)", "408-PKVNPFSAREDLKGGKIKFYDMPS", "Conserved", PAL["white"]),
        ("B. lanceolatum (A0A8J9YXQ4)", "426-SRVNPFSTIEHLKGGRTKLLDNPS", "Absent (>550 Myr)", PAL["orange_lt"]),
    ]

    ax.text(0.00, 0.94, "Taxon / Accession", fontsize=6.8, fontweight="bold", color=PAL["ink"])
    ax.text(0.41, 0.94, "Extended Plug (24 aa)", fontsize=6.8, fontweight="bold", color=PAL["ink"])
    ax.text(0.82, 0.94, "14-3-3", fontsize=6.8, fontweight="bold", color=PAL["ink"])
    ax.plot([0.00, 1.00], [0.90, 0.90], color=PAL["ink"], lw=0.8)

    y0 = 0.81
    for i, (tx, mot, s14, bg) in enumerate(rows):
        yy = y0 - i * 0.105
        if bg != PAL["white"]:
            ax.fill_between([0.00, 1.00], yy - 0.032, yy + 0.052, color=bg, edgecolor="none", zorder=0)
        ax.plot([0.00, 1.00], [yy - 0.038, yy - 0.038], color=PAL["gray_lt"], lw=0.4, zorder=1)
        is_key = "sapiens" in tx or "lanceolatum" in tx
        ax.text(0.00, yy, tx, fontsize=5.5, family="monospace", fontweight="bold" if is_key else "normal", color=PAL["ink"])
        ax.text(0.41, yy, mot, fontsize=5.5, family="monospace", fontweight="bold" if is_key else "normal", color=PAL["red"])
        ax.text(0.82, yy, s14, fontsize=5.8, family="monospace" if "pSer" in s14 else "sans-serif", color=PAL["ink"])

    ax.set_title("Chordate plug conservation & numbering reconciliation", fontsize=8.0, fontweight="bold", pad=5)
