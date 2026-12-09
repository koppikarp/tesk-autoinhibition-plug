"""Figure 2: AlphaFold PAE docking, paralog superposition, ESMFold, and SDR anchors."""
from fignimble import Figure
from style import STYLE

fig = Figure(width=177.8, height=130, style=STYLE)
fig.panel("panels/f2_pae.py", x=3, y=2, w=82, h=60)
fig.panel("panels/f2_paralog_bsa.py", x=89, y=2, w=86, h=60)
fig.panel("panels/f2_esmfold.py", x=3, y=67, w=84, h=59)
fig.panel("panels/f2_sdrs.py", x=91, y=67, w=84, h=59)
