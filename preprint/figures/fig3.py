"""Figure 3: gnomAD v4 purifying selection, VEP peaks, and TCGA somatic mutations."""
from fignimble import Figure
from style import STYLE

fig = Figure(width=177.8, height=130, style=STYLE)
fig.panel("panels/f3_gnomad.py", x=3, y=2, w=84, h=60)
fig.panel("panels/f3_revel.py", x=91, y=2, w=84, h=60)
fig.panel("panels/f3_cadd.py", x=3, y=67, w=84, h=59)
fig.panel("panels/f3_tcga_lollipop.py", x=91, y=67, w=84, h=59)
