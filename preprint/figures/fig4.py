"""Figure 4: Static MM-GBSA energetics and 4.5 us explicit-solvent Biowulf AMBER MD."""
from fignimble import Figure
from style import STYLE

fig = Figure(width=177.8, height=132, style=STYLE)
fig.panel("panels/f4_openmm_ddg.py", x=3, y=2, w=84, h=61)
fig.panel("panels/f4_md_traces.py", x=91, y=2, w=84, h=61)
fig.panel("panels/f4_md_bound.py", x=3, y=68, w=84, h=60)
fig.panel("panels/f4_md_subsite.py", x=91, y=68, w=84, h=60)
