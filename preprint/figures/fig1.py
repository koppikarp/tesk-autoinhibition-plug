"""Figure 1: Domain architecture, vertebrate conservation, and chordate plug emergence."""
from fignimble import Figure
from style import STYLE

fig = Figure(width=177.8, height=130, style=STYLE)
fig.panel("panels/f1_architecture.py", x=3, y=2, w=86, h=60)
fig.panel("panels/f1_conservation.py", x=93, y=2, w=82, h=60)
fig.panel("panels/f1_prevalence.py", x=3, y=67, w=72, h=59)
fig.panel("panels/f1_alignment.py", x=79, y=67, w=96, h=59)
