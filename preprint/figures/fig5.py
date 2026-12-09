"""Figure 5: Pathway co-expression and paralog-differentiated two-tier autoinhibition model."""
from fignimble import Figure
from style import STYLE

fig = Figure(width=177.8, height=154, style=STYLE)
fig.panel("panels/f4_gtex_matrix.py", x=3.5, y=2, w=171, h=94)
fig.panel("panels/f5_model.py", x=3, y=99, w=172, h=53)
