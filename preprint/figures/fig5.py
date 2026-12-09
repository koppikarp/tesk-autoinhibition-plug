"""Figure 5: Pathway co-expression and paralog-differentiated two-tier autoinhibition model."""
from fignimble import Figure
from style import STYLE

fig = Figure(width=177.8, height=126, style=STYLE)
fig.panel("panels/f4_gtex_matrix.py", x=22, y=2, w=134, h=62)
fig.panel("panels/f5_model.py", x=3, y=69, w=172, h=55)
