"""Shared PNG rendering and palette."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from .styles import COLORS, LABELS, HYDRO_COLORS

def style():
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.18,'axes.axisbelow':True,'figure.dpi':120,'savefig.dpi':300,'figure.facecolor':'white','savefig.facecolor':'white','legend.frameon':False,'pdf.fonttype':42})

def save(fig, path):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    try:
        if fig.get_layout_engine() is None: fig.tight_layout()
        fig.savefig(path, dpi=300, bbox_inches='tight', facecolor='white')
    finally:
        plt.close(fig)
