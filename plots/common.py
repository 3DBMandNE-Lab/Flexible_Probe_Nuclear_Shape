"""Shared helpers: read a sheet of SourceData.xlsx, house style, palettes, saving."""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use('Agg'); import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
# The real source data are published with the article: save them as source_data/SourceData.xlsx.
# Until then the code runs on SourceData_toy.xlsx, synthetic values with the same sheets and columns.
SOURCE = ROOT / 'source_data' / 'SourceData.xlsx'
if not SOURCE.exists():
    SOURCE = ROOT / 'source_data' / 'SourceData_toy.xlsx'
OUT = ROOT / 'output'

# House style: thin grey rules instead of axes, an ink line at the null value, muted labels (the style of the paper's figures).
INK, INK2, AXC = '#222222', '#6B6B6B', '#B5B5B5'
PURPLE, TERRA, GREY, CRAN = '#5B2A86', '#D4654A', '#9A9A9A', '#8FC1DE'
TIME = {'stab_1wk': '#D4654A', '4h': '#C9DEE7', '5d': '#94BDCF', '2wk': '#6AA3BB', '8wk': '#3F7C97', '18wk': '#173F52'}
TIME_ORDER = ['4h', '5d', '2wk', '8wk', '18wk']
WEEKS = {0: '#C9DEE7', 1: '#94BDCF', 2: '#6AA3BB', 4: '#3F7C97', 18: '#173F52'}
THICK = {'6 µm': '#C9C9C9', '12 µm': '#9A9A9A', '16 µm': '#6B6B6B', '50 µm': '#222222'}
COND = {'Control': GREY, 'Stab': TERRA, 'Implant': PURPLE}
MARK = {'Control': 'D', 'Stab': 's', 'Implant': 'o'}
NEURON = {'L2/3 IT': '#B9D7EA', 'L4/5 IT': '#8DB4D2', 'L5 IT': '#4F7FA3', 'L6 IT': '#2F5573', 'L5 ET': '#2E9C8F', 'L6 CT': '#1F6F66',
          'L5/6 NP': '#9FD3C7', 'L6b': '#173F52', 'Pvalb': '#D4654A', 'Sst': '#A63A2B', 'Vip/Sncg': '#F2A983', 'Lamp5': '#E2B33C'}
GLIA = {'Mature': '#C4C4C4', 'Newly formed': '#2E9C8F', 'OPC': '#CFB8E2', 'Microglia': '#5B2A86', 'Astrocyte': '#9A6FBE',
        'Mural': '#C4A76A', 'Endothelial': '#8C6D31'}

mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica Neue', 'Helvetica', 'Arial', 'DejaVu Sans'], 'font.size': 7,
    'axes.labelsize': 7, 'xtick.labelsize': 6, 'ytick.labelsize': 6, 'text.color': INK, 'axes.labelcolor': INK2, 'xtick.color': INK2,
    'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.spines.left': False, 'axes.spines.bottom': False,
    'axes.grid': True, 'axes.grid.axis': 'y', 'grid.color': AXC, 'grid.linewidth': .35, 'axes.axisbelow': True,
    'xtick.major.size': 0, 'ytick.major.size': 0, 'pdf.fonttype': 42, 'legend.frameon': False, 'legend.fontsize': 6})

_cache = {}
def sheet(name):
    """One panel's data from SourceData.xlsx."""
    if name not in _cache:
        _cache[name] = pd.read_excel(SOURCE, sheet_name=name)
    return _cache[name]

def new(w=2.4, h=1.9):
    f, a = plt.subplots(figsize=(w, h)); return f, a

def save(f, name):
    OUT.mkdir(exist_ok=True); f.tight_layout()
    f.savefig(OUT / f'{name}.pdf'); f.savefig(OUT / f'{name}.png', dpi=300); plt.close(f)

def zero(a, y=0): a.axhline(y, color=INK, lw=.6, zorder=1)

def jitter(i, n, w=.12): return i + (np.linspace(-w, w, n) if n > 1 else np.zeros(n))

def hexmean(a, x, y, c, extent, vmax, cmap, mincnt=12, gridsize=34):
    return a.hexbin(x, y, C=c, reduce_C_function=np.mean, gridsize=gridsize, extent=extent, mincnt=mincnt,
                    cmap=cmap, vmin=0, vmax=vmax, lw=0, rasterized=True)
