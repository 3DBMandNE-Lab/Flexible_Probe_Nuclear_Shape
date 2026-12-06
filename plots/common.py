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

INK, INK2, AXC = '#1a1a1a', '#555555', '#9a9a9a'
BLUE, ORANGE, GREY, CRAN = '#257de0', '#f47230', '#8a8f98', '#9db4d0'
TIME = {'stab_1wk': '#f47230', '4h': '#a9cdf6', '5d': '#6aabf1', '2wk': '#338ced', '8wk': '#1b64be', '18wk': '#0e3d7e'}
TIME_ORDER = ['4h', '5d', '2wk', '8wk', '18wk']
WEEKS = {1: '#6aabf1', 2: '#338ced', 4: '#1b64be', 18: '#0e3d7e', 0: '#a9cdf6'}
THICK = {'6 µm': '#b8bec7', '11 µm': '#878e99', '16 µm': '#4f5661', '50 µm': '#16191d'}
COND = {'Control': GREY, 'Stab': ORANGE, 'Implant': BLUE}
MARK = {'Control': 'D', 'Stab': 's', 'Implant': 'o'}
NEURON = {'L2/3 IT': '#9dc8f7', 'L4/5 IT': '#519ced', 'L5 IT': '#257de0', 'L6 IT': '#0f4a96', 'L5 ET': '#00b894', 'L6 CT': '#007a63',
          'L5/6 NP': '#8fdcc9', 'L6b': '#00483a', 'Pvalb': '#f47230', 'Sst': '#ec4647', 'Vip/Sncg': '#ee7fac', 'Lamp5': '#f2a600'}
GLIA = {'Mature': '#257de0', 'Newly formed': '#00a888', 'OPC': '#6a4ce2', 'Microglia': '#f47230', 'Astrocyte': '#f2a600',
        'Mural': '#ee7fac', 'Endothelial': '#ec4647'}

mpl.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica Neue', 'Helvetica', 'Arial', 'DejaVu Sans'], 'font.size': 7,
    'axes.labelsize': 7, 'xtick.labelsize': 6, 'ytick.labelsize': 6, 'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': INK2,
    'ytick.color': INK2, 'axes.edgecolor': AXC, 'axes.linewidth': .6, 'axes.spines.top': False, 'axes.spines.right': False,
    'pdf.fonttype': 42, 'legend.frameon': False, 'legend.fontsize': 6})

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

def zero(a, y=0): a.axhline(y, color='#cfcfcf', lw=.6, zorder=0)

def jitter(i, n, w=.12): return i + (np.linspace(-w, w, n) if n > 1 else np.zeros(n))

def hexmean(a, x, y, c, extent, vmax, cmap, mincnt=12, gridsize=34):
    return a.hexbin(x, y, C=c, reduce_C_function=np.mean, gridsize=gridsize, extent=extent, mincnt=mincnt,
                    cmap=cmap, vmin=0, vmax=vmax, lw=0, rasterized=True)
