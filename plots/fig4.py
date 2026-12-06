"""Figure 4: neurons and glia around the probe."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from prettyumap import render_categories, outline_categories, label_categories, render_highlight, extent_of
from common import sheet, new, save, zero, NEURON, GLIA, COND, GREY, ORANGE, BLUE, INK, INK2

SORTED = ['C81', 'C82', 'I16', 'I12']; SLAB = {'C81': 'unoperated', 'C82': 'unoperated', 'I16': 'implant 1 wk', 'I12': 'implant 4 wk'}

def umap(d, color_col, palette, name, s=None):
    """Density-shaded categories with smooth outlines and halo labels."""
    f, a = new(3, 3); U = d[['umap1', 'umap2']].values; c = d[color_col].astype(str).values; ext = extent_of(U)
    pal = {k: palette.get(k, '#d9dde3') for k in dict.fromkeys(c)}; keys = [k for k in palette if k in pal]
    render_categories(a, U, c, pal, ext, res=600, floor=.45, gamma=.45)
    outline_categories(a, U, c, {k: palette[k] for k in keys}, ext, res=260, sigma=3.2, level=.3, lw=.5, min_n=60)
    label_categories(a, U, c, keys, ext, fontsize=5.5); save(f, name)

def fig4b(): umap(sheet('Fig4b'), 'type', NEURON, 'Fig4b')
def fig4e(): umap(sheet('Fig4e'), 'population', GLIA, 'Fig4e', s=.15)

def fig4c():
    d = sheet('Fig4c'); f, a = new(2.2, 2.1); xx = np.array([.05, 12])
    a.fill_between(xx, xx / 2, xx * 2, color='#eef0f3', lw=0); a.plot(xx, xx, color='#bdbdbd', lw=.6)
    a.scatter(d.unoperated_pct_of_neurons, d.operated_pct_of_neurons, s=9, c=[NEURON.get(x, '#999') for x in d.type], lw=0)
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(*xx); a.set_ylim(*xx); a.set_xlabel('Unoperated (% of neurons)'); a.set_ylabel('Operated (% of neurons)'); save(f, 'Fig4c')

def fig4d():
    d = sheet('Fig4d'); f, a = new(3.2, 2.0); an = d.drop_duplicates('animal').sort_values('order'); off = an.condition.map({'Control': 0, 'Stab': 1, 'Implant': 2}).values
    x = dict(zip(an.animal, np.arange(len(an)) + off * .9))
    for cls, base in [('excitatory', 0), ('inhibitory', 51.5)]:
        g = d[d['class'] == cls]; bot = {k: base for k in x}
        for t in g.type.unique():
            r = g[g.type == t].set_index('animal').pct_of_class / 2
            a.bar([x[k] for k in r.index], r.values, bottom=[bot[k] for k in r.index], width=.86, color=NEURON[t], lw=0, label=t)
            for k, v in r.items(): bot[k] += v
    a.set_xticks([np.mean([x[k] for k in an[an.condition == c].animal]) for c in ['Control', 'Stab', 'Implant']]); a.set_xticklabels(['unoperated', 'stab', 'implant'])
    a.set_yticks([25, 76.5]); a.set_yticklabels(['excitatory', 'interneurons']); a.set_ylim(0, 101.5); a.legend(ncol=1, fontsize=4.5, bbox_to_anchor=(1, 1), loc='upper left'); save(f, 'Fig4d')

def minis(d, flag, color, labels, name, s_bg=.1, s_fg=.6):
    f, ax = plt.subplots(2, 2, figsize=(2.6, 2.6))
    for a, an in zip(ax.ravel(), SORTED):
        g = d[d.animal == an]; render_highlight(a, g[['umap1', 'umap2']].values, flag(g).values, color, extent_of(d[['umap1', 'umap2']].values), res=150)
        a.set_title(f'{SLAB[an]}: {labels[an]}', fontsize=6)
    save(f, name)

def fig4f():
    d = sheet('Fig4e'); d = d[d.population.isin(['OPC', 'Newly formed', 'Mature'])]; nf = sheet('Fig4f').set_index('animal').newly_formed_pct_of_lineage
    minis(d, lambda g: g.population == 'Newly formed', '#00a888', {a: f'{nf[a]:.1f}%' for a in SORTED}, 'Fig4f')

def fig4h():
    d = sheet('Fig4h'); s = d.groupby('animal')[['Cd74_counts', 'core_identity_counts']].sum(); cd = 100 * s.Cd74_counts / s.core_identity_counts
    minis(d, lambda g: g.Cd74_counts > 0, '#c0390d', {a: f'{cd[a]:.1f} Cd74/100 core' for a in SORTED}, 'Fig4h', s_bg=.6, s_fg=2)

def ribbon(name, color, ylabel):
    d = sheet(name); f, a = new(); wk = [1, 2, 4, 18]; xs = np.arange(4)
    cr = d[d.arm == 'Craniotomy'].groupby('weeks').relative_to_same_week_craniotomy_mean.agg(['min', 'max']).loc[wk]
    im = d[d.arm == 'Implant'].groupby('weeks').relative_to_same_week_craniotomy_mean.agg(['mean', 'min', 'max']).loc[wk]
    a.fill_between(xs, cr['min'], cr['max'], color='#e3e6ea', lw=0, label='craniotomy range'); a.fill_between(xs, im['min'], im['max'], color=color, alpha=.18, lw=0)
    a.plot(xs, im['mean'], color=color, lw=1.3, marker='o', ms=3.5, label='implant mean')
    for i, w in enumerate(wk):
        v = d[(d.arm == 'Implant') & (d.weeks == w)].relative_to_same_week_craniotomy_mean.values; a.scatter(i + np.linspace(-.08, .08, len(v)), v, s=5, color=color, lw=0, alpha=.8)
    zero(a); a.set_xticks(xs); a.set_xticklabels(['1 wk', '2 wk', '4 wk', '18 wk']); a.set_ylabel(ylabel); a.legend(); save(f, name)

ATLAS = {'L2/3 IT': '#9dc8f7', 'L2/3 IT ENTl': '#6fa9e8', 'L4/5 IT': '#519ced', 'L5 IT': '#257de0', 'L6 IT': '#0f4a96', 'L6 IT Car3': '#3c5fa8', 'L5 ET': '#00b894',
         'L5/6 NP': '#8fdcc9', 'L6 CT': '#007a63', 'L6b': '#00483a', 'Pvalb': '#f47230', 'Sst': '#ec4647', 'Sst Chodl': '#b8323a', 'Vip/Sncg': '#ee7fac', 'Lamp5': '#f2a600',
         'Astro': '#8e6bd8', 'Oligo': '#6b7480', 'OPC': '#b39ddb', 'Microglia/PVM': '#c0622d', 'Endo': '#d4a373', 'SMC-Peri': '#a1887f', 'VLMC': '#5d4037'}

def fig4a():
    """The reference by subclass, and subclasses as a share of each class."""
    d = sheet('Fig4a'); umap(d, 'subclass', ATLAS, 'Fig4a'); n = d.subclass.value_counts().reindex([k for k in ATLAS if k in set(d.subclass)])
    ks = list(n.index); f, a = new(3.0, 3.0)
    for c, (lab, sl) in enumerate([('Glutamatergic', ks[:10]), ('GABAergic', ks[10:15]), ('Non-neuronal', ks[15:])]):
        pc = 100 * n[sl] / n[sl].sum(); y0 = 100
        for k in sl:
            a.bar(c, pc[k], bottom=y0 - pc[k], color=ATLAS[k], width=.35, edgecolor='white', lw=.3)
            if pc[k] >= 3.2: a.text(c + .22, y0 - pc[k] / 2, f'{k} {pc[k]:.0f}', fontsize=4.5, va='center')
            y0 -= pc[k]
    a.set_xticks([0, 1, 2]); a.set_xticklabels(['Glutamatergic', 'GABAergic', 'Non-neuronal']); a.set_xlim(-.3, 2.9); a.set_ylabel('Share of the class (%)'); save(f, 'Fig4a_share')

def main():
    fig4a(); fig4b(); fig4c(); fig4d(); fig4e(); fig4f(); fig4h()
    ribbon('Fig4g', '#00a888', 'Forming oligodendrocyte genes (log2)'); ribbon('Fig4i', '#c0390d', 'Class II genes (log2)')

if __name__ == '__main__': main()
