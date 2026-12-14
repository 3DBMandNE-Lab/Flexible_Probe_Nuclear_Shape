"""Figure 4: neurons and glia around the probe."""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from prettyumap import render_categories, outline_categories, label_categories, render_highlight, extent_of
from common import sheet, new, save, zero, NEURON, GLIA, COND, GREY, TERRA, PURPLE, INK, INK2

SORTED = ['C81', 'C82', 'I16', 'I12']; SLAB = {'C81': 'unoperated', 'C82': 'unoperated', 'I16': 'implant 1 wk', 'I12': 'implant 4 wk'}

def umap(d, color_col, palette, name, s=None):
    """Density-shaded categories with smooth outlines and halo labels."""
    f, a = new(3, 3); U = d[['umap1', 'umap2']].values; c = d[color_col].astype(str).values; ext = extent_of(U)
    pal = {k: palette.get(k, '#DDDDDD') for k in dict.fromkeys(c)}; keys = [k for k in palette if k in pal]
    render_categories(a, U, c, pal, ext, res=600, floor=.45, gamma=.45)
    outline_categories(a, U, c, {k: palette[k] for k in keys}, ext, res=260, sigma=3.2, level=.3, lw=.5, min_n=60)
    label_categories(a, U, c, keys, ext, fontsize=5.5); save(f, name)

def fig4b(): umap(sheet('Fig4b'), 'type', NEURON, 'Fig4b')
def fig4e(): umap(sheet('Fig4e'), 'population', GLIA, 'Fig4e', s=.15)

def fig4c():
    d = sheet('Fig4c'); f, a = new(2.2, 2.1); xx = np.array([.05, 12])
    a.fill_between(xx, xx / 2, xx * 2, color='#EDEDED', lw=0); a.plot(xx, xx, color='#B5B5B5', lw=.6)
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
    minis(d, lambda g: g.population == 'Newly formed', '#2E9C8F', {a: f'{nf[a]:.1f}%' for a in SORTED}, 'Fig4f')

def fig4h():
    d = sheet('Fig4h'); s = d.groupby('animal')[['Cd74_counts', 'core_identity_counts']].sum(); cd = 100 * s.Cd74_counts / s.core_identity_counts
    minis(d, lambda g: g.Cd74_counts > 0, '#A63A2B', {a: f'{cd[a]:.1f} Cd74/100 core' for a in SORTED}, 'Fig4h', s_bg=.6, s_fg=2)

def ribbon(name, color, ylabel):
    d = sheet(name); f, a = new(); wk = [1, 2, 4, 18]; xs = np.arange(4)
    cr = d[d.arm == 'Craniotomy'].groupby('weeks').relative_to_same_week_craniotomy_mean.agg(['min', 'max']).loc[wk]
    im = d[d.arm == 'Implant'].groupby('weeks').relative_to_same_week_craniotomy_mean.agg(['mean', 'min', 'max']).loc[wk]
    a.fill_between(xs, cr['min'], cr['max'], color='#E4E4E4', lw=0, label='craniotomy range'); a.fill_between(xs, im['min'], im['max'], color=color, alpha=.18, lw=0)
    a.plot(xs, im['mean'], color=color, lw=1.3, marker='o', ms=3.5, label='implant mean')
    for i, w in enumerate(wk):
        v = d[(d.arm == 'Implant') & (d.weeks == w)].relative_to_same_week_craniotomy_mean.values; a.scatter(i + np.linspace(-.08, .08, len(v)), v, s=5, color=color, lw=0, alpha=.8)
    zero(a); a.set_xticks(xs); a.set_xticklabels(['1 wk', '2 wk', '4 wk', '18 wk']); a.set_ylabel(ylabel); a.legend(); save(f, name)

ATLAS = {'L2/3 IT': '#B9D7EA', 'L2/3 IT ENTl': '#A3C6DE', 'L4/5 IT': '#8DB4D2', 'L5 IT': '#4F7FA3', 'L6 IT': '#2F5573', 'L6 IT Car3': '#3F6A8C', 'L5 ET': '#2E9C8F',
         'L5/6 NP': '#9FD3C7', 'L6 CT': '#1F6F66', 'L6b': '#173F52', 'Pvalb': '#D4654A', 'Sst': '#A63A2B', 'Sst Chodl': '#7A2A20', 'Vip/Sncg': '#F2A983', 'Lamp5': '#E2B33C',
         'Astro': '#9A6FBE', 'Oligo': '#D9D9D9', 'OPC': '#CFB8E2', 'Microglia/PVM': '#5B2A86', 'Endo': '#8C6D31', 'SMC-Peri': '#C4A76A', 'VLMC': '#6B5220'}

def fig4a():
    """The reference by subclass."""
    umap(sheet('Fig4a'), 'subclass', ATLAS, 'Fig4a')

def main():
    fig4a(); fig4b(); fig4c(); fig4d(); fig4e(); fig4f(); fig4h()
    ribbon('Fig4g', '#2E9C8F', 'Forming oligodendrocyte genes (log2)'); ribbon('Fig4i', '#A63A2B', 'Class II genes (log2)')

if __name__ == '__main__': main()
