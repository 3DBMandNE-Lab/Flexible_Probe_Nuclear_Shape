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

def fig4a(): umap(sheet('Fig4a'), 'type', NEURON, 'Fig4a')
def fig4d(): umap(sheet('Fig4d'), 'population', GLIA, 'Fig4d', s=.15)

def fig4b():
    d = sheet('Fig4b'); f, a = new(2.2, 2.1); xx = np.array([.05, 12])
    a.fill_between(xx, xx / 2, xx * 2, color='#eef0f3', lw=0); a.plot(xx, xx, color='#bdbdbd', lw=.6)
    a.scatter(d.unoperated_pct_of_neurons, d.operated_pct_of_neurons, s=9, c=[NEURON.get(x, '#999') for x in d.type], lw=0)
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(*xx); a.set_ylim(*xx); a.set_xlabel('Unoperated (% of neurons)'); a.set_ylabel('Operated (% of neurons)'); save(f, 'Fig4b')

def fig4c():
    d = sheet('Fig4c'); f, a = new(3.2, 2.0); an = d.drop_duplicates('animal').sort_values('order'); off = an.condition.map({'Control': 0, 'Stab': 1, 'Implant': 2}).values
    x = dict(zip(an.animal, np.arange(len(an)) + off * .9))
    for cls, base in [('excitatory', 0), ('inhibitory', 51.5)]:
        g = d[d['class'] == cls]; bot = {k: base for k in x}
        for t in g.type.unique():
            r = g[g.type == t].set_index('animal').pct_of_class / 2
            a.bar([x[k] for k in r.index], r.values, bottom=[bot[k] for k in r.index], width=.86, color=NEURON[t], lw=0, label=t)
            for k, v in r.items(): bot[k] += v
    a.set_xticks([np.mean([x[k] for k in an[an.condition == c].animal]) for c in ['Control', 'Stab', 'Implant']]); a.set_xticklabels(['unoperated', 'stab', 'implant'])
    a.set_yticks([25, 76.5]); a.set_yticklabels(['excitatory', 'interneurons']); a.set_ylim(0, 101.5); a.legend(ncol=1, fontsize=4.5, bbox_to_anchor=(1, 1), loc='upper left'); save(f, 'Fig4c')

def minis(d, flag, color, labels, name, s_bg=.1, s_fg=.6):
    f, ax = plt.subplots(2, 2, figsize=(2.6, 2.6))
    for a, an in zip(ax.ravel(), SORTED):
        g = d[d.animal == an]; render_highlight(a, g[['umap1', 'umap2']].values, flag(g).values, color, extent_of(d[['umap1', 'umap2']].values), res=150)
        a.set_title(f'{SLAB[an]}: {labels[an]}', fontsize=6)
    save(f, name)

def fig4e():
    d = sheet('Fig4d'); d = d[d.population.isin(['OPC', 'Newly formed', 'Mature'])]; nf = sheet('Fig4e').set_index('animal').newly_formed_pct_of_lineage
    minis(d, lambda g: g.population == 'Newly formed', '#00a888', {a: f'{nf[a]:.1f}%' for a in SORTED}, 'Fig4e')

def fig4g():
    d = sheet('Fig4g'); s = d.groupby('animal')[['Cd74_counts', 'core_identity_counts']].sum(); cd = 100 * s.Cd74_counts / s.core_identity_counts
    minis(d, lambda g: g.Cd74_counts > 0, '#c0390d', {a: f'{cd[a]:.1f} Cd74/100 core' for a in SORTED}, 'Fig4g', s_bg=.6, s_fg=2)

def ribbon(name, color, ylabel):
    d = sheet(name); f, a = new(); wk = [1, 2, 4, 18]; xs = np.arange(4)
    cr = d[d.arm == 'Craniotomy'].groupby('weeks').relative_to_same_week_craniotomy_mean.agg(['min', 'max']).loc[wk]
    im = d[d.arm == 'Implant'].groupby('weeks').relative_to_same_week_craniotomy_mean.agg(['mean', 'min', 'max']).loc[wk]
    a.fill_between(xs, cr['min'], cr['max'], color='#e3e6ea', lw=0, label='craniotomy range'); a.fill_between(xs, im['min'], im['max'], color=color, alpha=.18, lw=0)
    a.plot(xs, im['mean'], color=color, lw=1.3, marker='o', ms=3.5, label='implant mean')
    for i, w in enumerate(wk):
        v = d[(d.arm == 'Implant') & (d.weeks == w)].relative_to_same_week_craniotomy_mean.values; a.scatter(i + np.linspace(-.08, .08, len(v)), v, s=5, color=color, lw=0, alpha=.8)
    zero(a); a.set_xticks(xs); a.set_xticklabels(['1 wk', '2 wk', '4 wk', '18 wk']); a.set_ylabel(ylabel); a.legend(); save(f, name)

def fig4i():
    d = sheet('Fig4i').copy(); d['o'] = d.condition.map({'Control': 0, 'Stab': 1, 'Implant': 2}); d = d.sort_values(['o', 'pct_set_aside'])
    f, a = new(2.6, 1.9); x = np.arange(len(d)) + d.o.values * .9
    a.bar(x, d.pct_set_aside, width=.86, color=[COND[c] for c in d.condition], lw=0); a.bar(x, 100 - d.pct_set_aside, bottom=d.pct_set_aside, width=.86, color='#eceef1', lw=0)
    for c in ['Control', 'Stab', 'Implant']:
        xs = x[d.condition.values == c]; m = d[d.condition == c].pct_set_aside.mean(); a.plot([xs.min() - .45, xs.max() + .45], [m] * 2, color=INK, lw=.8)
    a.set_xticks([x[d.condition.values == c].mean() for c in ['Control', 'Stab', 'Implant']]); a.set_xticklabels(['unoperated', 'stab', 'implant'])
    a.set_ylim(0, 100); a.set_ylabel('Nuclei with glial RNA (%)'); save(f, 'Fig4i')

def main():
    fig4a(); fig4b(); fig4c(); fig4d(); fig4e(); fig4g(); fig4i()
    ribbon('Fig4f', '#00a888', 'Forming oligodendrocyte genes (log2)'); ribbon('Fig4h', '#c0390d', 'Class II genes (log2)')

if __name__ == '__main__': main()
