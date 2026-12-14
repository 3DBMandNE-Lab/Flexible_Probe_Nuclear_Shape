"""Figure 3: the transcriptional response to penetration and implantation. Also holds the hour-of-death plots of Supplementary Fig. 3c–e (called from supp.py)."""
import numpy as np, pandas as pd, matplotlib as mpl
from scipy.spatial import ConvexHull
from matplotlib.colors import LinearSegmentedColormap
from prettyumap import render_feature
from common import sheet, new, save, zero, jitter, hexmean, WEEKS, COND, MARK, GREY, TERRA, PURPLE, INK, INK2
import matplotlib.pyplot as plt

def fig3a(name='Fig3a'):
    d = sheet(name); f, a = new(3.2, 3.0); d['wk'] = d.weeks.fillna(-1).astype(int); cr = d[d.arm == 'Craniotomy']
    hp = cr[['axis1', 'axis2']].values; hu = ConvexHull(hp); a.fill(hp[hu.vertices, 0], hp[hu.vertices, 1], color='#EDEDED', lw=0, zorder=0)
    g = d[d.arm == 'Control']; a.scatter(g.axis1, g.axis2, s=16, marker='D', color=GREY, lw=0, label='unoperated')
    g = d[d.arm == 'Stab']; a.scatter(g.axis1, g.axis2, s=18, marker='s', color=TERRA, lw=0, label='stab, 1 wk')
    for w in [0, 1, 2, 4, 18]:
        g = cr[cr.wk == w]; a.scatter(g.axis1, g.axis2, s=16, fc='white', ec=WEEKS[w], lw=.9)
        g = d[(d.arm == 'Implant') & (d.wk == w)]; a.scatter(g.axis1, g.axis2, s=18, color=WEEKS[w], lw=0, label=f'implant {w} wk' if w else 'implant 4 h')
    m = d[d.arm == 'Implant'].groupby('wk')[['axis1', 'axis2']].mean().loc[[0, 1, 2, 4, 18]]
    a.plot(m.axis1, m.axis2, color=INK, lw=.8, zorder=1)
    a.set_xticks([]); a.set_yticks([])
    a.set_xlabel(f'Axis 1 ({d.axis1_variance_pct.iloc[0]:.0f}%)'); a.set_ylabel(f'Axis 2 ({d.axis2_variance_pct.iloc[0]:.0f}%)'); a.legend(fontsize=5, loc='upper right')
    save(f, name)

def fig3b():
    d = sheet('Fig3b'); f, a = new(); xs = {1: 0, 2: 1, 4: 2, 18: 3}
    for w in xs:  # grey: range of the craniotomy arrays of the same week
        cr = d[(d.arm == 'craniotomy') & (d.weeks == w)].programme_pct_of_1wk
        a.add_patch(plt.Rectangle((xs[w] - .28, cr.min()), .56, cr.max() - cr.min(), fc='#E4E4E4', ec='none', zorder=0))
    im = d[d.arm == 'implant']
    for w in xs:
        v = im[im.weeks == w].programme_pct_of_1wk.values; a.scatter(jitter(xs[w], len(v)), v, s=9, color=WEEKS[w], lw=0, zorder=3)
    mm = im.groupby('weeks').programme_pct_of_1wk.mean(); a.plot(range(4), mm.loc[list(xs)], color=INK, lw=.9)
    for w in xs: a.text(xs[w], mm[w] + 14, f'{mm[w]:.0f}%', ha='center', fontsize=6, color=INK2)
    zero(a); a.set_xticks(range(4)); a.set_xticklabels(['1 wk', '2 wk', '4 wk', '18 wk']); a.set_xlim(-.4, 3.4); a.set_ylim(-20, 140)
    a.set_ylabel('Programme (% of 1 week)'); save(f, 'Fig3b')

def fig3c():
    d = sheet('Fig3c'); f, a = new(2.2, 2.2)
    for k, r in d.iterrows():
        a.plot([r.log2FC_18wk, r.log2FC_1wk], [k, k], color='#DDDDDD', lw=2, solid_capstyle='round')
        a.scatter([r.log2FC_1wk], [k], s=12, color=WEEKS[1], lw=0, label='1 wk' if k == 0 else None); a.scatter([r.log2FC_18wk], [k], s=12, color=WEEKS[18], lw=0, label='18 wk' if k == 0 else None)
    a.set_yticks(range(len(d))); a.set_yticklabels(d.gene, style='italic'); a.axvline(0, color='#222222', lw=.6); a.set_xlabel('log2 vs same-week craniotomy'); a.legend(); save(f, 'Fig3c')

SEQ = LinearSegmentedColormap.from_list('s', ['#EDEDED', '#C9DEE7', '#6AA3BB', '#3F7C97', '#173F52'])
SEQ2 = LinearSegmentedColormap.from_list('s2', ['#EDEDED', '#CFB8E2', '#9A6FBE', '#5B2A86'])

def fig3d():
    d = sheet('Fig3d'); fo = sheet('Fig3d_fold'); ext = (d.umap1.min() - .5, d.umap1.max() + .5, d.umap2.min() - .5, d.umap2.max() + .5)
    groups = [('Unoperated', 'Control', '0wk'), ('Stab, 1 wk', 'Stab', '1wk'), ('Implant, 1 wk', 'Implant', '1wk'), ('Implant, 4 wk', 'Implant', '4wk'), ('Implant, 8 wk', 'Implant', '8wk')]
    f, ax = plt.subplots(1, 5, figsize=(8, 1.9))
    for a, (lab, c, w) in zip(ax, groups):
        g = d[(d.condition == c) & (d.duration == w)]
        render_feature(a, g[['umap1', 'umap2']].values, g.Gfap_per_10k.values, ext, res=110, sigma=1.4, cmap=SEQ, vmax=.45, weight_density=False, min_cells=.9, U_bg=d[['umap1', 'umap2']].values)
        wk = int(w.rstrip('wk')); fc = 2 ** fo[(fo.condition == c) & (fo.duration == wk)].Gfap_log2_vs_unoperated_mean.mean()
        fold = '' if c == 'Control' else f'\n{fc:.1f}× Gfap'
        a.set_title(lab + fold, fontsize=6.5); a.set_xlim(ext[:2]); a.set_ylim(ext[2:]); a.set_aspect('equal'); a.axis('off')
    save(f, 'Fig3d')

def cosfit(t, y):
    X = np.c_[np.ones(len(t)), np.cos(2 * np.pi * t / 24), np.sin(2 * np.pi * t / 24)]; return np.linalg.lstsq(X, y, rcond=None)[0]
def cosv(b, t): return b[0] + b[1] * np.cos(2 * np.pi * t / 24) + b[2] * np.sin(2 * np.pi * t / 24)

def supp3c():
    d = sheet('SuppFig3c'); f, a = new(); tt = np.linspace(0, 24, 241); win = (tt >= d.hour_of_death.min()) & (tt <= d.hour_of_death.max())
    a.axvspan(d.hour_of_death.min(), d.hour_of_death.max(), color='#EDEDED', lw=0)
    for col, cc, lab in [('day_genes_z', '#D4654A', 'day genes'), ('night_genes_z', '#173F52', 'night genes')]:
        b = cosfit(d.hour_of_death.values, d[col].values); y = cosv(b, tt); a.plot(tt[win], y[win], color=cc, lw=1.1, label=lab); a.plot(tt, y, color=cc, lw=.6, ls=(0, (2, 2)))
        for c_, g in d.groupby('condition'): a.scatter(g.hour_of_death, g[col], s=8, marker=MARK[c_], color=cc, lw=0, alpha=.85)
    a.set_xlim(0, 24); a.set_xticks([0, 6, 12, 18, 24]); a.set_xlabel('Time of day (h)'); a.set_ylabel('Clock genes (z)'); a.set_ylim(-2.2, 2.2); a.legend(); save(f, 'SuppFig3c')

def supp3d():
    d = sheet('SuppFig3d'); f, a = new(); tt = np.linspace(0, 24, 241); win = (tt >= d.hour_of_death.min()) & (tt <= d.hour_of_death.max())
    a.axvspan(d.hour_of_death.min(), d.hour_of_death.max(), color='#EDEDED', lw=0)
    b = cosfit(d.hour_of_death.values, np.log(d.active_excitatory_pct.values)); y = np.exp(cosv(b, tt)); a.plot(tt[win], y[win], color=INK, lw=1.1); a.plot(tt, y, color=INK, lw=.6, ls=(0, (2, 2)))
    for c_, g in d.groupby('condition'): a.scatter(g.hour_of_death, g.active_excitatory_pct, s=12, marker=MARK[c_], color=COND[c_], lw=0, label=c_)
    a.set_yscale('log'); a.set_yticks([.3, 1, 3, 10, 30]); a.set_yticklabels(['0.3', '1', '3', '10', '30']); a.set_ylim(.2, 60); a.minorticks_off()
    a.set_xlim(0, 24); a.set_xticks([0, 6, 12, 18, 24]); a.set_xlabel('Time of day (h)'); a.set_ylabel('Active excitatory neurons (%)'); a.legend(); save(f, 'SuppFig3d')

def supp3e():
    d = sheet('SuppFig3e'); u = sheet('Fig3d'); ext = (u.umap1.min() - .5, u.umap1.max() + .5, u.umap2.min() - .5, u.umap2.max() + .5)
    f, ax = plt.subplots(1, 2, figsize=(3.4, 1.9))
    for a, lab in zip(ax, ['before 11:30', 'after 13:30']):
        g = d[d.killed == lab]
        render_feature(a, g[['umap1', 'umap2']].values, g.active.astype(float).values, ext, res=200, sigma=2.0, cmap=SEQ2, vmax=.3, weight_density=False, min_cells=.25, U_bg=u[['umap1', 'umap2']].values); a.set_title(f'{lab}\n{100 * g.active.mean():.1f}% active', fontsize=6.5)
        a.set_xlim(ext[:2]); a.set_ylim(ext[2:]); a.set_aspect('equal'); a.axis('off')
    save(f, 'SuppFig3e')

def main():
    for fn in (fig3a, fig3b, fig3c, fig3d): fn()

if __name__ == '__main__': main()
