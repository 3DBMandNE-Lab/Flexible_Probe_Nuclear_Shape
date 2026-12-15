"""Supplementary Figures 1–6."""
import numpy as np
from scipy.stats import t as t_dist
import matplotlib.pyplot as plt
from common import sheet, new, save, zero, jitter, TIME, COND, MARK, GREY, PURPLE, INK
import fig3
from prettyumap import render_categories, extent_of

def supp1():
    d = sheet('SuppFig1'); f, ax = plt.subplots(2, 3, figsize=(7, 4), sharex=True)
    for j, th in enumerate(['6 µm', '16 µm', '50 µm']):
        for i, mk in enumerate(['NeuN', 'GFAP']):
            a = ax[i, j]; g = d[(d.probe_thickness == th) & (d.marker == mk)]
            for tp, h in g.groupby('time_point', sort=False): a.plot(h.distance_um / 1000, h.relative_to_far_field, color=TIME[tp], ls='--' if tp == 'stab_1wk' else '-', lw=1, label=tp)
            zero(a, 1); a.set_title(f'{th}, {mk}', fontsize=7); a.set_xlim(0, 1)
            if i == 1: a.set_xlabel('Distance (mm)')
    ax[0, 0].legend(fontsize=5); save(f, 'SuppFig1')

def supp2():
    d = sheet('SuppFig2a'); f, a = new(); order = ['stab_1wk', '5d', '2wk', '8wk', '18wk']; m, s = d.floor_mean.iloc[0], d.floor_sd.iloc[0]
    a.axhspan(m - 2 * s, m + 2 * s, color='#EDEDED', lw=0)
    for i, tp in enumerate(order):
        v = d[d.time_point == tp].NeuN_intensity_near_minus_far_log2.values; a.scatter(jitter(i, len(v), .1), v, s=10, color=TIME[tp], lw=0); a.plot([i - .25, i + .25], [v.mean()] * 2, color=INK, lw=1)
    zero(a); a.set_xticks(range(5)); a.set_xticklabels(['stab', '5d', '2wk', '8wk', '18wk']); a.set_ylabel('NeuN intensity, near − far (log2)'); save(f, 'SuppFig2a')
    d = sheet('SuppFig2b_c')
    for mk, name in [('GFAP', 'SuppFig2b'), ('Iba1', 'SuppFig2c')]:
        f, a = new(); a.axvspan(123, 308, color='#EDEDED', lw=0)
        for g, c in [('6 µm', '#9A9A9A'), ('12–50 µm', '#222222')]:
            q = d[(d.marker == mk) & (d.probe_group == g)]; m = q.groupby('distance_um').relative_to_far_field.agg(lambda v: np.exp(np.log(v.clip(lower=1e-3)).mean())); a.plot(m.index, m.values, color=c, lw=1.2, label=g)
        zero(a, 1); a.set_yscale('log'); a.set_xlabel('Distance from track (µm)'); a.set_ylabel(f'{mk} (far field = 1)'); a.legend(fontsize=5); save(f, name)
    d = sheet('SuppFig2d'); f, a = new()
    for i, mk in enumerate(['GFAP', 'Iba1']):
        g = d[d.marker == mk]; v = g.log2_thick_over_6um.values; a.scatter(jitter(i, len(v), .15), v, s=10, color=[TIME[t] for t in g.time_point], lw=0); a.plot([i - .25, i + .25], [v.mean()] * 2, color=INK, lw=1)
    zero(a); a.set_xticks([0, 1]); a.set_xticklabels(['GFAP', 'Microglia']); a.set_ylabel('12–50 µm over 6 µm (log2), 123–308 µm'); save(f, 'SuppFig2d')

def supp3():
    d = sheet('SuppFig3a'); f, a = new(2.4, 2.2)
    for arm, c, mk, lab in [('Craniotomy', '#8FC1DE', 'o', 'craniotomy'), ('Implant', PURPLE, 'o', 'implant'), ('Control', GREY, 'D', 'unoperated'), ('Stab', '#D4654A', 's', 'stab, 1 wk')]:
        g = d[d.arm == arm]; a.scatter(g.axis1, g.axis2, s=10, color=c, marker=mk, lw=0, label=lab)
    a.set_xticks([]); a.set_yticks([]); a.set_xlabel('Axis 1'); a.set_ylabel('Axis 2'); a.legend(fontsize=5); save(f, 'SuppFig3a')
    d = sheet('SuppFig3b').sort_values('variance_explained'); f, a = new(2.6, 2.0); y = np.arange(len(d))
    a.barh(y, d.shuffled_95th_percentile * 100, height=.6, color='#EDEDED', lw=0); a.scatter(d.variance_explained * 100, y, s=14, color=[PURPLE if p < .05 else GREY for p in d.p_value], zorder=3, lw=0)
    a.set_yticks(y); a.set_yticklabels(d.covariate); a.set_xlim(0, 70); a.set_xlabel('Variance explained (%)'); save(f, 'SuppFig3b')

def supp5():
    d = sheet('SuppFig5c'); f, a = new(2.6, 2.6); U = d[['umap1', 'umap2']].values
    render_categories(a, U, np.where(d.condition == 'Implant', 'Implant', 'Unoperated'), {'Unoperated': GREY, 'Implant': PURPLE}, extent_of(U), res=420, floor=.45, gamma=.45); save(f, 'SuppFig5c')
    d = sheet('SuppFig5a'); f, a = new()
    for c, g in d.groupby('condition'): a.scatter(g.glial_transcripts_per_10k, 100 * g.fraction_set_aside, s=14, color=COND[c], marker=MARK[c], lw=0, label=c)
    a.set_ylim(0, 70); a.set_xlabel('Glial transcripts per 10,000'); a.set_ylabel('Nuclei set aside (%)'); a.legend(); save(f, 'SuppFig5a')
    d = sheet('SuppFig5b'); f, a = new(2.8, 2.0); x = 0; xt = []
    for mod in d.module.unique():
        for j, (nu, c) in enumerate([('retained', PURPLE), ('excluded', '#D4654A')]):
            r = d[(d.module == mod) & (d.nuclei == nu)].iloc[0]
            a.bar(x + j * .8, 2 * r.random_set_95pct_halfwidth, bottom=-r.random_set_95pct_halfwidth, width=.6, color='#EDEDED', lw=0)
            a.scatter([x + j * .8 - .13], [r.log2_1wk], s=12, color=c, lw=0); a.scatter([x + j * .8 + .13], [r.log2_4_12wk], s=12, fc='white', ec=c, lw=.8)
        xt.append(x + .4); x += 2.2
    zero(a); a.set_xticks(xt); a.set_xticklabels([m.replace(' ', '\n', 1) for m in d.module.unique()], fontsize=5.5); a.set_ylabel('Operated − unoperated (log2)'); save(f, 'SuppFig5b')

def supp6():
    d = sheet('SuppFig6'); vs = list(dict.fromkeys(d.variant)); f, a = new(3.6, 2.3)
    for i, v in enumerate(vs):
        for j, (tp, c) in enumerate([('8wk', TIME['8wk']), ('18wk', TIME['18wk'])]):
            x = d[(d.variant == v) & (d.time_point == tp)].accuracy_minus_measured_lesion.values; y = i + (j - .5) * .3
            ci = t_dist.ppf(0.975, len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x))   # t interval: 8 wiring seeds; a.scatter(x, np.full(len(x), y), s=5, color=c, alpha=.6, lw=0); a.plot([x.mean() - ci, x.mean() + ci], [y, y], color=c, lw=1.2)
            a.scatter([x.mean()], [y], s=14, color=c, lw=0, label=tp if i == 0 else None)
    a.axvline(0, color='#B5B5B5', lw=.6); a.set_yticks(range(len(vs))); a.set_yticklabels(vs, fontsize=5.5); a.invert_yaxis(); a.set_xlabel('Accuracy change vs measured lesion'); a.legend(); save(f, 'SuppFig6')

def supp4():
    d = sheet('Fig4a'); st = sorted(d.study.astype(str).unique()); cols = plt.get_cmap('tab10').colors; f, a = new(3, 3); U = d[['umap1', 'umap2']].values
    render_categories(a, U, d.study.astype(str).values, {s: cols[i % 10] for i, s in enumerate(st)}, extent_of(U), res=600, floor=.45, gamma=.5); a.axis('off'); save(f, 'SuppFig4a')
    b = sheet('SuppFig4b').sort_values('same_subclass_pct'); f, a = new(2.3, 2.3)
    a.scatter(b.same_subclass_pct, range(len(b)), s=14, color=PURPLE, lw=0); a.set_yticks(range(len(b))); a.set_yticklabels(b.library, fontsize=5.5)
    a.axvline(np.average(b.same_subclass_pct, weights=b.nuclei), color=INK, lw=.6, ls='--'); a.set_xlabel('Same subclass from both models (%)'); save(f, 'SuppFig4b')
    c = sheet('SuppFig4c').pivot_table(index='author_type', columns='atlas_subclass', values='nuclei', aggfunc='sum', fill_value=0); c = c.div(c.sum(1), axis=0)
    f, a = new(4.6, 2.8); im = a.imshow(c.values, cmap='Blues', vmin=0, vmax=1, aspect='auto'); a.set_xticks(range(c.shape[1])); a.set_xticklabels(c.columns, rotation=60, ha='right', fontsize=5.5)
    a.set_yticks(range(c.shape[0])); a.set_yticklabels(c.index, fontsize=5.5); a.set_xlabel('Atlas subclass'); a.set_ylabel('Source annotation'); f.colorbar(im, ax=a, fraction=.03).set_label('Share of row'); save(f, 'SuppFig4c')
    d = sheet('SuppFig4d'); ts = list(dict.fromkeys(d.author_type)); f, a = new(2.6, 2.8)
    for k, (m, col) in enumerate(zip(dict.fromkeys(d.model), (PURPLE, '#D4654A'))):
        s = d[d.model == m]; off = (.17, -.17)[k]; y = s.author_type.map({t_: len(ts) - 1 - i for i, t_ in enumerate(ts)})
        a.scatter(s.agreement_pct, y + off, s=4, color=col, alpha=.45, lw=0); g = s.groupby('author_type').apply(lambda x: np.average(x.agreement_pct, weights=x.nuclei)).reindex(ts)
        a.scatter(g.values, np.arange(len(ts))[::-1] + off, s=18, color=col, edgecolor='white', lw=.5, label=m)
    a.set_yticks(range(len(ts))); a.set_yticklabels(ts[::-1], fontsize=5.5); a.set_xlim(0, 103); a.set_xlabel('Agreement with source annotation (%)'); a.legend(fontsize=5, loc='lower left', bbox_to_anchor=(0, 1)); save(f, 'SuppFig4d')

def main():
    for fn in (supp1, supp2, supp3, fig3.supp3c, fig3.supp3d, fig3.supp3e, supp4, supp5, supp6): fn()

if __name__ == '__main__': main()
