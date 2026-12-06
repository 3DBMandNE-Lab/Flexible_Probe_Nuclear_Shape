"""Supplementary Figures 1–5."""
import numpy as np
import matplotlib.pyplot as plt
from common import sheet, new, save, zero, jitter, TIME, COND, MARK, GREY, BLUE, INK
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
    d = sheet('SuppFig2'); f, a = new(); order = ['stab_1wk', '5d', '2wk', '8wk', '18wk']; m, s = d.floor_mean.iloc[0], d.floor_sd.iloc[0]
    a.axhspan(m - 2 * s, m + 2 * s, color='#eceef1', lw=0)
    for i, tp in enumerate(order):
        v = d[d.time_point == tp].NeuN_intensity_near_minus_far_log2.values; a.scatter(jitter(i, len(v), .1), v, s=10, color=TIME[tp], lw=0); a.plot([i - .25, i + .25], [v.mean()] * 2, color=INK, lw=1)
    zero(a); a.set_xticks(range(5)); a.set_xticklabels(['stab', '5d', '2wk', '8wk', '18wk']); a.set_ylabel('NeuN intensity, near − far (log2)'); save(f, 'SuppFig2')

def supp3():
    d = sheet('SuppFig3a'); f, a = new(2.4, 2.2)
    for arm, c, mk, lab in [('Craniotomy', '#9db4d0', 'o', 'craniotomy'), ('Implant', BLUE, 'o', 'implant'), ('Control', GREY, 'D', 'unoperated'), ('Stab', '#f47230', 's', 'stab, 1 wk')]:
        g = d[d.arm == arm]; a.scatter(g.axis1, g.axis2, s=10, color=c, marker=mk, lw=0, label=lab)
    a.set_xticks([]); a.set_yticks([]); a.set_xlabel('Axis 1'); a.set_ylabel('Axis 2'); a.legend(fontsize=5); save(f, 'SuppFig3a')
    d = sheet('SuppFig3b').sort_values('variance_explained'); f, a = new(2.6, 2.0); y = np.arange(len(d))
    a.barh(y, d.shuffled_95th_percentile * 100, height=.6, color='#e6e9ee', lw=0); a.scatter(d.variance_explained * 100, y, s=14, color=[BLUE if p < .05 else GREY for p in d.p_value], zorder=3, lw=0)
    a.set_yticks(y); a.set_yticklabels(d.covariate); a.set_xlim(0, 70); a.set_xlabel('Variance explained (%)'); save(f, 'SuppFig3b')

def supp4():
    d = sheet('SuppFig4a'); f, a = new(2.6, 2.6); U = d[['umap1', 'umap2']].values
    render_categories(a, U, np.where(d.condition == 'Implant', 'Implant', 'Unoperated'), {'Unoperated': GREY, 'Implant': BLUE}, extent_of(U), res=420, floor=.45, gamma=.45); save(f, 'SuppFig4a')
    d = sheet('SuppFig4b'); f, a = new()
    for c, g in d.groupby('condition'): a.scatter(g.glial_transcripts_per_10k, 100 * g.fraction_set_aside, s=14, color=COND[c], marker=MARK[c], lw=0, label=c)
    a.set_ylim(0, 70); a.set_xlabel('Glial transcripts per 10,000'); a.set_ylabel('Nuclei set aside (%)'); a.legend(); save(f, 'SuppFig4b')
    d = sheet('SuppFig4c'); f, a = new(2.8, 2.0); x = 0; xt = []
    for mod in d.module.unique():
        for j, (nu, c) in enumerate([('retained', BLUE), ('excluded', '#e0332b')]):
            r = d[(d.module == mod) & (d.nuclei == nu)].iloc[0]
            a.bar(x + j * .8, 2 * r.random_set_95pct_halfwidth, bottom=-r.random_set_95pct_halfwidth, width=.6, color='#e6e9ee', lw=0)
            a.scatter([x + j * .8 - .13], [r.log2_1wk], s=12, color=c, lw=0); a.scatter([x + j * .8 + .13], [r.log2_4_12wk], s=12, fc='white', ec=c, lw=.8)
        xt.append(x + .4); x += 2.2
    zero(a); a.set_xticks(xt); a.set_xticklabels([m.replace(' ', '\n', 1) for m in d.module.unique()], fontsize=5.5); a.set_ylabel('Operated − unoperated (log2)'); save(f, 'SuppFig4c')

def supp5():
    d = sheet('SuppFig5'); vs = list(dict.fromkeys(d.variant)); f, a = new(3.6, 2.3)
    for i, v in enumerate(vs):
        for j, (tp, c) in enumerate([('8wk', TIME['8wk']), ('18wk', TIME['18wk'])]):
            x = d[(d.variant == v) & (d.time_point == tp)].accuracy_minus_measured_lesion.values; y = i + (j - .5) * .3
            ci = 1.96 * x.std(ddof=1) / np.sqrt(len(x)); a.scatter(x, np.full(len(x), y), s=5, color=c, alpha=.6, lw=0); a.plot([x.mean() - ci, x.mean() + ci], [y, y], color=c, lw=1.2)
            a.scatter([x.mean()], [y], s=14, color=c, lw=0, label=tp if i == 0 else None)
    a.axvline(0, color='#cfcfcf', lw=.6); a.set_yticks(range(len(vs))); a.set_yticklabels(vs, fontsize=5.5); a.invert_yaxis(); a.set_xlabel('Accuracy change vs measured lesion'); a.legend(); save(f, 'SuppFig5')

def main():
    for fn in (supp1, supp2, supp3, supp4, supp5): fn()

if __name__ == '__main__': main()
