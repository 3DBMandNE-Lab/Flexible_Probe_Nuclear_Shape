"""Figure 5: recording model built from the measured tissue."""
import numpy as np
import matplotlib.pyplot as plt
from common import sheet, new, save, zero, TIME, GREY, INK

ORDER = ['stab_1wk', '4h', '5d', '2wk', '8wk', '18wk']; SHORT = ['St', '4h', '5d', '2w', '8w', '18w']
STATE = {'lost': dict(s=4, fc='none', ec='#B5B5B5', lw=.4), 'alive, not detected': dict(s=4, color='#9A9A9A', lw=0),
         'unit lost to flattening': dict(s=14, fc='none', ec='#D4654A', lw=.8), 'detected unit': dict(s=18, color='#5B2A86', ec='white', lw=.3)}

def fig5a():
    d = sheet('Fig5a'); conds = ['healthy', 'stab_1wk', '5d', '2wk', '8wk', '18wk']; f, ax = plt.subplots(2, 3, figsize=(5, 3.4))
    for a, c in zip(ax.ravel(), conds):
        g = d[d.condition == c]; a.set_facecolor('#F6F6F6')
        for st, kw in STATE.items():
            q = g[g.state == st]; a.scatter(q.x_um, q.y_um, label=st, **kw)
        a.scatter([0], [0], marker='s', s=20, color='#222222'); a.set_xlim(-170, 170); a.set_ylim(-170, 170); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
        a.set_title(f'{c}: {(g.state == "detected unit").sum()} units', fontsize=6)
    ax[0, 0].legend(fontsize=4.5, loc='lower left', labelcolor='white'); save(f, 'Fig5a')

def fig5b():
    d = sheet('Fig5b'); f, a = new(); xs = np.arange(6)
    for (q, g), (c, ls) in zip(d.groupby('quantity', sort=False), [(INK, '-'), ('#5B2A86', '-'), ('#9A6FBE', '--'), (GREY, ':')]):
        g = g.set_index('time_point').loc[ORDER]; a.plot(xs, g.pct_of_healthy, color=c, ls=ls, marker='o', ms=3, lw=1, label=q)
    zero(a, 100); a.set_xticks(xs); a.set_xticklabels(SHORT); a.set_ylim(0, 110); a.set_ylabel('% of healthy'); a.legend(fontsize=5); save(f, 'Fig5b')

def fig5c():
    d = sheet('Fig5c'); f, a = new(); xs = np.arange(6); a.axhspan(.9, 1.1, color='#EDEDED', lw=0)
    for (m, g), (c, ls) in zip(d.groupby('mechanism', sort=False), [(INK, '-'), ('#5B2A86', '-'), (GREY, '--'), ('#E2B33C', '-'), ('#D4654A', ':')]):
        g = g.set_index('time_point').loc[ORDER]; a.plot(xs, g.median_amplitude_relative_to_healthy, color=c, ls=ls, marker='o', ms=3, lw=1, label=m)
    a.set_ylim(.5, 1.5); a.set_xticks(xs); a.set_xticklabels(SHORT); a.set_ylabel('Amplitude of detected units (healthy = 1)'); a.legend(fontsize=5); save(f, 'Fig5c')

def fig5d():
    od = [o for o in ORDER if o != '4h']; d = sheet('Fig5d').set_index('time_point').loc[od]; f, a = new()
    for i, (tp, r) in enumerate(d.iterrows()):
        a.plot([i, i], [r.range_low_pct, r.range_high_pct], color=TIME[tp], lw=3, alpha=.35, solid_capstyle='round'); a.scatter([i], [r.units_change_pct], s=16, color=TIME[tp], ec='white', lw=.4, zorder=3)
    zero(a); a.set_xticks(range(len(od))); a.set_xticklabels([s for o, s in zip(ORDER, SHORT) if o != '4h']); a.set_ylim(-28, 15); a.set_ylabel('Change in isolated units (%)'); save(f, 'Fig5d')

def fig5e():
    d = sheet('Fig5e'); f, a = new(); r = d[d.series.str.startswith('recorded')]; m = d[d.series == 'model']
    a.plot(r.weeks, r.units_relative_to_week1, color='#2E9C8F', marker='o', ms=3, lw=1.1, label='recorded')
    a.errorbar(m.weeks, m.units_relative_to_week1, yerr=m.sd, fmt='s', ms=4, color=INK, ecolor='#B5B5B5', elinewidth=.6, label='model')
    zero(a, 1); a.set_xlim(0, 19); a.set_ylim(.8, 1.75); a.set_xlabel('Weeks'); a.set_ylabel('Units (× week 1)'); a.legend(); save(f, 'Fig5e')

def fig5f():
    d = sheet('Fig5f'); f, a = new(); lags = ['1-2 d', '8-21 d', '22-90 d']; rng = np.random.default_rng(1)
    for off, (q, c, mk) in zip([-.17, .17], [('units per electrode', '#5B2A86', 'o'), ('unit amplitude', '#9A9A9A', 'D')]):
        gm = []
        for i, lag in enumerate(lags):
            g = d[(d.quantity == q) & (d.lag == lag)]; v = np.log2(g[g.level == 'implant'].ratio_to_days_3_7)
            a.scatter(i + off + rng.uniform(-.05, .05, len(v)), v, s=5, marker=mk, color=c, alpha=.5, lw=0); gm.append(np.log2(g[g.level == 'geometric mean'].ratio_to_days_3_7.iloc[0]))
        a.plot(np.arange(3) + off, gm, color=c, marker=mk, ms=3.5, lw=1.1, label=q)
    zero(a); a.set_yticks([-2, -1, 0, 1, 2]); a.set_yticklabels(['¼', '½', '1', '2', '4']); a.set_xticks(range(3)); a.set_xticklabels(['1–2', '8–21', '22–90'])
    a.set_xlabel('Days after implantation'); a.set_ylabel('× days 3–7'); a.legend(); save(f, 'Fig5f')

def fig5g():
    d = sheet('Fig5g'); f, a = new(2.1, 2.1); a.plot([.1, .62], [.1, .62], color='#B5B5B5', lw=.6)
    a.scatter(d.healthy_thinned_accuracy, d.lesioned_accuracy, s=5, color='#5B2A86', alpha=.5, lw=0)
    a.set_xlim(.1, .62); a.set_ylim(.1, .62); a.set_xlabel('Healthy, thinned to the same number'); a.set_ylabel('Lesioned'); save(f, 'Fig5g')

def main():
    for fn in (fig5a, fig5b, fig5c, fig5d, fig5e, fig5f, fig5g): fn()

if __name__ == '__main__': main()
