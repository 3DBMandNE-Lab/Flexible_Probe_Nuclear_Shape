"""Figure 2: shape of the surviving neurons."""
import numpy as np
from common import sheet, new, save, zero, jitter, TIME, INK, INK2

IMPL = ['5d', '2wk', '8wk', '18wk']

def fig2b():
    d = sheet('Fig2b'); f, a = new()
    a.plot([-20, 5], [-20, 5], color='#B5B5B5', lw=.7, ls=(0, (2, 2)))
    for tp, g in d.groupby('time_point'): a.scatter(g.long_axis_change_pct, g.short_axis_change_pct, s=10, color=TIME[tp], lw=0, label=tp)
    a.set_xlim(-14, 4); a.set_ylim(-22, 4); a.set_xlabel('Long axis (%)'); a.set_ylabel('Short axis (%)'); a.legend(); save(f, 'Fig2b')

def fig2c():
    d = sheet('Fig2c'); f, a = new(); order = ['stab_1wk'] + IMPL
    for i, tp in enumerate(order):
        v = d[d.time_point == tp].short_axis_change_pct.values
        if len(v): a.scatter(jitter(i, len(v)), v, s=8, color=TIME[tp], lw=0); a.plot([i - .25, i + .25], [v.mean()] * 2, color=INK, lw=1)
    zero(a); a.set_xticks(range(len(order))); a.set_xticklabels([{'stab_1wk': 'stab'}.get(o, o) for o in order]); a.set_ylim(-22, 3); a.set_ylabel('Short axis, 0–300 µm (%)'); save(f, 'Fig2c')

def fig2d():
    d = sheet('Fig2d'); f, a = new(); style = {'stab': (TIME['stab_1wk'], '--'), '6 µm': ('#9A9A9A', '-'), '12–50 µm': ('#222222', '-')}
    for grp, (c, ls) in style.items():
        w = d[d.group == grp].pivot_table(index='animal', columns='distance_um', values='short_axis_change_pct')
        m = w.mean(); se = w.std(ddof=1) / np.sqrt(w.notna().sum())
        a.fill_between(m.index, m - se, m + se, color=c, alpha=.18, lw=0); a.plot(m.index, m, color=c, ls=ls, lw=1.1, label=grp)
    zero(a); a.axvline(300, color='#B5B5B5', lw=.6, ls=':'); a.set_xlim(0, 700); a.set_ylim(-16, 3)
    a.set_xlabel('Distance from the wall (µm)'); a.set_ylabel('Short axis (%)'); a.legend(); save(f, 'Fig2d')

def fig2e():
    d = sheet('Fig2e'); f, a = new(1.8, 1.9)
    for _, r in d.iterrows(): a.plot([0, 1], [r.probe_6um_pct, r.probe_12_50um_pct], color=TIME[r.time_point], lw=.8, marker='o', ms=3)
    zero(a); a.set_xticks([0, 1]); a.set_xticklabels(['6 µm', '12–50 µm']); a.set_xlim(-.35, 1.35); a.set_ylabel('Short axis, 100–300 µm (%)'); save(f, 'Fig2e')

def fig2f():
    d = sheet('Fig2f'); f, a = new(1.8, 1.9); sd = d.chance_sd.iloc[0]; a.axhspan(-2 * sd, 2 * sd, color='#EDEDED', lw=0)
    for _, r in d.iterrows(): a.plot([0, 1], [r.orientation_0_100um, r.orientation_100_300um], color=TIME[r.time_point], lw=.8, marker='o', ms=3)
    zero(a); a.set_xticks([0, 1]); a.set_xticklabels(['0–100 µm', '100–300 µm']); a.set_xlim(-.35, 1.35); a.set_ylim(-.55, .45)
    a.set_ylabel('Orientation (− parallel, + radial)'); save(f, 'Fig2f')

def fig2g():
    d = sheet('Fig2g'); f, a = new()
    for tp in IMPL:
        g = d[d.time_point == tp]; a.plot(g.distance_um, g.short_axis_change_pct, color=TIME[tp], lw=1.1, label=tp)
    zero(a); a.axvline(300, color='#B5B5B5', lw=.6, ls=':'); a.set_xlim(0, 700); a.set_ylim(-20, 3)
    a.set_xlabel('Distance from the wall (µm)'); a.set_ylabel('Short axis, 12–50 µm probes (%)'); a.legend(); save(f, 'Fig2g')

def fig2h():
    d = sheet('Fig2h'); f, a = new(1.8, 1.9); b = d.chance_band_pct.iloc[0]; a.axhspan(-b, b, color='#EDEDED', lw=0)
    for i, tp in enumerate(IMPL):
        v = d[d.time_point == tp].area_change_high_minus_low_GFAP_pct.values; a.scatter(jitter(i, len(v)), v, s=8, color=TIME[tp], lw=0)
    zero(a); a.set_xticks(range(4)); a.set_xticklabels(IMPL); a.set_ylabel('Area, high − low GFAP (%)'); save(f, 'Fig2h')

def fig2i():
    d = sheet('Fig2i'); f, a = new(); a.plot([-25, 5], [-25, 5], color='#B5B5B5', lw=.7, ls=(0, (2, 2)))
    for tp, g in d.groupby('time_point'): a.scatter(g.long_axis_if_rim_lost_pct, g.long_axis_observed_pct, s=10, color=TIME[tp], lw=0, label=tp)
    a.set_xlim(-16, 2); a.set_ylim(-16, 4); a.set_xlabel('Long axis if a NeuN rim were lost (%)'); a.set_ylabel('Long axis, observed (%)'); a.legend(); save(f, 'Fig2i')

def main():
    for fn in (fig2b, fig2c, fig2d, fig2e, fig2f, fig2g, fig2h, fig2i): fn()

if __name__ == '__main__': main()
