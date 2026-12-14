"""Figure 1: NeuN around the track; depleted radius by thickness; GFAP and Iba1; NeuN at the track; cavity."""
import numpy as np
from common import sheet, new, save, zero, jitter, TIME, TIME_ORDER, THICK, INK

def profile(name, ylabel):
    d = sheet(name); f, a = new()
    for tp, g in d.groupby('time_point', sort=False):
        a.plot(g.distance_um / 1000, g.relative_to_far_field, color=TIME[tp], lw=1.1, ls='--' if tp == 'stab_1wk' else '-', label=tp)
    zero(a, 1); a.set_xlim(0, 1); a.set_xlabel('Distance from the track (mm)'); a.set_ylabel(ylabel); a.legend(ncol=2)
    save(f, name)

def fig1c():
    d = sheet('Fig1c'); f, a = new(); ths = list(dict.fromkeys(d.probe_thickness)); grp = {'4h': ['4h'], '5d': ['5d'], '2–18 wk': ['2wk', '8wk', '18wk']}
    for k, th in enumerate(ths):
        for j, (lab, tps) in enumerate(grp.items()):
            v = d[(d.probe_thickness == th) & d.time_point.isin(tps)].depleted_radius_um.dropna().values
            if not len(v): continue
            x = k + (j - 1) * .26; col = TIME[tps[-1]]
            a.scatter(jitter(x, len(v), .07), v, s=7, color=col, lw=0, zorder=3, label=lab if k == 0 else None); a.plot([x - .1, x + .1], [v.mean()] * 2, color=INK, lw=.9, zorder=4)
    a.set_xticks(range(len(ths))); a.set_xticklabels(ths); a.set_ylim(0, 620); a.set_ylabel('Depleted radius (µm)'); a.set_xlabel('Probe thickness'); a.legend(ncol=3)
    save(f, 'Fig1c')

def per_animal(name, ylabel, ylim, ref=None):
    d = sheet(name); f, a = new(); order = TIME_ORDER + ['stab_1wk']; means = []
    for i, tp in enumerate(order):
        v = d[d.time_point == tp].value.values
        a.scatter(jitter(i, len(v)), v, s=8, color=TIME[tp], lw=0, zorder=3); means.append(v.mean())
    a.plot(range(5), means[:5], color=INK, lw=.8); a.plot([4.75, 5.25], [means[5]] * 2, color=TIME['stab_1wk'], lw=1)
    if ref is not None: zero(a, ref)
    a.set_xticks(range(6)); a.set_xticklabels(TIME_ORDER + ['stab']); a.set_ylim(*ylim); a.set_ylabel(ylabel)
    save(f, name)

def main():
    profile('Fig1b', 'NeuN (far field = 1)'); fig1c(); profile('Fig1d', 'GFAP (far field = 1)'); profile('Fig1e', 'Iba1 (far field = 1)'); per_animal('Fig1f', 'NeuN at the track (far = 1)', (0, 1.15), ref=1); per_animal('Fig1g', 'Cavity radius (µm)', (0, 110))

if __name__ == '__main__': main()
