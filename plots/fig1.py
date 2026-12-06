"""Figure 1: NeuN, GFAP and Iba1 around the track; depleted radius; NeuN at the track; cavity."""
import numpy as np
from common import sheet, new, save, zero, jitter, TIME, TIME_ORDER, THICK, INK

def profile(name, ylabel):
    d = sheet(name); f, a = new()
    for tp, g in d.groupby('time_point', sort=False):
        a.plot(g.distance_um / 1000, g.relative_to_far_field, color=TIME[tp], lw=1.1, ls='--' if tp == 'stab_1wk' else '-', label=tp)
    zero(a, 1); a.set_xlim(0, 1); a.set_xlabel('Distance from the track (mm)'); a.set_ylabel(ylabel); a.legend(ncol=2)
    save(f, name)

def fig1e():
    d = sheet('Fig1e'); f, a = new(); pos = {t: i for i, t in enumerate(TIME_ORDER)}
    for k, (th, g) in enumerate(d.groupby('probe_thickness', sort=False)):
        m = g.groupby('time_point').depleted_radius_um.median().reindex(TIME_ORDER).dropna()
        a.plot([pos[t] + (k - 1.5) * .07 for t in m.index], m.values, color=THICK[th], marker='o', ms=3, lw=1.1, label=th)
    a.set_xticks(range(5)); a.set_xticklabels(TIME_ORDER); a.set_ylim(0, 420); a.set_ylabel('Depleted radius (µm)'); a.legend(ncol=2)
    save(f, 'Fig1e')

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
    profile('Fig1b', 'NeuN (far field = 1)'); profile('Fig1c', 'GFAP (far field = 1)'); profile('Fig1d', 'Iba1 (far field = 1)')
    fig1e(); per_animal('Fig1f', 'NeuN at the track (far = 1)', (0, 1.15), ref=1); per_animal('Fig1g', 'Cavity radius (µm)', (0, 110))

if __name__ == '__main__': main()
