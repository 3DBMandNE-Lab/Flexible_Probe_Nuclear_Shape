"""Figure 6d: four measured courses on a common time axis (panels a–c are illustrations)."""
import matplotlib.pyplot as plt
from common import sheet, save, zero

def fig6d():
    d = sheet('Fig6d'); qs = list(dict.fromkeys(d.quantity)); f, ax = plt.subplots(1, 4, figsize=(8, 1.9))
    for a, q, c in zip(ax, qs, ['#1a1a1a', '#2f7fe0', '#c0390d', '#2a7de1']):
        g = d[d.quantity == q].sort_values('weeks_after_implantation'); a.plot(g.weeks_after_implantation, g.value, color=c, marker='o', ms=3, lw=1.1)
        a.set_xscale('log'); a.set_xlim(.02, 30); a.set_xticks([.024, 1, 4, 18]); a.set_xticklabels(['4h', '1w', '4w', '18w']); a.minorticks_off(); a.set_ylabel(q, fontsize=6)
        if g.value.min() < 0: zero(a)
    save(f, 'Fig6d')

def main(): fig6d()

if __name__ == '__main__': main()
