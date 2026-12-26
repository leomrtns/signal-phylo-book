"""Reproduce the quartet mosaic plot from the exact calculation in the book."""

from pathlib import Path

import matplotlib.pyplot as plt

from itertools import product
from math import prod

# Tree indices 0, 1, 2 denote T1, T2, T3.
obs = [0, 0, 0, None, 1, 1, 1]
def weight(t):
    sites = prod(401 if x == i else 81
                 for x, i in zip(obs, t) if x is not None)
    return sites * prod(8 if a == b else 1
                        for a, b in zip(t, t[1:]))

W = {t: weight(t) for t in product(range(3), repeat=7)}
total = sum(W.values())
def mean(h):
    return sum(w*h(t) for t, w in W.items()) / total

changes = [mean(lambda t: t[i] != t[i+1]) for i in range(6)]
print(changes, sum(changes))
print(mean(lambda t: len(set(t)) > 1))

trees = [[mean(lambda t: t[i] == j) for i in range(7)] for j in range(3)]
ink, axis, grid = '#162e49', '#506480', '#e4ecf0'
teal, orange = '#0a7d7a', '#cc5624'
plt.rcParams.update({'font.size': 13, 'text.color': ink,
                     'xtick.color': axis, 'ytick.color': axis})
fig, (top, bottom) = plt.subplots(2, figsize=(9, 5.65),
                                 gridspec_kw={'height_ratios': [1.35, 1]})
fig.subplots_adjust(left=.09, right=.96, top=.855, bottom=.1, hspace=.62)
for ax, title in zip((top, bottom), ('Tree probability at each site',
                                    'Probability of a change between sites')):
    ax.set_title(title, loc='left', fontweight='bold', fontsize=15, pad=12)
    ax.set_axisbelow(True)
    ax.grid(axis='y', color=grid, linewidth=1.3)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=7)
    ax.set_xlim(.6, 7.4)
top.set_ylim(-.025, 1.025)
top.set_yticks([0, .25, .5, .75, 1], ['0', '.25', '.50', '.75', '1'])
top.set_xticks(range(1, 8), ['0011']*3 + ['0000'] + ['0101']*3)
for y, label, style, color in zip(trees, ['AB | CD', 'AC | BD', 'AD | BC'],
                                  ['o-', 's--', '^:'], [teal, orange, ink]):
    top.plot(range(1, 8), y, style, color=color, label=label, ms=8, lw=2.6)
top.legend(loc='lower right', bbox_to_anchor=(1.02, 1.015),
           ncol=3, frameon=False, fontsize=11, columnspacing=1.1)
x = [i + .5 for i in range(1, 7)]
bottom.bar(x, changes, color=teal, width=.55)
bottom.set_xticks(x, [f'{i}–{i+1}' for i in range(1, 7)])
bottom.set_ylim(0, .55)
bottom.set_yticks([0, .25, .5], ['0', '.25', '.50'])
for i, value in zip(x, changes):
    bottom.text(i, value + .015, f'{value:.3f}', ha='center', va='bottom')
fig.savefig(Path(__file__).resolve().parents[1] / 'figures' / 'mosaic.png',
            dpi=205, facecolor='white')
