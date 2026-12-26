"""Exact resample–move calculations for the five-tip example in the book."""
from itertools import combinations, product
from math import prod
from pathlib import Path

import numpy as np

TIPS = "ABCDE"
PAIRS = ["".join(pair) for pair in combinations(TIPS, 2)]
TREES = [(a, b) for a, b in combinations(PAIRS, 2) if set(a).isdisjoint(b)]
# An NNI keeps one cherry and replaces the other.
NEIGHBOURS = [[i for i, t in enumerate(TREES) if len(set(s) & set(t)) == 1]
              for s in TREES]
SITES = "AB DE AB AC CE AB DE BD".split()


def pattern(tree, zeros):
    """Probability of one labelled pattern, summing the three internal states."""
    def prob(x, y):
        return 0.9 if x == y else 0.1

    a, b = tree
    single, = set(TIPS) - set(a + b)
    return sum(0.5 * prob(i, j) * prob(j, k) * prob(j, single not in zeros)
               * prod(prob(i, t not in zeros) for t in a)
               * prod(prob(k, t not in zeros) for t in b)
               for i, j, k in product((0, 1), repeat=3))


def likelihood(sites):
    return np.array([prod(pattern(t, s) for s in sites) for t in TREES])


def transition(target, proxy, method):
    """Sum over each ordered forward pair, selected slot and reverse draw."""
    assert method in ("mh", "delayed", "proxy", "exact", "uncorrected")
    P = np.eye(len(target))
    score = target if method == "exact" else proxy
    for x, neighbours in enumerate(NEIGHBOURS):
        for y in neighbours:
            r = target[y] / target[x]
            s = score[y] / score[x]
            if method == "mh":
                flow = min(1, r) / 4
            elif method == "delayed":
                flow = min(1, s) * min(1, r/s) / 4
            else:
                flow = 0.
                for u, v in product(neighbours, NEIGHBOURS[y]):
                    sf = 1 / (1 + np.sqrt(score[u] / score[y]))
                    sr = 1 / (1 + np.sqrt(score[v] / score[x]))
                    ratio = (s if method == "uncorrected" else r) * sr / sf
                    # Two choices of slot, each with three uniform neighbour draws.
                    flow += 2 * sf * min(1, ratio) / 4**3
            P[x, y] += flow
            P[x, x] -= flow
    assert P.min() >= -1e-13 and np.allclose(P.sum(axis=1), 1)
    # Omitting the correction preserves the proxy distribution instead.
    invariant = proxy if method == "uncorrected" else target
    flux = invariant[:, None] * P / invariant.sum()
    assert np.allclose(flux, flux.T, atol=1e-14, rtol=1e-12)
    return P


def moments(initial, steps, event, particles, sweeps):
    """First and second moments of unnormalised integrals, multinomial sampling."""
    def sampled(B):
        return (1-1/particles)*B + np.diag(B.sum(axis=1))/particles

    mean = initial.copy()
    moment = sampled(np.outer(mean, mean))
    for weights, P in steps:
        A = weights[:, None] * np.linalg.matrix_power(P, sweeps)
        mean = mean @ A
        moment = sampled(A.T @ moment @ A)
    Z = mean.sum()
    h = event - mean @ event / Z
    return np.sqrt(moment.sum()/Z**2 - 1), np.sqrt(h @ moment @ h)/Z


def example(subset, stages=4):
    prior = np.full(len(TREES), 1 / len(TREES))
    likelihoods = likelihood(SITES)
    proxy = likelihood(subset)
    event = np.array(["AB" in t for t in TREES], float)
    # The common likelihood scale cancels in both relative errors.
    increment = (likelihoods / max(likelihoods)) ** (1/stages)
    post = likelihoods / sum(likelihoods)
    print(f"Z {prior @ likelihoods:.12g}, P(AB) {post @ event:.8f}")
    summary = {}
    passed = sum(post[x] * min(1, proxy[y]/proxy[x]) / 4
                 for x, neighbours in enumerate(NEIGHBOURS) for y in neighbours)
    print("Screen", subset, "pass probability", round(passed, 6))
    for name in ("mh", "delayed", "proxy", "exact"):
        kernels = [transition(likelihoods**(k/stages), proxy**(k/stages), name)
                   for k in range(1, stages+1)]
        steps = [(increment, P) for P in kernels]
        errors = np.array([moments(prior, steps, event, 32, m) for m in range(7)])
        change = 1 - post @ kernels[-1].diagonal()
        print(name, "change", round(change, 6), "CV and centred error", errors.round(6).T)
        summary[name] = (change, errors)
    wrong = transition(likelihoods, proxy, "uncorrected")
    print(f"Uncorrected P(AB) from stationarity {post @ wrong @ event:.8f}")
    return summary


def plot(results):
    import matplotlib.pyplot as plt

    ink, ticks, grid = '#162e49', '#506480', '#e4ecf0'
    colours = ['#0a7d7a', '#cc5624']
    plt.rcParams.update({'text.color': ink, 'xtick.color': ticks,
                         'ytick.color': ticks, 'font.size': 12})
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.55))
    fig.subplots_adjust(top=.71, bottom=.14, left=.22, right=.96, wspace=.29)
    labels = ['Single try', 'Delayed acceptance', 'Two tries, proxy', 'Two tries, exact']
    for col, ax in enumerate(axes):
        ax.set_axisbelow(True)
        ax.grid(axis='x', color=grid, linewidth=1.4)
        ax.spines[:].set_visible(False)
        ax.set_yticks(range(4), labels if col == 0 else ['']*4)
        ax.tick_params(length=0, pad=8)
        ax.set_ylim(3.5, -.5)
        if col == 0:
            ax.set_title('Probability of changing tree', weight='bold', pad=14)
            ax.set_xticks([.05, .10, .15, .20])
            ax.set_xlim(.04, .215)
        else:
            ax.set_title('Relative error of evidence', weight='bold', pad=14)
            ax.set_xticks([.33, .35, .37, .39])
            ax.set_xlim(.32, .40)
        for row, name in enumerate(results[0]):
            values = [r[name][0] if col == 0 else r[name][1][1, 0] for r in results]
            if name in ('mh', 'exact'):
                ax.plot(values[0], row, 'D', color=ink, ms=8, label='Full data')
            else:
                ax.plot(values, [row-.08, row+.08], color=ticks, lw=1.2)
                for j, (marker, label) in enumerate([('o', 'AB and DE'), ('s', 'AC and CE')]):
                    ax.plot(values[j], row-.08+.16*j, marker, color=colours[j], ms=9,
                            label='Proxy from ' + label)
    handles, names = axes[0].get_legend_handles_labels()
    fig.legend(handles[:3], names[:3], loc='upper center', bbox_to_anchor=(.53, .978),
               frameon=False, ncol=3, handletextpad=.4, columnspacing=1.8)
    fig.savefig(Path(__file__).resolve().parents[1] / 'figures' / 'smc-quintet.png',
                dpi=205, facecolor='white')


if __name__ == "__main__":
    plot([example(["AB", "DE"]), example(["AC", "CE"])])
