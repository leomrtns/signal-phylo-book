"""Generate the book's three spectral figures and write the Itauba checks to stdout."""
from itertools import product
from pathlib import Path

import itauba
import matplotlib.pyplot as plt
import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
INK, AXES, GRID = '#162e49', '#506480', '#e4ecf0'
TEAL, RUST = '#0a7d7a', '#cc5624'
plt.rcParams.update({'text.color': INK, 'axes.labelcolor': INK,
                     'axes.edgecolor': AXES, 'xtick.color': AXES,
                     'ytick.color': AXES, 'font.size': 12, 'legend.fontsize': 11,
                     'axes.spines.top': False, 'axes.spines.right': False})


def record(experiment, method, *results):
    values = [v if isinstance(v, str) else f"{v:.10g}" for v in results]
    print(experiment, method, ','.join(values), sep='\t')


def panels(titles, width=10.6):
    fig, axes = plt.subplots(1, 2, figsize=(width, 4.35))
    fig.subplots_adjust(left=.085, bottom=.19, right=.97, top=.86, wspace=.28)
    for ax, title in zip(axes, titles):
        ax.set_title(title, weight='bold', fontsize=13, pad=12)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color=GRID)
    return fig, axes


def save(fig, name):
    fig.savefig(ROOT / 'figures' / (name + '.png'), dpi=175)
    plt.close(fig)


def background():
    y = np.array([1., 2., 5., 8., 5., 2., 1.])
    blank = np.array([1., 2., 3., 4., 3., 2., 1.])
    x = np.arange(y.size)
    options = {'lambda': 1., 'asymmetry': .1}

    def baseline(name, opts):
        r = itauba.run_model(name, y[None, :], estimate=True, options=opts)
        return np.asarray(r['values'])[0]

    fit = baseline('asls', options)
    hull = baseline('rubberband', {})
    D = np.diff(np.eye(y.size), n=2, axis=0)
    assert_allclose(D.T @ D @ fit, np.where(y > fit, .1, .9)*(y-fit))
    assert_allclose(hull, 1.)
    fig, (a, b) = panels(['Measured row and backgrounds', 'After subtraction'])
    a.plot(x, y, 'o-', lw=2, color=INK, label='Observed')
    for curve, name, style, colour in [(blank, 'Blank', '-', TEAL),
                                        (fit, 'AsLS', '--', RUST),
                                        (hull, 'Lower hull', ':', AXES)]:
        a.plot(x, curve, style, lw=2.6, color=colour, label=name)
        b.plot(x, y-curve, style, lw=2.6, color=colour, label=name)
        area = itauba.band_integral(x, (y-curve)[None, :], 0, 6)[0, 0]
        assert_allclose(area, (y-curve) @ np.array([.5, 1, 1, 1, 1, 1, .5]))
        record('height,area', name, y[3]-curve[3], area)
    for ax in (a, b):
        ax.set(xticks=x, xlabel='Position (nm)', ylim=(-.6, 8.5))
    a.set_ylabel('Intensity')
    b.set_ylabel('Signed intensity')
    a.legend(loc='upper right', frameon=False, handlelength=1.6)
    save(fig, 'spectral-background')


def kalman():
    """Condition all three states on readings at the two ends in one step."""
    one = [[1.]]
    model = dict(initial_mean=[0.], initial_covariance=one,
                 transition=one, process_covariance=one,
                 observation=one, measurement_covariance=one)
    fit = itauba.run_model("kalman", [[4.], [0.], [9.]],
                           observed=[[1], [0], [1]], model=model)
    post = itauba.kalman_smooth(fit)
    # Covariance of a unit random walk with initial variance one.
    cov = np.minimum.outer([1, 2, 3], [1, 2, 3])
    cross = cov[:, [0, 2]]
    gain = np.linalg.solve(cross[[0, 2], :] + np.eye(2), cross.T).T
    mean = gain @ [4, 9]
    smoothed = cov - gain @ cross.T
    assert_allclose(np.asarray(post["mean"]).ravel(), mean)
    assert_allclose(np.asarray(post["covariance"]).ravel(), np.diag(smoothed))
    assert_allclose(smoothed[0, -1], 1/7)
    record("visits 1,2,3", "smoothed mean", *mean)
    record("visits 1,2,3", "smoothed variance", *np.diag(smoothed))


def select():
    X = np.array([[3., 1.], [1., 3.], [1., 1.], [7., 7.]])
    corrected = X - np.array([1., 1., 0., 6.])[:, None]
    labels = 'UVLH'
    for stage, rows in [('measured', X), ('corrected', corrected)]:
        pca = itauba.run_model('pca', rows, components=2)
        ratio = np.asarray(pca['variance_ratio'])[0]
        assert_allclose(ratio, [11/12, 1/12] if stage == 'measured' else [1., 0.])
        record(stage, 'PCA variance fractions', *ratio)
        for model, options in [('nfindr', {'starts': 4, 'seed': 0}),
                               ('atgp', {}), ('ppi', {'projections': 1000, 'seed': 0}),
                               ('fippi', {}), ('vca', {'branch': 'low', 'seed': 0}),
                               ('vca', {'branch': 'high', 'seed': 0})]:
            kwargs = {"options": options} if options else {}
            result = itauba.run_model(model, rows, components=2, **kwargs)
            chosen = [labels[i] for i in result['indices']]
            record(stage, model + options.get('branch', ''), *chosen)
            if stage == 'corrected':
                assert set(chosen) == set('UV')
            elif model == 'nfindr':
                assert set(chosen) == set('LH')
            if model == 'vca':
                assert np.isposinf(result['diagnostics']['snr_db'])
            if model == 'ppi':
                assert sum(result['counts']) == 2000
                record(stage, 'PPI counts U,V,L,H', *result['counts'])
    fit = itauba.run_model('pls1', X, y=[1., 0., .5, .5], components=1)
    pred = np.asarray(itauba.pls1_predict(fit, [[5.5, 4.5], [6.5, 4.5]]))[:, 0]
    assert_allclose(pred, [.75, 1.])
    record('new rows', 'PLS1', *pred)
    fig, (a, b) = panels(['Before subtracting the blanks', 'After subtracting the blanks'], 9.4)
    for ax, rows, ids, limit in [(a, X, (2, 3), 8), (b, corrected, (0, 1), 2.5)]:
        ax.set(xlabel='Channel 1', ylabel='Channel 2', aspect='equal',
               xlim=(-.105*limit, limit), ylim=(-.105*limit, limit))
        ax.grid(color=GRID)
        ax.plot(*rows[list(ids)].T, color=TEAL, lw=2.6)
        ax.scatter(*rows.T, s=62, color=INK, zorder=3)
        ax.scatter(*rows[list(ids)].T, s=150, edgecolor=TEAL, lw=2.2,
                   facecolor='none', zorder=4)
    for row, label in zip(X, labels):
        a.annotate(label, row, xytext=(9, -3 if label == 'L' else 4), textcoords='offset points', weight='bold')
    for row in X[:2]:
        a.plot(*np.array([row, [2, 2]]).T, ls='--', color=RUST, lw=1.8)
    a.scatter(2, 2, marker='x', color=RUST, zorder=5, s=65, lw=2)
    for row, label in zip(corrected, ['U', 'V', 'L, H']):
        b.annotate(label, row, xytext=(10, 5), textcoords='offset points', weight='bold')
    save(fig, 'spectral-vertices')


def fits():
    refs = [[1., 0.], [0., 2.]]
    for method, want in [('ucls', [[2, 1], [-.5, .75]]),
                         ('nnls', [[2, 1], [0., .75]]),
                         ('fcls', [[.4, .6], [.1, .9]])]:
        r = itauba.run_model(method, [[2, 2], [-.5, 1.5]], references=refs)
        a = np.asarray(r['a'])
        assert_allclose(a, want)
        record('two coefficient pairs', method, *a.ravel())
    for name, row, settings, optimum in [
        ('huber_mcr', [2, 2, 20], dict(fixed=[[1, 1, 1]], delta=1.), 2.5),
        ('poisson_nmf', [1, 8], dict(fixed=[[1, 2]], background=[2, 0]),
         (3 + np.sqrt(201))/6)]:
        settings['control'] = {'rel_tol': 1e-14}
        r = itauba.run_model(name, [row], components=1, options=settings)
        assert_allclose(r['a'][0, 0], optimum, atol=1e-7)
        record('amplitude', name, r['a'][0, 0])
    rows = np.outer([1., 2., 3.], [1., 3., 1.])
    for name in ('mcr', 'ridge_mcr', 'smooth_mcr'):
        options = dict(initial_s=[[1., 3., 1.]])
        if name != 'mcr':
            options.update(lambda_a=.25, lambda_s=.25,
                           control={'max_iter': 10000, 'rel_tol': 1e-12})
        r = itauba.run_model(name, rows, components=1, options=options)
        a, s = np.asarray(r['a']), np.asarray(r['s'])
        assert np.all(np.diff(np.asarray(r['history'])) < 1e-9)
        record('peak/left, RSS', name, s[0, 1]/s[0, 0], np.sum((rows-a@s)**2))


def quartets():
    """Enumerate all labelled patterns and both hidden states under each tree."""
    refs = []
    for partner in (1, 2):
        probs = np.zeros(4)
        for tips in product((0, 1), repeat=4):
            split = next((i-1 for i in range(1, 4) if tips[i] == tips[0]), 3)
            if sum(tips) != 2:
                split = 3
            for u, v in product((0, 1), repeat=2):
                changes = int(u != v) + sum(t != (u if i in (0, partner) else v)
                                             for i, t in enumerate(tips))
                probs[split] += .5 * .1**changes * .9**(5-changes)
        refs.append(probs)
    assert_allclose(refs, [[.0802, .0162, .0162, .8874],
                           [.0162, .0802, .0162, .8874]])
    for counts in (np.array([321, 161, 81, 4437]), np.array([341, 181, 81, 4397])):
        r = itauba.run_model('fcls', [list(counts / counts.sum())], references=np.array(refs))
        ls = r['a'][0, 0]
        ml = (.0964*counts[0]/(counts[0]+counts[1]) - .0162)/.064
        # The score of the full multinomial must vanish at this interior maximum.
        prob = ml*refs[0] + (1-ml)*refs[1]
        assert_allclose((counts / prob) @ (refs[0]-refs[1]), 0, atol=1e-10)
        assert_allclose(ls, .75)
        record('quartet ' + str(counts[0]), 'FCLS, ML', ls, ml)


def uncertainty():
    def kernel(t):
        return t*np.exp(-t-(1-t)**2/4)

    Z = quad(kernel, 0, np.inf)[0]
    assert_allclose(quad(lambda t: t*kernel(t), 0, np.inf)[0]/Z, 1.401809, atol=1e-6)
    fig, (a, b) = panels(['Allocations to two copies', 'Density of the total amount'])
    for total in [.2, .4, .6, .8, 1, 1.2, 1.4, 1.6, 1.8, 2, 2.2]:
        a.plot([0, total], [total, 0], color=RUST if total == 1 else TEAL,
               lw=2.8 if total == 1 else 1.6)
    a.annotate('$a_1 + a_2 = 1$', xy=(.5, .5), xytext=(1.05, 1.38),
               arrowprops={'arrowstyle': '->', 'color': INK},
               bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': 2})
    a.set(xlabel='First amount, $a_1$', ylabel='Second amount, $a_2$',
          xlim=(0, 2.4), ylim=(0, 2.4), aspect='equal')
    t = np.linspace(0, 4, 401)
    h = np.exp(-t**2/2)
    b.plot(t, np.sqrt(2/np.pi)*h, color=INK, lw=2.5, label='One reference')
    b.plot(t, t*h, color=TEAL, ls='--', lw=2.6, label='Two identical references')
    b.plot(t, kernel(t)/Z, color=RUST, ls='-.', lw=2.5, label='Two with a baseline')
    b.set(xlabel='Total amount, $t$', xlim=(0, 4), ylim=(0, .92))
    b.legend(frameon=False, loc='upper right')
    save(fig, 'mixture-uncertainty')


def draw_checks():
    row = [1., 1., 1.]
    for k, lam in [(1, 0), (2, 0), (2, 1)]:
        opts = dict(chains=4, warmup=500, samples=10000, seed=509,
                    fixed_variance=3, rate_a=1, baseline_lambda=lam,
                    baseline_ridge=1/3)
        fit = itauba.run_model("bayes", [row], components=k,
                               references=[row]*k, options=opts)
        t = np.asarray(fit["a"])[:, :, 0, :].sum(axis=-1)
        V = 2 if lam else 1

        def mass(x):
            return x**(k-1) * np.exp(-x - (1-x)**2/(2*V))

        Z = quad(mass, 0, np.inf)[0]
        exact = quad(mass, 1, np.inf)[0] / Z
        check = itauba.bayes_diagnose((t > 1).astype(float))
        mcse = check["monte_carlo_se"]
        assert abs(check["mean"] - exact) < 5 * mcse
        record(f"Pr(t>1) k={k} lambda={lam}", "exact, simulation, MCSE",
               exact, check["mean"], mcse)

    raw = np.array([[4., 1.], [1., 3.8], [3., 3.]])
    draws = np.stack([raw, raw - 1])
    for rule in ("atgp", "nfindr"):
        out = itauba.extract_ensemble(draws, 2, 3, 2, 2, rule)
        freq = np.asarray(out["selection_frequency"])[0]
        assert_allclose(freq, [1, .5, .5] if rule == "atgp" else [1, 1, 0])
        record("selection frequencies A,B,C", rule, *freq)


if __name__ == '__main__':
    print("experiment", "method", "values", sep="\t")
    background()
    kalman()
    select()
    fits()
    quartets()
    uncertainty()
    draw_checks()
