"""Check the Curupixá quartet against direct calculations and draw the figure."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import expit, logsumexp, roots_hermitenorm

ROOT = Path(__file__).resolve().parents[1]


def gaussian(lam, reml):
    """Profile a dense, eight by eight covariance at each variance ratio."""
    y = np.array([1., 3., 3., 5., 7., 9., 9., 11.])
    Z = np.repeat(np.eye(4), 2, axis=0)
    K = np.kron(np.eye(2), [[2, lam], [lam, 2]])
    X = np.ones(8)
    df = len(y) - reml

    def profile(t):
        C = np.eye(8) + t * Z @ K @ Z.T
        z = np.linalg.solve(C, X)
        info = X @ z
        intercept = z @ y / info
        e = y - intercept
        a = np.linalg.solve(C, e)
        residual = e @ a / df
        fitted = intercept + t * Z @ K @ Z.T @ a
        logdet = np.linalg.slogdet(C)[1] + reml * np.log(info)
        ll = -0.5 * (df * (1 + np.log(2*np.pi*residual)) + logdet)
        return t*residual, residual, intercept, fitted[0], ll

    optimum = minimize_scalar(lambda t: -profile(t)[-1], bounds=(0, 20),
                              method="bounded", options={"xatol": 1e-11})
    assert optimum.success and optimum.fun < -profile(0)[-1]
    return profile(optimum.x)


def normal_rule(n):
    z, w = roots_hermitenorm(n)
    return z, w / w.sum()


def concordance(rate, rule):
    """Probability of 11 for sisters at lambda=1, conditional on a fixed root."""
    z, w = rule
    conditional = expit(np.sqrt(rate) * (z[:, None] + z)) @ w
    return w @ conditional**2


def laplace(rate, lam):
    """Both pairs are concordant. The two signs have equal probability."""
    a, b = rate * (2 + lam), rate * (2 - lam)
    if not a:
        return 0.5, -4 * np.log(2.)
    mode = brentq(lambda m: m - a * expit(-m), 0., a)
    p = expit(mode)
    w = p * (1 - p)
    log_pair = (2*np.log(p) - mode**2/a
                - 0.5*(np.log1p(a*w) + np.log1p(b*w)))
    return 1 - p, 2*log_pair


def adaptive(n):
    """Lambda zero, rate four. Integrate a single success, then use symmetry."""
    sd = np.sqrt(8.)
    m = brentq(lambda u: u - sd*expit(-sd*u), 0., sd)
    h = 1 + sd**2 * expit(sd*m) * expit(-sd*m)
    z, w = normal_rule(n)
    u = m + z / np.sqrt(h)
    F = -np.logaddexp(0., -sd*u) - u**2/2
    return 4 * (logsumexp(F + z**2/2, b=w) - 0.5*np.log(h))


def check():
    with (ROOT / 'examples/mixed-quartet.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    assert len(rows) == 22
    for row in rows:
        lam, method = int(row['lambda']), row['method']
        if row['response'] == 'Gaussian':
            expected = gaussian(lam, method == 'REML')
            columns = ['rate', 'residual_variance', 'intercept', 'fitted_A', 'log_criterion']
            values = [float(row[key]) for key in columns]
            np.testing.assert_allclose(values, expected, rtol=1e-6)
        else:
            rate = float(row['rate'])
            fit, ll = laplace(rate, lam)
            if method.startswith('GH'):
                ll = adaptive(int(method[2:]))
            values = [float(row['fitted_A']), float(row['log_criterion'])]
            np.testing.assert_allclose(values, [fit, ll], atol=1e-9, rtol=0)
    print("All 22 Curupixá results agree with the independent calculations.")
    for rate in (1, 4, 8, 16):
        s = concordance(rate, normal_rule(384))
        np.testing.assert_allclose(s, concordance(rate, normal_rule(512)),
                                   atol=1e-12, rtol=0)
        tail = s**2 / (2*s**2 + 4*(0.5-s)**2)
        print(f"rate {rate:2d}   P(0011) {s**2:.8f}   P(0011 | sum=2) {tail:.8f}")


def plot():
    ink, axes, grid = '#162e49', '#506480', '#e4ecf0'
    plt.rcParams.update({'text.color': ink, 'axes.labelcolor': ink,
                         'axes.edgecolor': axes, 'xtick.color': axes,
                         'ytick.color': axes, 'font.size': 12})
    rates = np.linspace(0, 16, 161)
    rule = normal_rule(256)
    fig, panels = plt.subplots(1, 2, figsize=(10.2, 4.25), sharey=True)
    fig.subplots_adjust(left=.10, bottom=.21, right=.98, top=.85, wspace=.12)
    panels[0].set_ylabel('Likelihood of 0011')
    for lam, ax in enumerate(panels):
        exact = [concordance(r, rule)**2 if lam else 1/16 for r in rates]
        approx = [np.exp(laplace(r, lam)[1]) for r in rates]
        ax.set_title(['Independent species  ($λ = 0$)', 'Shared ancestry  ($λ = 1$)'][lam],
                     pad=12, fontsize=13, weight='bold')
        ax.set_axisbelow(True)
        ax.grid(axis='y', color=grid)
        ax.spines[['top', 'right']].set_visible(False)
        ax.set(xlim=(0, 16), ylim=(.040, .112), xticks=range(0, 17, 4),
               yticks=[.04, .06, .08, .10], xlabel='Variance rate, $r$')
        ax.plot(rates, exact, lw=2.7, color='#0a7d7a',
                label='By symmetry' if not lam else 'Numerical integral')
        ax.plot(rates, approx, lw=2.7, ls='--', color='#cc5624', label='Laplace')
        ax.legend(loc='lower right' if lam else 'upper left', frameon=False)
    fig.savefig(ROOT / 'figures/mixed-quartet.png', dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    check()
    plot()
