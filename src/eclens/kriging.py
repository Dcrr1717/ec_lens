"""Kriging (Gaussian process regression) for many outputs, and its two-step transfer.

One Matern 5/2 kernel with one length per input is shared by all the outputs, which are
standardised and keep their own mean and variance. The lengths and the nugget maximise the
likelihood with the variances profiled out, plus a weak normal prior on the log-lengths, by
L-BFGS with the analytic gradient on at most ``n_fit`` points; the predictor uses all of them.
Only the predicted mean is computed.
"""
from __future__ import annotations

import numba as nb
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

PRIOR_MEAN, PRIOR_SD = 0.5, 2.0                       # of the log-lengths, inputs in [0, 1]
LOG_LENGTH = (-3.0, 5.0)
LOG_NUGGET = (np.log(1e-8), 0.0)


@nb.njit(cache=True)
def matern52(A, B, length):
    """(len(A), len(B)) kernel matrix. Row by row: the work arrays stay in the processor cache."""
    n, d = B.shape
    T = (B / length).T.copy()
    S = A / length
    K = np.empty((len(A), n))
    r2 = np.empty(n)
    for i in range(len(A)):
        r2[:] = 0.0
        for k in range(d):
            x = S[i, k]
            for j in range(n):
                r2[j] += (x - T[k, j]) ** 2
        for j in range(n):
            r = np.sqrt(5.0 * r2[j])
            K[i, j] = (1.0 + r + r * r / 3.0) * np.exp(-r)
    return K


def standardise(Y):
    mu, sd = Y.mean(axis=0), Y.std(axis=0)
    return mu, np.where(sd > 1e-9, sd, 1.0)


def objective(p, D2, Z):
    """Negative log posterior of (log-lengths, log-nugget) and its gradient.

    D2 is (n n, d), the squared differences of every pair of points; Z the standardised outputs.
    """
    n, q = Z.shape
    d = D2.shape[1]
    w = np.exp(-2.0 * p[:d])
    nugget = np.exp(p[d])
    r2 = (D2 @ w).reshape(n, n)
    r = np.sqrt(5.0 * r2)
    e = np.exp(-r)
    C = (1.0 + r + r * r / 3.0) * e
    C[np.diag_indices(n)] += nugget
    try:
        cf = cho_factor(C, lower=True)
    except np.linalg.LinAlgError:
        return 1e10, np.zeros(d + 1)
    Ci = cho_solve(cf, np.eye(n))
    a = Ci @ Z
    s2 = np.maximum((Z * a).sum(axis=0) / n, 1e-12)
    f = 0.5 * n * np.log(s2).sum() + q * np.log(np.diag(cf[0])).sum()
    W = 0.5 * (q * Ci - (a / s2) @ a.T)               # df / dC
    dk = (5.0 / 3.0) * (1.0 + r) * e                  # dk/d log-length = dk * D2 * w
    g = np.append(((W * dk).ravel() @ D2) * w, nugget * np.trace(W))
    z = (p[:d] - PRIOR_MEAN) / PRIOR_SD
    g[:d] += z / PRIOR_SD
    return f + 0.5 * (z * z).sum(), g


class Kriging:
    def __init__(self, n_fit=300, maxiter=60):
        self.n_fit, self.maxiter = n_fit, maxiter
        self.p = None                                 # log-lengths and log-nugget

    def tune(self, X, Y, rng):
        """Lengths and nugget from at most ``n_fit`` points, starting from the last ones."""
        i = rng.permutation(len(X))[:self.n_fit]
        X, Y = X[i], Y[i]
        mu, sd = standardise(Y)
        D2 = ((X[:, None] - X[None]) ** 2).reshape(-1, X.shape[1])
        p0 = self.p if self.p is not None else np.append(np.full(X.shape[1], PRIOR_MEAN), np.log(1e-3))
        r = minimize(objective, p0, args=(D2, (Y - mu) / sd), jac=True, method="L-BFGS-B",
                     bounds=[LOG_LENGTH] * X.shape[1] + [LOG_NUGGET], options={"maxiter": self.maxiter})
        self.p = r.x
        return self

    def condition(self, X, Y):
        """Uses these data for the predictions, with the current lengths and nugget."""
        self.X = X
        self.length = np.exp(self.p[:-1])
        self.mu, self.sd = standardise(Y)
        C = matern52(X, X, self.length)
        C[np.diag_indices(len(X))] += np.exp(self.p[-1])
        self.a = cho_solve(cho_factor(C, lower=True), (Y - self.mu) / self.sd)
        return self

    def __call__(self, X):
        return self.mu + self.sd * (matern52(X, self.X, self.length) @ self.a)


class Transferred:
    """source(x) scaled and shifted to the target data, plus a Kriging model of what is left.

    The structure is that of Kennedy and O'Hagan (2000), fitted in two steps: scale and shift of
    each output by least squares, then the correction on the residuals.
    """

    def __init__(self, source: Kriging, **kw):
        self.source = source
        self.delta = Kriging(**kw)

    def _trend(self, X, Y):
        M = self.source(X)
        dm = M - M.mean(axis=0)
        v = (dm * dm).sum(axis=0)
        self.rho = np.where(v > 1e-12, (dm * (Y - Y.mean(axis=0))).sum(axis=0) / np.maximum(v, 1e-12), 0.0)
        self.shift = Y.mean(axis=0) - self.rho * M.mean(axis=0)
        return Y - (self.rho * M + self.shift)

    def tune(self, X, Y, rng):
        self.delta.tune(X, self._trend(X, Y), rng)
        return self

    def condition(self, X, Y):
        self.delta.condition(X, self._trend(X, Y))
        return self

    def __call__(self, X):
        return self.rho * self.source(X) + self.shift + self.delta(X)
