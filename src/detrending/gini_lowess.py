import numpy as np
from statsmodels.nonparametric.smoothers_lowess import lowess


def lowess_twopass_detrending(gini, log2max, outlier=0.75, span=0.9, iterations=0):
    """Residual of score (gini) against log2max; reject upper residual outliers.

    The positional interface is retained for external callers. Pipeline callers
    use keywords to prevent swapping the response and the expression covariate.
    """
    y = np.asarray(gini, dtype=float)
    x = np.asarray(log2max, dtype=float)
    if y.ndim != 1 or y.shape != x.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError('LOWESS requires aligned, finite one-dimensional score and log2max arrays')
    if not 0 < span <= 1 or not 0 <= outlier <= 1:
        raise ValueError('LOWESS span must be in (0,1], outlier quantile in [0,1]')
    if y.size == 0:
        return y.copy()
    if y.size < 3 or np.unique(x).size < 2:
        return y - np.median(y)
    f1 = lowess(endog=y, exog=x, frac=span, it=iterations, return_sorted=False)
    if not np.isfinite(f1).all():
        raise ValueError('Nonfinite first-pass LOWESS fit; increase span or check input')
    r1 = y - f1
    positive = r1[r1 > 0]
    threshold = np.quantile(positive, outlier) if positive.size else np.inf
    inlier = r1 < threshold
    if inlier.sum() < 2 or np.unique(x[inlier]).size < 2:
        return r1
    x2, y2 = x[inlier], y[inlier]
    fitted = lowess(endog=y2, exog=x2, frac=span, it=iterations, return_sorted=False)
    if not np.isfinite(fitted).all():
        raise ValueError('Nonfinite second-pass LOWESS fit; increase span or check input')
    residual = np.empty_like(y)
    residual[inlier] = y2 - fitted
    # Collapse tied x values before interpolation/extrapolation (no zero slopes).
    xs, inverse = np.unique(x2, return_inverse=True)
    fs = np.bincount(inverse, weights=fitted) / np.bincount(inverse)
    xo = x[~inlier]
    predicted = np.interp(xo, xs, fs)
    left, right = xo < xs[0], xo > xs[-1]
    predicted[left] = fs[0] + (fs[1]-fs[0]) * (xo[left]-xs[0]) / (xs[1]-xs[0])
    predicted[right] = fs[-1] + (fs[-1]-fs[-2]) * (xo[right]-xs[-1]) / (xs[-1]-xs[-2])
    residual[~inlier] = y[~inlier] - predicted
    return residual
