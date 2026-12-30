"""Reproduce the examples in the note on the named releases.

Run with python verify.py. The output is JSON. A different numerical backend
can change an outcome. Exit code 1 means that a demonstration did not reproduce.
No external data, process-wide package changes, or network access are needed.
"""

import json
import os
import platform
import warnings

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import cv2
import numpy as np
import scipy
import sklearn
from scipy import signal, stats
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression, TheilSenRegressor
from sklearn.preprocessing import QuantileTransformer


def fit_examples():
    # Two orthogonal, zero-mean columns of equal norm.
    a = np.tile([[-1., 1.], [1., 1.], [-1., -1.], [1., -1.]], (32, 1))
    y = a[:, 1]
    fits = []
    for scale, tol in [(1, 1e-6), (2**19, 1e-6), (2**20, 1e-6), (2**20, 1e-9)]:
        x = a * [scale, 1]
        m = LinearRegression(tol=tol).fit(x, y)
        fits.append(dict(scale=scale, tol=tol, rank=int(m.rank_), r2=float(m.score(x, y))))

    pc = []
    for offset, solver in [(0, "auto"), (32768, "auto"), (32768, "full")]:
        x = (a * [2, 1] + offset).astype(np.float32)
        if not np.array_equal(x - offset, a * [2, 1]):
            raise ValueError("The translated inputs lost precision.")
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            m = PCA(svd_solver=solver).fit(x)
        pc.append(dict(offset=offset, solver=solver, variances=m.explained_variance_.tolist(),
                       warnings=[w.category.__name__ for w in ws]))
    exact = np.array([4., 1.]) * 128 / 127

    # 780 out of 1225 pairs are entirely on the line y = x before rescaling.
    x = np.arange(-25., 25.)
    robust = []
    for scale, tol in [(1., 1e-3), (2.**-20, 1e-3), (2.**-20, 1e-3 * 2.**-20)]:
        target = scale * (x + 100 * (x >= 15))
        m = TheilSenRegressor(tol=tol, n_jobs=1, random_state=7).fit(x[:, None], target)
        robust.append(dict(scale=scale, tol=tol, slope=float(m.coef_[0] / scale),
                           iteration_index=int(m.n_iter_)))

    unique = {}
    for output, span in [("normal", 1.), ("normal", 1e-8), ("uniform", 1e-8)]:
        data = np.linspace(0, span, 101)[:, None]
        qt = QuantileTransformer(n_quantiles=101, output_distribution=output, random_state=0)
        unique[f"{output} {span:g}"] = int(np.unique(qt.fit_transform(data)).size)

    return {
        "dense_regression": dict(rows=fits, reproduced=[r["rank"] for r in fits] == [2, 2, 1, 2]
                                 and np.allclose([r["r2"] for r in fits], [1., 1., 0., 1.])),
        "pca": dict(rows=pc, expected=exact.tolist(),
                    reproduced=np.allclose(pc[0]["variances"], exact, rtol=1e-5)
                    and np.allclose(pc[2]["variances"], exact, rtol=1e-5)
                    and not np.allclose(pc[1]["variances"], exact, rtol=0.1)),
        "robust_slope": dict(rows=robust, reproduced=abs(robust[0]["slope"] - 1.) < .001
                             and abs(robust[1]["slope"] - 1.) > .2
                             and abs(robust[2]["slope"] - 1.) < .001),
        "quantile_transform": dict(distinct=unique, reproduced=list(unique.values()) == [101, 1, 101]),
    }


def scipy_examples():
    x = np.full(3000, 1000.)
    spread = {}
    for mode in ["constant", "mean"]:
        y = signal.resample_poly(x, 3, 2, padtype=mode)
        spread[mode] = float(np.ptp(y[64:-64]))
    # Independent prediction from the DC response of the three filter branches.
    h = 3 * signal.firwin(61, 1 / 3, window=("kaiser", 5.))
    predicted = float(1000 * np.ptp([h[i::3].sum() for i in range(3)]))

    rows = []
    for n in [100, 400]:
        for label, values in [("normal quantiles", stats.norm.ppf((np.arange(n) + .5) / n)),
                              ("two levels", np.repeat([-1., 1.], n // 2))]:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                a = stats.anderson(values, dist="norm", method="interpolate")
            rows.append(dict(n=n, sample=label, statistic=float(a.statistic),
                             p=float(a.pvalue), warnings=[w.category.__name__ for w in caught]))
    return {
        "resampling": dict(spread=spread, predicted=predicted,
                           reproduced=abs(predicted - spread["constant"]) < 1e-9
                           and predicted > .9 and spread["mean"] < 1e-9),
        "interpolation": dict(rows=rows, reproduced=all(not r["warnings"] for r in rows)
                              and np.allclose([r["p"] for r in rows], [.15, .01, .15, .01])
                              and rows[3]["statistic"] > 3 * rows[1]["statistic"]),
    }


def image_examples():
    cv2.setNumThreads(1)
    cv2.ocl.setUseOpenCL(False)
    cv2.setUseOptimized(False)
    x = np.array([[.25, .75], [np.nan, 1.25]], dtype=np.float32)
    def histogram(mask):
        return cv2.calcHist([x], [0], mask, [4], [0., 2.]).ravel().tolist()
    raw_counts = histogram(None)
    valid_counts = histogram(np.isfinite(x).astype(np.uint8))

    texture = np.random.default_rng(1220).integers(-4, 5, (96, 96)).astype(np.float32)
    def evaluate(image):
        template = image[31:47, 43:59].copy()
        score = cv2.matchTemplate(image, template, cv2.TM_CCOEFF_NORMED)
        if not np.isfinite(score).all() or np.ptp(template) == 0:
            raise ValueError("Need a finite map and a nonconstant template.")
        return dict(score=float(score[31, 43]), higher=int(np.sum(score > score[31, 43])))
    shifted = texture + np.float32(8192)
    restored = shifted - np.float32(8192)
    if not np.array_equal(restored, texture):
        raise ValueError("The shift discarded input information.")
    low, high, control = map(evaluate, [texture, shifted, restored])
    return {
        "histogram": dict(raw=raw_counts, finite_mask=valid_counts,
                          reproduced=valid_counts == [1, 1, 1, 0] and sum(raw_counts) == 4),
        "template": dict(original=low, translated=high, restored=control,
                         reproduced=low["score"] > .999 and control == low
                         and high["score"] < .5 and high["higher"] > 0),
    }


if __name__ == "__main__":
    results = {**fit_examples(), **scipy_examples(), **image_examples()}
    environment = dict(python=platform.python_version(), system=platform.system(),
                       machine=platform.machine(), numpy=np.__version__, scipy=scipy.__version__,
                       sklearn=sklearn.__version__, opencv=cv2.__version__)
    print(json.dumps(dict(environment=environment, examples=results), indent=2, allow_nan=False))
    raise SystemExit(0 if all(r["reproduced"] for r in results.values()) else 1)
