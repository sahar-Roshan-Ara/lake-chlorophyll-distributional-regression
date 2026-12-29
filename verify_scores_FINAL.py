"""Independently check data selection and held-out score arithmetic.

Run from FINAL_FILES with Python 3 and NumPy/SciPy installed. The fitted means
and standard deviations come from the R run. This script does not refit GAMs.
"""
import csv
import platform
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import scipy
from numpy.polynomial.legendre import leggauss
from scipy.special import ndtr
from scipy.stats import lognorm, skew

HERE = Path(__file__).resolve().parent
SUPPLEMENT = HERE / "supplement"
NODES, WEIGHTS = leggauss(96)
METRICS = ("log_score", "crps", "coverage90", "brier10", "brier50", "skewness")
TOLERANCE = 2e-11


def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def check_source():
    source = HERE.parent / "ORIGINAL_FILES" / "nla2007_trophic_conditionestimate_20091123 (2).csv"
    raw = rows(source)
    assert (len(raw), len(raw[0])) == (1252, 48)
    assert Counter(row["VISIT_NO"] for row in raw) == {"1": 1157, "2": 95}
    pairs = {(row["SITE_ID"], row["VISIT_NO"]) for row in raw}
    assert len(pairs) == len(raw)
    assert all((site, "1") in pairs for site, visit in pairs if visit == "2")
    expected = []
    for row in raw:
        index = "YES" if row["VISIT_NO"] == "1" else "NO"
        assert row["INDXSAMP_CHEM"] == row["INDXSAMP_CHLA"] == index
        if index == "YES" and all(row[name] for name in ("PTL", "NTL", "CHLA")):
            tp, tn, chl = (float(row[name]) for name in ("PTL", "NTL", "CHLA"))
            if min(tp, tn, chl) > 0:
                expected.append((row["SITE_ID"], tp, tn, chl))
    clean = rows(HERE / "lakes_real_FINAL.csv")
    actual = [(row["lake_id"], float(row["tp"]), float(row["tn"]), float(row["chl"])) for row in clean]
    assert len(expected) == 1152 and expected == actual
    return {site: chl for site, _, _, chl in expected}


def numerical_crps(z, sigma):
    # Integrate F(t)^2 left of the observation and [1-F(t)]^2 right
    # of it in standardized coordinates. The cutoff omits negligible Gaussian tails.
    lower = np.minimum(-12, z - 0.5)
    upper = np.maximum(12, z + 0.5)
    left_width = (z - lower) / 2
    right_width = (upper - z) / 2
    left_nodes = ((lower + z) / 2)[:, None] + left_width[:, None] * NODES
    right_nodes = ((z + upper) / 2)[:, None] + right_width[:, None] * NODES
    left = left_width * ((ndtr(left_nodes) ** 2) @ WEIGHTS)
    right = right_width * ((ndtr(-right_nodes) ** 2) @ WEIGHTS)
    return np.mean(sigma * (left + right))


def calculate(group):
    chl = np.array([float(row["chl"]) for row in group])
    mu = np.array([float(row["mu"]) for row in group])
    sigma = np.array([float(row["sd"]) for row in group])
    assert np.all(np.isfinite(mu) & np.isfinite(sigma) & (sigma > 0))
    native = lognorm(s=sigma, scale=np.exp(mu))
    log_chl = np.log(chl)
    np.testing.assert_allclose(log_chl, [float(row["log_chl"]) for row in group], atol=1e-13, rtol=0)
    z = (log_chl - mu) / sigma
    loss = -np.mean(native.logpdf(chl) + log_chl)  # Jacobian from raw to log density
    return (
        loss,
        numerical_crps(z, sigma),
        np.mean((chl >= native.ppf(0.05)) & (chl <= native.ppf(0.95))),
        np.mean((native.sf(10) - (chl > 10)) ** 2),
        np.mean((native.sf(50) - (chl > 50)) ** 2),
        skew(z, bias=True),
    ), (int(np.sum(chl > 10)), int(np.sum(chl > 50)))


def main():
    clean = check_source()
    groups = defaultdict(list)
    for row in rows(SUPPLEMENT / "held_out_predictions_FINAL.csv"):
        groups[int(row["seed"]), row["model"]].append(row)
    stored = {(int(row["seed"]), row["model"]): row for row in rows(SUPPLEMENT / "split_scores_FINAL.csv")}
    diagnostics = {(int(row["seed"]), row["model"]): row
                   for row in rows(SUPPLEMENT / "fit_diagnostics_FINAL.csv")}
    seeds = [1, *range(101, 151)]
    expected = {(seed, model) for seed in seeds for model in ("Model 0", "Model 1", "Model 0 REML")}
    expected.add((1, "Model 1 default k"))
    assert set(groups) == set(stored) == set(diagnostics) == expected
    test_ids = {}
    worst = np.zeros(len(METRICS))
    calculated = {}
    for (seed, model), group in groups.items():
        ids = [row["lake_id"] for row in group]
        assert len(ids) == len(set(ids)) == int(stored[seed, model]["n_test"]) == 346
        assert ids == test_ids.setdefault(seed, ids)
        assert all(float(row["chl"]) == clean[row["lake_id"]] for row in group)
        metrics, events = calculate(group)
        row = stored[seed, model]
        assert events == (int(row["events10"]), int(row["events50"]))
        assert row["valid"] == "TRUE"
        error = np.abs(np.array([float(row[key]) for key in METRICS]) - metrics)
        worst = np.maximum(worst, error)
        assert np.all(error < TOLERANCE), (seed, model, dict(zip(METRICS, error)))
        calculated[seed, model] = metrics

    repeats = rows(SUPPLEMENT / "repeated_split_summary_FINAL.csv")
    for summary in repeats:
        baseline, selection, metric = (summary[key] for key in ("baseline", "sample", "metric"))
        eligible = [seed for seed in seeds[1:] if selection == "finite" or
                    all(diagnostics[seed, m]["converged"] == "TRUE" for m in (baseline, "Model 1"))]
        assert len(eligible) == int(summary["eligible"])
        metric_index = METRICS.index(metric)
        a = np.array([calculated[seed, baseline][metric_index] for seed in eligible])
        b = np.array([calculated[seed, "Model 1"][metric_index] for seed in eligible])
        delta = a - b
        if metric != "coverage90":
            assert int(np.sum(delta > 0)) == int(summary["model1_better"])
        np.testing.assert_allclose(
            [np.mean(a), np.mean(b), np.mean(delta), np.std(delta, ddof=1)],
            [float(summary[key]) for key in ("mean_model0", "mean_model1", "mean_difference", "sd_difference")],
            atol=TOLERANCE, rtol=0,
        )

    report = [
        f"Python {platform.python_version()}, NumPy {np.__version__}, SciPy {scipy.__version__}",
        "Verified source dimensions, index/revisit identifiers and exact cleaned values and row order.",
        f"Verified {len(seeds)} test sets and {len(groups)} model/split score rows "
        f"({sum(map(len, groups.values())):,} predictions) and {len(repeats)} repeat summaries.",
        "Independent arithmetic used the raw-scale lognormal distribution and quadrature for CRPS.",
        "Maximum absolute differences against R, across all model/split rows:",
        *(f"  {key}: {diff:.3g}" for key, diff in zip(METRICS, worst)),
        "This checked calculation from exported forecasts. GAM fitting was rerun in R separately.",
    ]
    content = "\n".join(report) + "\n"
    (SUPPLEMENT / "independent_verification_FINAL.txt").write_text(content, encoding="utf-8")
    print(content, end="")


if __name__ == "__main__":
    main()
