import numpy as np


def two_sigma_band(run_means):
    return 2 * run_means.std(ddof=1) if run_means.size > 1 else None


def boxplot_stats(mutation, run_means):
    mean = run_means.mean()
    band = two_sigma_band(run_means)
    inliers = np.ones(run_means.size, dtype=bool)
    if band is not None:
        inliers = np.abs(run_means - mean) <= band
    q1, median, q3 = np.percentile(run_means, (25, 50, 75))
    return {
        "label": mutation, "mean": mean, "med": median, "q1": q1, "q3": q3,
        "whislo": run_means[inliers].min(), "whishi": run_means[inliers].max(),
        "fliers": run_means[~inliers],
    }
