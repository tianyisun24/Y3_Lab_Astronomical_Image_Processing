"""Plot the calibrated Lockman Hole differential number counts and fit."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = HERE / 'results/simple_analysis'
from photometry_analysis_simple import differential_count_errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit-range", type=float, nargs=2, default=(19.5, 23.0),
                        metavar=("LOW", "HIGH"))
    parser.add_argument("--catalogue", type=Path, default=RESULTS / "classified_sources.ecsv")
    parser.add_argument("--fits", type=Path, default=REPO / "data/mosaic.fits")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    catalogue = Table.read(args.catalogue)
    if catalogue.meta.get("magnitude_zero_point_unit") != "ADU/s":
        raise ValueError("Use the Lockman Hole catalogue calibrated in ADU/s.")

    sample = catalogue[catalogue["remaining_sample"]]
    magnitude = np.asarray(sample["magnitude"], dtype=float)
    area = float(catalogue.meta["area_deg2"])
    header = fits.getheader(args.fits)

    # Differential counts in half-open bins [left edge, right edge).
    width = 0.5
    low = width * np.floor(magnitude.min() / width)
    high = width * (np.floor(magnitude.max() / width) + 1)
    edges = np.arange(low, high + width / 2, width)
    centres = (edges[:-1] + edges[1:]) / 2
    counts = np.histogram(magnitude, bins=edges)[0]
    sigma, _ = differential_count_errors(
        sample["aperture_flux_adu"], sample["flux_error_adu"], header, edges
    )
    positive = counts > 0
    density = np.full(counts.size, np.nan)
    density[positive] = np.log10(counts[positive] / area)
    log_error = sigma[positive] / (np.log(10) * counts[positive])

    # Include only populated bins fully inside the requested window.
    fit_low, fit_high = args.fit_range
    fit = positive & (edges[:-1] >= fit_low) & (edges[1:] <= fit_high)
    if np.count_nonzero(fit) < 3:
        parser.error("The fit range must contain at least three populated bins.")
    slope, intercept = np.polyfit(centres[fit], density[fit], 1)
    fit_x = np.array([fit_low, fit_high])

    fig, ax = plt.subplots(figsize=(7.4, 4.7), layout="constrained")
    ax.axvspan(fit_low, fit_high, color="#e3edf4", alpha=0.7)
    ax.grid(axis="y", alpha=0.3)
    ax.set_axisbelow(True)
    ax.errorbar(
        centres[positive], density[positive], yerr=log_error,
        fmt="o", markersize=4.5, capsize=3, color="#234a76",
        label="Observed counts",
    )
    fit_label = f"Linear fit ({fit_low:g}–{fit_high:g} mag), slope = {slope:.4f}"
    ax.plot(fit_x, intercept + slope * fit_x, color="#af4c36", label=fit_label)
    ax.set(
        title="Lockman Hole galaxy counts",
        xlabel="Apparent Sloan $r$ magnitude (AB)",
        ylabel=r"$\log_{10}$ counts per 0.5 mag bin per deg$^2$",
    )
    ax.legend()
    fit_suffix = f"{fit_low:g}_{fit_high:g}".replace(".", "p")
    output = args.output or args.catalogue.with_name(f"lockman_observed_{fit_suffix}.png")
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=250)
    plt.close(fig)
    print(f"Slope: {slope:.6f} dex/mag, {fit.sum()} fitted bins")
    print(output.resolve())


if __name__ == "__main__":
    main()
