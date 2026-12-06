#!/usr/bin/env python3
"""Plot signed OBS − model differences from the Stage 2 comparison CSV."""

import argparse
import csv
from decimal import Decimal
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv_path", type=Path, nargs="?", default=Path("stage2_obs_minus_model.csv"))
    parser.add_argument("output_path", type=Path, nargs="?", default=Path("LR2_OBS_minus_model.png"))
    args = parser.parse_args()

    with args.csv_path.open(newline="") as source:
        rows = list(csv.DictReader(source))
    if not rows:
        parser.error("comparison CSV contains no observations")

    first_epoch = min(Decimal(row["t3_et_s"]) for row in rows)
    hours = [
        float((Decimal(row["t3_et_s"]) - first_epoch) / 3600)
        for row in rows
    ]
    columns = [
        ("Downlink", "down_obs_minus_model_s"),
        ("Uplink", "up_obs_minus_model_s"),
        ("Момент отправки $t_1$", "t1_obs_minus_model_s"),
    ]

    fig, axes = plt.subplots(3, 1, figsize=(8, 6), sharex=True)
    for axis, (title, column) in zip(axes, columns):
        residuals_ns = [float(row[column]) * 1e9 for row in rows]
        axis.plot(hours, residuals_ns, "k.", markersize=1.5)
        axis.axhline(0, color="0.6", linewidth=0.7)
        axis.set_title(title)
        axis.set_ylabel("OBS − model, нс")

    axes[-1].set_xlabel("Время от первой эпохи, ч")
    fig.tight_layout()
    fig.savefig(args.output_path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
