from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt


def load_columns(path: Path) -> tuple[list[float], list[float]]:
    times: list[float] = []
    rates: list[float] = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            times.append(float(row["time"]))
            rates.append(float(row["rate"]))
    return times, rates


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_tsv")
    parser.add_argument("output_png")
    args = parser.parse_args()

    input_path = Path(args.input_tsv)
    output_path = Path(args.output_png)

    times, rates = load_columns(input_path)

    fig, ax = plt.subplots(figsize=(8, 4.8), dpi=160)
    ax.plot(times, rates, color="#0b57d0", linewidth=2.4)
    ax.set_xlabel("time")
    ax.set_ylabel("rate")
    ax.set_title("PXP DQPT Return Rate")
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(output_path)
    print(output_path)


if __name__ == "__main__":
    main()
