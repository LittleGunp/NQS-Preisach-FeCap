import re
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
AREA = 1e-12


def spice_float(token: str) -> float:
    token = token.strip().lower().replace("d", "e")
    suffix = {
        "f": 1e-15,
        "p": 1e-12,
        "n": 1e-9,
        "u": 1e-6,
        "m": 1e-3,
        "k": 1e3,
        "meg": 1e6,
        "g": 1e9,
        "t": 1e12,
    }
    match = re.fullmatch(r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)(meg|[fpnumkgt]?)", token)
    if not match:
        raise ValueError(token)
    value = float(match.group(1))
    return value * suffix.get(match.group(2), 1.0)


def read_print_table(path: Path):
    rows = []
    in_table = False
    for line in path.read_text(errors="ignore").splitlines():
        stripped = line.strip()
        if stripped.startswith("time") and "voltage" in stripped and "current" in stripped:
            in_table = True
            continue
        if not in_table:
            continue
        parts = stripped.split()
        if len(parts) < 3:
            continue
        try:
            rows.append([spice_float(parts[0]), spice_float(parts[1]), spice_float(parts[2])])
        except ValueError:
            continue
    if not rows:
        raise RuntimeError(f"No transient table found in {path}")
    data = np.asarray(rows, dtype=float)
    return data[:, 0], data[:, 1], data[:, 2]


def cumulative_trapezoid(y, x):
    out = np.zeros_like(y)
    out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))
    return out


def main():
    parser = argparse.ArgumentParser(description="Plot NQS FeCap P-V and pulse response from HSPICE .lis")
    parser.add_argument("--lis", default="nqs_char.lis", help="HSPICE .lis file")
    parser.add_argument("--out-prefix", default="nqs_pv_pulse", help="Output filename prefix")
    args = parser.parse_args()

    lis_path = Path(args.lis)
    if not lis_path.is_absolute():
        lis_path = ROOT / lis_path

    t, v, i_vdrv = read_print_table(lis_path)
    i_fecap = -i_vdrv

    charge_density = cumulative_trapezoid(i_fecap, t) / AREA
    charge_density -= 0.5 * (np.nanmax(charge_density) + np.nanmin(charge_density))

    pv_mask = t >= 250e-9

    plt.rcParams.update(
        {
            "font.family": "DejaVu Serif",
            "axes.linewidth": 1.2,
            "axes.labelsize": 12,
            "axes.titlesize": 14,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
        }
    )

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), dpi=160)

    ax = axes[0]
    ax.plot(v[pv_mask], charge_density[pv_mask], color="#111111", lw=2.0)
    ax.axhline(0, color="#888888", lw=0.7, alpha=0.6)
    ax.axvline(0, color="#888888", lw=0.7, alpha=0.6)
    ax.set_title("NQS Preisach FeCap P-V Loop")
    ax.set_xlabel("Voltage (V)")
    ax.set_ylabel("Relative charge density (C/m$^2$)")
    ax.grid(True, alpha=0.22)

    ax_v = axes[1]
    ax_i = ax_v.twinx()
    ax_v.plot(t * 1e9, v, color="#1f4e79", lw=1.8, label="Vapp")
    ax_i.plot(t * 1e9, i_fecap * 1e6, color="#b3261e", lw=1.6, label="IFeCap")
    ax_v.set_title("Pulse Response")
    ax_v.set_xlabel("Time (ns)")
    ax_v.set_ylabel("Voltage (V)", color="#1f4e79")
    ax_i.set_ylabel("FeCap current ($\\mu$A)", color="#b3261e")
    ax_v.tick_params(axis="y", labelcolor="#1f4e79")
    ax_i.tick_params(axis="y", labelcolor="#b3261e")
    ax_v.grid(True, alpha=0.22)

    lines = ax_v.get_lines() + ax_i.get_lines()
    labels = [line.get_label() for line in lines]
    ax_v.legend(lines, labels, loc="upper right", frameon=False)

    fig.tight_layout()
    out_png = ROOT / f"{args.out_prefix}.png"
    out_pdf = ROOT / f"{args.out_prefix}.pdf"
    fig.savefig(out_png, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")

    print(f"Wrote {out_png}")
    print(f"Wrote {out_pdf}")
    print(f"Q/A range: {charge_density[pv_mask].min():.4g} to {charge_density[pv_mask].max():.4g} C/m^2")
    print(f"I range: {i_fecap.min() * 1e6:.4g} to {i_fecap.max() * 1e6:.4g} uA")


if __name__ == "__main__":
    main()
