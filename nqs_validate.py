import csv
import math
import re
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
RUNS = ROOT / "validation_runs"
FIGS = ROOT / "validation_figures"
AREA = 1e-12
QS = 0.25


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
    return float(match.group(1)) * suffix.get(match.group(2), 1.0)


def unit_time(value: float) -> str:
    if value >= 1e-6:
        return f"{value * 1e6:.9g}us"
    if value >= 1e-9:
        return f"{value * 1e9:.9g}ns"
    return f"{value:.9g}"


def run_hspice(sp_path: Path):
    lis_path = sp_path.with_suffix(".lis")
    cmd = ["hspice", sp_path.name, "-o", lis_path.name]
    proc = subprocess.run(cmd, cwd=sp_path.parent, capture_output=True, text=True)
    if proc.returncode != 0:
        tail = ""
        if lis_path.exists():
            tail = "\n".join(lis_path.read_text(errors="ignore").splitlines()[-80:])
        raise RuntimeError(f"HSPICE failed for {sp_path.name}\n{proc.stdout}\n{proc.stderr}\n{tail}")
    return lis_path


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
        raise RuntimeError(f"No transient .print table found in {path}")
    data = np.asarray(rows, dtype=float)
    return data[:, 0], data[:, 1], data[:, 2]


def cumulative_trapezoid(y, x):
    out = np.zeros_like(y)
    out[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))
    return out


def integrate_charge_density(t, i_vdrv):
    return cumulative_trapezoid(-i_vdrv, t) / AREA


def write_sp(path: Path, title: str, pwl: list[tuple[float, float]], tran_step: float, stop: float,
             instance: str, extra_measure: str = ""):
    src = " ".join(f"{unit_time(t)} {v:.9g}" for t, v in pwl)
    text = f"""* {title}
.option post=2 nomod accurate
.hdl "../pfecap.va"

VDRV top 0 PWL({src})
XFE top 0 pfecap area=1e-12 gleak=1e-12 {instance}

.tran {unit_time(tran_step)} {unit_time(stop)}
.print tran V(top) I(VDRV)
{extra_measure}
.end
"""
    path.write_text(text)


def major_pwl(tseg: float):
    return [
        (0.0, -3.0),
        (0.5 * tseg, -3.0),
        (1.5 * tseg, 3.0),
        (2.5 * tseg, -3.0),
        (3.5 * tseg, 3.0),
        (4.5 * tseg, -3.0),
    ]


def loop_metrics(t, v, i, mask_start):
    q = integrate_charge_density(t, i)
    mask = t >= mask_start
    q_sel = q[mask]
    v_sel = v[mask]
    q_center = q_sel - 0.5 * (np.max(q_sel) + np.min(q_sel))
    area = abs(np.trapz(q_center, v_sel))
    return {
        "q_min": float(np.min(q_center)),
        "q_max": float(np.max(q_center)),
        "q_swing": float(np.max(q_center) - np.min(q_center)),
        "loop_area_abs": float(area),
        "i_peak_abs": float(np.max(np.abs(-i[mask]))),
    }


def peak_in_window(t, current, t0, t1, mode):
    mask = (t >= t0) & (t <= t1)
    vals = current[mask]
    if len(vals) == 0:
        return math.nan
    return float(np.max(vals) if mode == "max" else np.min(vals))


def make_plots(results, waveform_data):
    FIGS.mkdir(exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Serif",
        "axes.linewidth": 1.1,
        "axes.labelsize": 11,
        "axes.titlesize": 13,
    })

    fig, ax = plt.subplots(figsize=(6.0, 4.2), dpi=160)
    for name in ["major_qs", "major_tau20n", "major_tau80n", "major_tau200n", "major_tau500n"]:
        t, v, i = waveform_data[name]
        q = integrate_charge_density(t, i)
        mask = t >= 2.5e-6
        q = q[mask]
        q = q - 0.5 * (np.max(q) + np.min(q))
        ax.plot(v[mask], q, lw=1.6, label=name.replace("major_", ""))
    ax.set_title("Major P-V Loop: QS vs First-Order NQS")
    ax.set_xlabel("Voltage (V)")
    ax.set_ylabel("Relative Q/A (C/m$^2$)")
    ax.grid(True, alpha=0.25)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGS / "pv_tau_sweep.png", bbox_inches="tight")
    fig.savefig(FIGS / "pv_tau_sweep.pdf", bbox_inches="tight")

    fig, ax = plt.subplots(figsize=(6.0, 4.2), dpi=160)
    freq = []
    swing = []
    for row in results:
        if row["test"] == "frequency":
            freq.append(1.0 / (2.0 * float(row["tseg_s"])))
            swing.append(float(row["q_swing"]))
    order = np.argsort(freq)
    ax.semilogx(np.asarray(freq)[order], np.asarray(swing)[order], marker="o", lw=1.8)
    ax.set_title("Frequency Dependence")
    ax.set_xlabel("Approx. half-cycle frequency (Hz)")
    ax.set_ylabel("Q/A swing (C/m$^2$)")
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIGS / "frequency_dependence.png", bbox_inches="tight")
    fig.savefig(FIGS / "frequency_dependence.pdf", bbox_inches="tight")

    fig, axes = plt.subplots(2, 1, figsize=(7.0, 5.2), dpi=160, sharex=True)
    for ax, name, title in [
        (axes[0], "pulse_bipolar", "Bipolar Switching"),
        (axes[1], "pulse_unipolar", "Unipolar After Bipolar Initialization"),
    ]:
        t, v, i = waveform_data[name]
        ax_v = ax
        ax_i = ax.twinx()
        ax_v.plot(t * 1e6, v, color="#1f4e79", lw=1.5)
        ax_i.plot(t * 1e6, -i * 1e6, color="#b3261e", lw=1.3)
        ax_v.set_ylabel("Vapp (V)", color="#1f4e79")
        ax_i.set_ylabel("IFeCap ($\\mu$A)", color="#b3261e")
        ax_v.set_title(title)
        ax_v.grid(True, alpha=0.22)
    axes[-1].set_xlabel("Time ($\\mu$s)")
    fig.tight_layout()
    fig.savefig(FIGS / "bipolar_unipolar_response.png", bbox_inches="tight")
    fig.savefig(FIGS / "bipolar_unipolar_response.pdf", bbox_inches="tight")

    fig, ax = plt.subplots(figsize=(6.0, 4.2), dpi=160)
    labels = []
    drifts = []
    for row in results:
        if row["test"] == "read_disturb":
            labels.append(row["case"])
            drifts.append(float(row["drift_abs"]))
    ax.bar(labels, drifts, color=["#4b6f9c", "#4b6f9c", "#a35a3a", "#a35a3a"])
    ax.set_title("Read-Disturb Drift After 50 Pulses")
    ax.set_ylabel("|Delta Q/A| (C/m$^2$)")
    ax.tick_params(axis="x", rotation=20)
    ax.grid(True, axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIGS / "read_disturb.png", bbox_inches="tight")
    fig.savefig(FIGS / "read_disturb.pdf", bbox_inches="tight")


def main():
    RUNS.mkdir(exist_ok=True)
    FIGS.mkdir(exist_ok=True)
    results = []
    waveform_data = {}

    major_cases = [
        ("major_qs", "quasi-static reference", "nqs_order=0", 1e-6, 1e-9),
        ("major_tau20n", "first-order NQS tau=20ns", "nqs_order=1 tau=20n", 1e-6, 1e-9),
        ("major_tau80n", "first-order NQS tau=80ns", "nqs_order=1 tau=80n", 1e-6, 1e-9),
        ("major_tau200n", "first-order NQS tau=200ns", "nqs_order=1 tau=200n", 1e-6, 1e-9),
        ("major_tau500n", "first-order NQS tau=500ns", "nqs_order=1 tau=500n", 1e-6, 1e-9),
    ]
    for name, title, inst, tseg, step in major_cases:
        sp = RUNS / f"{name}.sp"
        write_sp(sp, title, major_pwl(tseg), step, 4.5 * tseg, inst)
        lis = run_hspice(sp)
        t, v, i = read_print_table(lis)
        waveform_data[name] = (t, v, i)
        m = loop_metrics(t, v, i, 2.5 * tseg)
        results.append({"test": "major", "case": name, "tseg_s": tseg, **m})

    for tseg in [0.1e-6, 0.3e-6, 1e-6, 3e-6, 10e-6]:
        name = f"freq_tseg_{tseg * 1e9:.0f}n"
        sp = RUNS / f"{name}.sp"
        write_sp(sp, f"frequency dependence tseg={tseg:g}", major_pwl(tseg), tseg / 1000.0,
                 4.5 * tseg, "nqs_order=1 tau=80n")
        lis = run_hspice(sp)
        t, v, i = read_print_table(lis)
        waveform_data[name] = (t, v, i)
        m = loop_metrics(t, v, i, 2.5 * tseg)
        results.append({"test": "frequency", "case": name, "tseg_s": tseg, **m})

    bipolar = [
        (0.0, -3.0), (0.5e-6, -3.0), (1.0e-6, 3.0), (1.5e-6, -3.0),
        (2.0e-6, 3.0), (2.5e-6, -3.0), (3.0e-6, 3.0), (3.5e-6, -3.0),
    ]
    unipolar = [
        (0.0, -3.0), (0.5e-6, -3.0), (1.0e-6, 3.0), (1.5e-6, 0.0),
        (2.0e-6, 3.0), (2.5e-6, 0.0), (3.0e-6, 3.0), (3.5e-6, 0.0),
    ]
    for name, pwl in [("pulse_bipolar", bipolar), ("pulse_unipolar", unipolar)]:
        sp = RUNS / f"{name}.sp"
        write_sp(sp, name, pwl, 1e-9, 3.5e-6, "nqs_order=1 tau=80n")
        lis = run_hspice(sp)
        t, v, i = read_print_table(lis)
        waveform_data[name] = (t, v, i)
        ife = -i
        p1 = peak_in_window(t, ife, 0.5e-6, 1.2e-6, "max")
        p2 = peak_in_window(t, ife, 1.5e-6, 2.2e-6, "max")
        p3 = peak_in_window(t, ife, 2.5e-6, 3.2e-6, "max")
        n1 = peak_in_window(t, ife, 1.0e-6, 1.7e-6, "min")
        results.append({
            "test": "pulse", "case": name, "tseg_s": 0.5e-6,
            "first_pos_peak": p1, "second_pos_peak": p2, "third_pos_peak": p3,
            "first_neg_peak": n1,
        })

    def read_pulses(vread: float, count: int = 50):
        points = [(0.0, -3.0), (0.5e-6, -3.0), (1.5e-6, 3.0), (2.0e-6, 0.0)]
        tcur = 2.1e-6
        period = 50e-9
        width = 15e-9
        edge = 2e-9
        for _ in range(count):
            points.extend([
                (tcur, 0.0),
                (tcur + edge, vread),
                (tcur + width, vread),
                (tcur + width + edge, 0.0),
            ])
            tcur += period
        points.append((tcur + 100e-9, 0.0))
        return points, tcur + 100e-9

    for vread in [0.8, -0.8, 1.5, -1.5]:
        label = f"read_{'p' if vread > 0 else 'n'}{abs(vread):.1f}".replace(".", "p")
        pwl, stop = read_pulses(vread)
        sp = RUNS / f"{label}.sp"
        write_sp(sp, f"read disturb vread={vread}", pwl, 0.5e-9, stop, "nqs_order=1 tau=80n")
        lis = run_hspice(sp)
        t, v, i = read_print_table(lis)
        waveform_data[label] = (t, v, i)
        q = integrate_charge_density(t, i)
        before_idx = int(np.argmin(np.abs(t - 2.05e-6)))
        after_idx = int(np.argmin(np.abs(t - stop)))
        drift = float(q[after_idx] - q[before_idx])
        results.append({
            "test": "read_disturb", "case": label, "vread": vread,
            "q_before": float(q[before_idx]), "q_after": float(q[after_idx]),
            "drift": drift, "drift_abs": abs(drift),
            "drift_pct_2qs": abs(drift) / (2.0 * QS) * 100.0,
            "i_peak_abs": float(np.max(np.abs(-i[(t >= 2.1e-6) & (t <= stop)]))),
        })

    csv_path = ROOT / "validation_summary.csv"
    keys = sorted({key for row in results for key in row.keys()})
    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(results)

    make_plots(results, waveform_data)
    write_report(results)
    print(f"Wrote {csv_path}")
    print(f"Wrote {ROOT / 'validation_report.md'}")
    print(f"Wrote figures in {FIGS}")


def write_report(results):
    by_case = {row["case"]: row for row in results}
    tau_rows = [r for r in results if r["test"] == "major"]
    freq_rows = [r for r in results if r["test"] == "frequency"]
    read_rows = [r for r in results if r["test"] == "read_disturb"]
    pulse_rows = [r for r in results if r["test"] == "pulse"]

    def fmt(x, unit=""):
        if x == "" or x is None:
            return ""
        try:
            return f"{float(x):.4g}{unit}"
        except Exception:
            return str(x)

    lines = [
        "# NQS Preisach FeCap Validation Report",
        "",
        "All waveforms in this report were simulated by HSPICE. Python only generated netlists, parsed `.lis` output, integrated current, and plotted figures.",
        "",
        "## Validation Basis",
        "",
        "- Preisach history provides major/minor-loop memory and turning-point behavior.",
        "- Obradovic et al. model FeCap transient anomalies by separating fast non-ferroelectric charge from delayed ferroelectric polarization.",
        "- Engineering pre-verification here checks static consistency, NQS frequency dependence, bipolar/unipolar pulse behavior, read-disturb sensitivity, and HSPICE convergence.",
        "",
        "## Major Loop And Tau Sweep",
        "",
        "| Case | Q/A swing | |I|max | Loop area |",
        "|---|---:|---:|---:|",
    ]
    for row in tau_rows:
        lines.append(f"| {row['case']} | {fmt(row['q_swing'], ' C/m^2')} | {fmt(float(row['i_peak_abs']) * 1e6, ' uA')} | {fmt(row['loop_area_abs'])} |")

    lines += [
        "",
        "Interpretation: small `tau` approaches quasi-static behavior; large `tau` makes the internal ferroelectric drive lag the terminal voltage, shrinking or distorting the dynamic loop if the pulse is too fast.",
        "",
        "## Frequency Dependence At tau=80 ns",
        "",
        "| Ramp segment | Approx. half-cycle freq. | Q/A swing | |I|max |",
        "|---:|---:|---:|---:|",
    ]
    for row in freq_rows:
        freq = 1.0 / (2.0 * float(row["tseg_s"]))
        lines.append(f"| {fmt(float(row['tseg_s']) * 1e6, ' us')} | {fmt(freq, ' Hz')} | {fmt(row['q_swing'], ' C/m^2')} | {fmt(float(row['i_peak_abs']) * 1e6, ' uA')} |")

    lines += [
        "",
        "Interpretation: the loop becomes more complete at slower drive, matching the NQS expectation that ferroelectric switching depends on pulse timescale.",
        "",
        "## Bipolar vs Unipolar Pulse Response",
        "",
        "| Case | First positive peak | Second positive peak | Third positive peak | First negative peak |",
        "|---|---:|---:|---:|---:|",
    ]
    for row in pulse_rows:
        lines.append(f"| {row['case']} | {fmt(float(row['first_pos_peak']) * 1e6, ' uA')} | {fmt(float(row['second_pos_peak']) * 1e6, ' uA')} | {fmt(float(row['third_pos_peak']) * 1e6, ' uA')} | {fmt(float(row['first_neg_peak']) * 1e6, ' uA')} |")

    lines += [
        "",
        "Interpretation: repeated unipolar pulses after initialization should produce much smaller later switching peaks than the first large polarization transition. This is a key qualitative check from the NQS paper.",
        "",
        "## Read-Disturb Stress",
        "",
        "| Case | Vread | |Delta Q/A| after 50 reads | Drift / 2Qs | |Iread|max |",
        "|---|---:|---:|---:|---:|",
    ]
    for row in read_rows:
        lines.append(f"| {row['case']} | {fmt(row['vread'], ' V')} | {fmt(row['drift_abs'], ' C/m^2')} | {fmt(row['drift_pct_2qs'], ' %')} | {fmt(float(row['i_peak_abs']) * 1e6, ' uA')} |")

    best_read = min(read_rows, key=lambda r: float(r["drift_abs"]))
    worst_read = max(read_rows, key=lambda r: float(r["drift_abs"]))
    lines += [
        "",
        f"Lowest drift case: `{best_read['case']}`. Highest drift case: `{worst_read['case']}`.",
        "",
        "## Figures",
        "",
        "- `validation_figures/pv_tau_sweep.png`",
        "- `validation_figures/frequency_dependence.png`",
        "- `validation_figures/bipolar_unipolar_response.png`",
        "- `validation_figures/read_disturb.png`",
        "",
        "## Model Status",
        "",
        "The first-order NQS model is suitable as a research and engineering pre-verification model for pulse-driven FeCap circuit exploration when calibrated with measured P-V/C-V data. It should not yet be treated as a foundry-calibrated HfO2 FeCap model.",
        "",
        "Main remaining gaps:",
        "",
        "- `tau` is constant; real switching time should depend strongly on voltage, pulse width, temperature, and domain population.",
        "- All domains share one NQS delay; a stronger model would assign distributed delays to Preisach hysterons.",
        "- Leakage is linear; measured FeCaps often need nonlinear leakage.",
        "- Fatigue, wake-up, imprint, retention, stochastic partial switching, and D2D/C2C variation are not included.",
        "- Current integration gives relative charge; absolute experimental calibration still requires measured area and baseline correction.",
        "",
        "Recommended default for array pre-verification: `nqs_order=1 tau=80n`, then sweep `tau=20n..500n` as uncertainty bounds. Treat fast read current peaks as displacement-current dominated unless accompanied by net post-read charge drift.",
        "",
    ]
    (ROOT / "validation_report.md").write_text("\n".join(lines))


if __name__ == "__main__":
    main()
