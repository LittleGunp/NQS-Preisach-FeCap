# NQS Preisach FeCap

Two-terminal non-quasi-static (NQS) Preisach ferroelectric capacitor model for
HSPICE/Verilog-A circuit exploration.

This repository provides a compact FeCap model, HSPICE examples, validation
scripts, and pre-generated validation results. The main goal is to support
research and engineering **pre-verification** of pulse-driven FeCap behavior:
P-V hysteresis, switching current, frequency dependence, unipolar/bipolar pulse
response, and read-disturb trends.

![NQS P-V and pulse response](figures/nqs_pv_pulse_1st.png)

## Model

The external device is a physical two-terminal FeCap:

```spice
XFE top 0 pfecap area=1e-12 nqs_order=1 tau=80n
```

The model separates fast dielectric response from delayed ferroelectric
polarization:

```text
Vapp  = V(pos,neg)
Vint  = delayed(Vapp)
Qdens = P_fe(Vint, history) + eps0*epsFE_r*Vapp/tFE
I     = area*dQdens/dt + gleak*Vapp
```

The Preisach state uses turning-point history to capture major/minor-loop
hysteresis. The default first-order NQS path is:

```text
tau*dVint/dt + Vint = Vapp
```

Available modes:

```text
nqs_order=0  quasi-static baseline
nqs_order=1  first-order NQS, recommended default
nqs_order=2  second-order NQS, useful for comparison with delayed-response
             negative-capacitance literature
```

## Quick Start

Requirements:

- Synopsys HSPICE with Verilog-A/pVA support
- Python 3
- NumPy and Matplotlib

Run a first-order NQS characterization:

```powershell
hspice nqs_char_1st.sp -o nqs_char_1st.lis
python nqs_plot.py --lis nqs_char_1st.lis --out-prefix nqs_pv_pulse_1st
```

Run the validation suite:

```powershell
python nqs_validate.py
```

The validation suite generates HSPICE netlists under `validation_runs/`, parses
the `.lis` files, integrates current to obtain relative charge density, and
writes:

- `validation_report.md`
- `validation_summary.csv`
- `validation_figures/*.png`

## Validation Results

The included results were generated entirely from HSPICE simulations. Python is
used only for netlist generation, parsing, current integration, and plotting.

Major-loop and tau sweep:

![Tau sweep](figures/pv_tau_sweep.png)

Frequency dependence:

![Frequency dependence](figures/frequency_dependence.png)

Bipolar vs unipolar pulse response:

![Bipolar vs unipolar response](figures/bipolar_unipolar_response.png)

Read-disturb stress:

![Read disturb](figures/read_disturb.png)

Key checks:

- The dynamic loop becomes more complete at slower drive.
- Larger `tau` makes the internal ferroelectric drive lag the terminal voltage.
- Repeated unipolar pulses after bipolar initialization produce much smaller
  later switching peaks, matching the qualitative NQS picture in the literature.
- Read-disturb is evaluated from post-read net charge drift, not only from the
  instantaneous displacement-current peak.

See [validation_report.md](validation_report.md) for the full table.

## What This Model Is Good For

This model is suitable for:

- FeCap P-V and pulse-response exploration
- read/write protocol pre-verification
- read-disturb and destructive-read trend analysis
- switching-current based FeCap circuit studies
- early-stage reservoir computing / CIM circuit exploration
- comparing quasi-static and NQS Preisach behavior

It is **not** a foundry-calibrated HfO2 FeCap model. It should not be used as a
sign-off model without measured P-V/C-V/I-t calibration.

## Current Limitations

- `tau` is constant; real switching kinetics are voltage-, pulse-width-,
  temperature-, and domain-population-dependent.
- All Preisach domains share one NQS delay.
- Leakage is modeled as a linear conductance.
- Wake-up, fatigue, imprint, retention, stochastic partial switching, and
  D2D/C2C variation are not included yet.
- Absolute charge calibration still requires measured device area and baseline
  correction.

The next useful upgrade is voltage-dependent switching kinetics, such as a
Merz-law-inspired `tau(V)`.

## Files

```text
pfecap.va                  Verilog-A NQS Preisach FeCap model
nqs_char.sp                second-order NQS characterization example
nqs_char_1st.sp            first-order NQS characterization example
nqs_plot.py                plot P-V and pulse response from HSPICE .lis
nqs_validate.py            HSPICE validation suite
validation_report.md       generated validation report
validation_summary.csv     generated validation metrics
figures/                   generated validation figures
```

## Literature Background

This model follows the common Preisach FeCap compact-modeling idea and adopts
the NQS split used in delayed-response FeCap/negative-capacitance analysis:

- Ferenc Preisach, original hysteresis modeling concept, 1935.
- A. T. Bartic, D. J. Wouters, H. E. Maes, R. M. Waser, "Preisach model for
  the simulation of ferroelectric capacitors", Journal of Applied Physics, 2001.
- Borna Obradovic et al., "Modeling of Negative Capacitance of Ferroelectric
  Capacitors as a Non-Quasi Static Effect", arXiv:1801.01842, 2018.

## Attribution

This repository was developed from a user-provided open-source PFECAP-style
Preisach Verilog-A model and substantially revised into a physical two-terminal
NQS FeCap model. See [NOTICE.md](NOTICE.md).

