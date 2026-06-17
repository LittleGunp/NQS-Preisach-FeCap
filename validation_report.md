# NQS Preisach FeCap Validation Report

All waveforms in this report were simulated by HSPICE. Python only generated netlists, parsed `.lis` output, integrated current, and plotted figures.

## Validation Basis

- Preisach history provides major/minor-loop memory and turning-point behavior.
- Obradovic et al. model FeCap transient anomalies by separating fast non-ferroelectric charge from delayed ferroelectric polarization.
- Engineering pre-verification here checks static consistency, NQS frequency dependence, bipolar/unipolar pulse behavior, read-disturb sensitivity, and HSPICE convergence.

## Major Loop And Tau Sweep

| Case | Q/A swing | |I|max | Loop area |
|---|---:|---:|---:|
| major_qs | 0.5903 C/m^2 | 1.979 uA | 0.9211 |
| major_tau20n | 0.5297 C/m^2 | 1.967 uA | 1.223 |
| major_tau80n | 0.4887 C/m^2 | 1.603 uA | 1.458 |
| major_tau200n | 0.403 C/m^2 | 1.288 uA | 1.575 |
| major_tau500n | 0.1729 C/m^2 | 0.4974 uA | 0.705 |

Interpretation: small `tau` approaches quasi-static behavior; large `tau` makes the internal ferroelectric drive lag the terminal voltage, shrinking or distorting the dynamic loop if the pulse is too fast.

## Frequency Dependence At tau=80 ns

| Ramp segment | Approx. half-cycle freq. | Q/A swing | |I|max |
|---:|---:|---:|---:|
| 0.1 us | 5e+06 Hz | 0.1181 C/m^2 | 4.556 uA |
| 0.3 us | 1.667e+06 Hz | 0.3393 C/m^2 | 4.063 uA |
| 1 us | 5e+05 Hz | 0.4887 C/m^2 | 1.603 uA |
| 3 us | 1.667e+05 Hz | 0.5135 C/m^2 | 0.571 uA |
| 10 us | 5e+04 Hz | 0.5421 C/m^2 | 0.1906 uA |

Interpretation: the loop becomes more complete at slower drive, matching the NQS expectation that ferroelectric switching depends on pulse timescale.

## Bipolar vs Unipolar Pulse Response

| Case | First positive peak | Second positive peak | Third positive peak | First negative peak |
|---|---:|---:|---:|---:|
| pulse_bipolar | 3.376 uA | 2.762 uA | 2.746 uA | -2.81 uA |
| pulse_unipolar | 3.376 uA | 0.3482 uA | 0.1137 uA | -0.1976 uA |

Interpretation: repeated unipolar pulses after initialization should produce much smaller later switching peaks than the first large polarization transition. This is a key qualitative check from the NQS paper.

## Read-Disturb Stress

| Case | Vread | |Delta Q/A| after 50 reads | Drift / 2Qs | |Iread|max |
|---|---:|---:|---:|---:|
| read_p0p8 | 0.8 V | 0.009286 C/m^2 | 1.857 % | 3.579 uA |
| read_n0p8 | -0.8 V | 0.03243 C/m^2 | 6.486 % | 4.103 uA |
| read_p1p5 | 1.5 V | 0.006731 C/m^2 | 1.346 % | 6.72 uA |
| read_n1p5 | -1.5 V | 0.05925 C/m^2 | 11.85 % | 7.64 uA |

Lowest drift case: `read_p1p5`. Highest drift case: `read_n1p5`.

## Figures

- `validation_figures/pv_tau_sweep.png`
- `validation_figures/frequency_dependence.png`
- `validation_figures/bipolar_unipolar_response.png`
- `validation_figures/read_disturb.png`

## Model Status

The first-order NQS model is suitable as a research and engineering pre-verification model for pulse-driven FeCap circuit exploration when calibrated with measured P-V/C-V data. It should not yet be treated as a foundry-calibrated HfO2 FeCap model.

Main remaining gaps:

- `tau` is constant; real switching time should depend strongly on voltage, pulse width, temperature, and domain population.
- All domains share one NQS delay; a stronger model would assign distributed delays to Preisach hysterons.
- Leakage is linear; measured FeCaps often need nonlinear leakage.
- Fatigue, wake-up, imprint, retention, stochastic partial switching, and D2D/C2C variation are not included.
- Current integration gives relative charge; absolute experimental calibration still requires measured area and baseline correction.

Recommended default for array pre-verification: `nqs_order=1 tau=80n`, then sweep `tau=20n..500n` as uncertainty bounds. Treat fast read current peaks as displacement-current dominated unless accompanied by net post-read charge drift.
