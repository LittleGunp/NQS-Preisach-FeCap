# Notice

This project contains a non-quasi-static two-terminal Preisach FeCap model
developed for research and engineering pre-verification.

The work was developed from a user-provided open-source PFECAP-style
Preisach Verilog-A model. The original model lineage included a nonphysical
third `qin` control terminal for charge/polarization control. This repository
removes that interface and implements a physical two-terminal branch current
model with optional NQS internal-voltage dynamics.

Major changes in this repository:

- Converted the external device interface to `pfecap(pos, neg)`.
- Added first-order and second-order NQS internal dynamics.
- Split fast linear dielectric response from delayed ferroelectric
  polarization response.
- Added HSPICE validation netlists, automated validation scripts, generated
  figures, and a validation report.

If you know the exact canonical upstream repository/license for the original
PFECAP Verilog-A source, please add it here before broad redistribution.

