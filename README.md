# Two-Wheeled Self-Balancing Robot – Control System Design (EEE 4525, Fall 2026)

Authors: Melike Gizem Bayındır, Ceren Akdemir.

End-to-end control design of a two-wheeled self-balancing robot: nonlinear
Euler–Lagrange model, linearization, pole placement with integral action,
full-order observer, LQR, and real-time verification in PyBullet.

## Repository structure
- `matlab/controlodevi.m` – model derivation check, linearization, controllability/observability,
  pole placement, observer, LQR, MATLAB vs PyBullet comparison (generates the report figures).
- `pybullet/` – `robot.urdf`, controller scripts and exported gains (`*.csv`).
  - `pybullet_balance.py` – pole placement + observer
  - `pybullet_balance_lqr.py` – LQR + observer
  - `load_robot.py` – open-loop test (the robot falls)
- `logs/` – simulation logs produced by the PyBullet scripts.
- `figures/` – figures used in the report.

## Requirements
- MATLAB with Symbolic Math Toolbox and Control System Toolbox
- Python 3, `pybullet`, `numpy`  (`pip install pybullet numpy`)

## How to run
1. Run `matlab/controlodevi.m` in MATLAB and export the gains (`A.csv, B.csv, Ka.csv, Kl2.csv, L.csv`);
   the exported files are already included in `pybullet/`.
2. In the `pybullet/` folder run `python pybullet_balance.py` (pole placement) or
   `python pybullet_balance_lqr.py` (LQR). Logs are written as `pybullet_log.csv` / `pybullet_log_lqr.csv`.
3. Run the comparison section of `controlodevi.m` and select the two log files when asked.

## Report
See the PDF in `report/` (added after submission preparation).
