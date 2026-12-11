# Two-Wheeled Self-Balancing Robot – Control System Design (EEE 4525, Fall 2026)

Authors: Melike Gizem Bayındır, Ceren Akdemir

End-to-end control design of a two-wheeled self-balancing robot: nonlinear Euler–Lagrange model,
linearization, pole placement with integral action, full-order observer, LQR, and real-time
verification in PyBullet.

## Files
- `controlodevi.m` – MATLAB script: model verification, linearization, controllability/observability,
  pole placement, observer, LQR, and MATLAB vs PyBullet comparison (generates the report figures).
- `robot.urdf` – robot model used in PyBullet (parameters match the analytical model).
- `pybullet_balance.py` – pole placement + observer controller in PyBullet.
- `pybullet_balance_lqr.py` – LQR + observer controller in PyBullet.
- `load_robot.py` – open-loop test (the robot falls).
- `A.csv, B.csv, Ka.csv, Kl.csv, Kl2.csv, L.csv` – model matrices and gains exported from MATLAB
  (`Ka`: pole placement, `Kl2`: LQR used in PyBullet, `L`: observer gain).
- `pybullet_log.csv`, `pybullet_log_lqr.csv` – PyBullet simulation logs (pole placement and LQR).
- `figure1.png` … `figure4.png`, `fig_21.png`, `figure22.png`, `figure23.png` – figures used in the report.

## Requirements
- MATLAB with Symbolic Math Toolbox and Control System Toolbox
- Python 3 with `pybullet` and `numpy` (`pip install pybullet numpy`)

## How to run
1. Run `controlodevi.m` in MATLAB to reproduce the design and results.
   The gain files used by the PyBullet scripts (`A.csv`, `B.csv`, `Ka.csv`, `Kl.csv`, `Kl2.csv`, `L.csv`)
   were exported from MATLAB with `writematrix` and are included in this repository.
2. Keep all files in one folder and run `python pybullet_balance.py` (pole placement) or
   `python pybullet_balance_lqr.py` (LQR). The scripts write `pybullet_log.csv` / `pybullet_log_lqr.csv`.
3. Run the comparison section of `controlodevi.m` and select the two log files when asked.

## Report
The report PDF is included as `EEE4525_report.pdf`.
Observer test with noise and disturbance: noisy_observer_sim.m
PyBullet logs are noise-free.
