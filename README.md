# 4.8 kW Grid-Connected Solar PV System with MPPT

MATLAB simulation: PV array -> boost converter -> 700 V DC link -> three-phase inverter -> L filter -> 415 V, 50 Hz grid.

## How to run
Open `pv_grid_system.m` in MATLAB and press Run. It needs no Simulink or toolboxes. Tested in MATLAB Online and GNU Octave 8.4.

## What is modelled
- Single-diode PV model (10 series x 2 parallel modules)
- MPPT: Perturb and Observe, and Incremental Conductance
- PLL, DC link voltage loop and d-q current control
- 10 kHz PWM switching simulation for current distortion

## Results
| Quantity | Value |
|---|---|
| Steady-state MPPT efficiency (both methods) | above 99.9 % |
| Overall, including start-up: P&O / IncCond | 93.6 % / 96.4 % |
| DC link voltage through sunlight steps | 675 to 717 V |
| PLL recovery after a 15 degree phase jump | 32 ms |
| Grid current THD (switching simulation) | 3.24 % |

![PV curves](pv_curves.png)
![System response](pv_results.png)
![Current distortion](pv_thd.png)

## Limitations
- The system run uses average-value converter models with lossless switches.
- THD comes from a separate open-loop switching simulation with no dead time.
- The grid is ideal and balanced; there is no anti-islanding protection.
- Module values are assumed, not taken from a specific datasheet.
