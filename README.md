# Lab Data Reduction

[![Verify](https://github.com/Dnic101/lab-data-reduction/actions/workflows/verify.yml/badge.svg)](https://github.com/Dnic101/lab-data-reduction/actions/workflows/verify.yml)

Experimental engineering data-reduction and uncertainty-propagation toolkit in Python and MATLAB covering static-fire rocket thrust curves, temperature sensor calibration, falling-ball viscometry, and cantilever beam strain gages.

## Synthetic Demo Data Notice

All datasets under `data/synthetic/` and all figures in `figures/` are generated from **synthetic demonstration data** created by `python/run_synthetic_demos.py`. No raw laboratory team data, lab photos, or external lab documents are included in this repository.

## Modules & Methods

- **Rocket Thrust (`python/reduce_thrust.py`, `matlab/reduce_thrust.m`):** Pre-ignition tare subtraction, threshold burn-window detection, trapezoidal total-impulse integration, specific impulse calculation, and RSS uncertainty propagation combining load-cell calibration, tare standard deviation, and propellant-mass uncertainty.
- **Temperature Calibration (`python/reduce_temperature.py`, `matlab/reduce_temperature.m`):** Thermocouple static Seebeck calibration, RTD Callendar-Van Dusen / thermistor Steinhart-Hart reduction, and first-order thermal plunge time-constant estimation.
- **Falling-Ball Viscosity (`python/reduce_viscosity.py`, `matlab/reduce_viscosity.m`):** Stokes terminal-velocity viscosity with Faxen cylindrical-wall correction and Andrade `ln(mu)` vs `1/T` temperature regression.
- **Strain Gage Reduction (`matlab/reduce_strain.m`):** Wheatstone bridge microstrain-to-stress reduction and cantilever beam elastic modulus extraction.

## Headless Run Commands

```bash
python3 python/run_synthetic_demos.py
```

## Synthetic Demo Verification Summary

| Module (Synthetic Demo) | Key Reduced Metrics |
|---|---|
| Static-fire thrust curve | Total impulse `20.223 +/- 0.248 N*s`, peak `28.12 N`, burn `1.776 s`, `Isp = 84.17 +/- 1.24 s` |
| Temperature calibration | Seebeck slope `41.19 uV/C` (RMSE `0.477 C`), plunge `tau = 2.436 s` |
| Falling-ball viscosity | Faxen factor `0.7917`, Andrade `B = 6097 K`, `mu(20 C) = 1.1996 Pa*s` |
| Cantilever beam strain | Aluminum `E = 68.49 GPa`, CFRP sandwich `E_eff = 94.7 GPa` |

## Figures

### Static-Fire Thrust Curve Reduction
![Thrust Curve Demo](figures/thrust_curve_demo.png)

### Temperature Sensor Calibration & Thermal Plunge
![Temperature Calibration Demo](figures/temperature_calibration_demo.png)

### Falling-Ball Viscometry with Faxen Correction
![Viscosity Demo](figures/viscosity_demo.png)

### Cantilever Beam Strain Gage Reduction
![Strain Calibration Demo](figures/strain_calibration_demo.png)

## License

MIT License. See [LICENSE](LICENSE).
