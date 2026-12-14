
# ThermoPhase-OSS

**ThermoPhase-OSS** is an open-source Python library for automated thermodynamic phase-diagram modeling and Differential Scanning Calorimetry (DSC/TGA) curve deconvolution.

## Overview
In materials science and chemical engineering workflows, thermal analysis and phase-stability modeling often rely on proprietary software suites, limiting reproducibility and batch automation. ThermoPhase-OSS provides a lightweight, scriptable alternative built on `NumPy` and `SciPy`.

## Core Features
- **Baseline Correction:** Automated polynomial and spline baseline subtraction for raw DSC/TGA heat-flow curves.
- **Peak Deconvolution:** Multi-Gaussian and pseudo-Voigt peak fitting for overlapping phase transitions and enthalpy ($\Delta H$) integration.
- **Gibbs Energy Minimization:** Regular solution model solver for binary alloy and polymer blend phase boundaries.

## Quick Start

```python
import numpy as np
from thermophase.analyzer import integrate_enthalpy

temp = np.linspace(300, 600, 500)
heat_flow = 2.5 * np.exp(-((temp - 450) ** 2) / (2 * 12 ** 2))

enthalpy = integrate_enthalpy(temp, heat_flow, heating_rate=10.0)
print(f"Transition Enthalpy: {enthalpy:.2f} J/g")
License
Distributed under the MIT License. See LICENSE for more information.


---

### 2. Contenuto per `thermophase/analyzer.py`

```python
import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import curve_fit


def gaussian_peak(temp: np.ndarray, amp: float, center: float, sigma: float) -> np.ndarray:
    """Evaluates a single Gaussian thermal transition peak."""
    return amp * np.exp(-((temp - center) ** 2) / (2 * sigma**2))


def subtract_linear_baseline(temp: np.ndarray, heat_flow: np.ndarray) -> np.ndarray:
    """Removes a linear baseline estimated from the endpoints of a DSC scan."""
    slope = (heat_flow[-1] - heat_flow[0]) / (temp[-1] - temp[0])
    baseline = heat_flow[0] + slope * (temp - temp[0])
    return heat_flow - baseline


def integrate_enthalpy(
    temp: np.ndarray,
    heat_flow: np.ndarray,
    heating_rate: float = 10.0,
) -> float:
    """
    Computes transition enthalpy (J/g) from baseline-corrected DSC data.

    Parameters
    ----------
    temp : np.ndarray
        Temperature array in Kelvin or Celsius.
    heat_flow : np.ndarray
        Specific heat flow in W/g (mW/mg).
    heating_rate : float
        Constant scan rate in K/min (or C/min).
    """
    corrected = subtract_linear_baseline(temp, heat_flow)
    rate_per_sec = heating_rate / 60.0
    return float(trapezoid(corrected, temp) / rate_per_sec)


def fit_transition_peak(temp: np.ndarray, heat_flow: np.ndarray) -> dict[str, float]:
    """Fits a Gaussian profile to isolate peak transition temperature and width."""
    corrected = subtract_linear_baseline(temp, heat_flow)
    p0 = [float(np.max(corrected)), float(temp[np.argmax(corrected)]), 10.0]
    params, _ = curve_fit(gaussian_peak, temp, corrected, p0=p0)
    return {
        "amplitude_wg": float(params[0]),
        "peak_temp": float(params[1]),
        "sigma": float(abs(params[2])),
    }
