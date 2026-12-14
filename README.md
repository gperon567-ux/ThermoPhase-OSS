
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

