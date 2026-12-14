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
