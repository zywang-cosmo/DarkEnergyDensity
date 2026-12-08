"""Five-knot density reconstruction with a constant high-redshift continuation."""
import numpy as np
from scipy.interpolate import CubicSpline
from cobaya.theories.camb.camb import CAMB, CambTransfers

REDSHIFTS = np.array([0., 1/3, 2/3, 1., 4/3, 2.33])
PARAMETERS = [f"X_{i}" for i in range(1, len(REDSHIFTS))]


def equation_of_state(knots):
    """Convert X(z) to the CAMB PPF table using the continuity equation."""
    spline = CubicSpline(REDSHIFTS, [1., *knots], bc_type=("not-a-knot", (1, 0.)))
    z = np.linspace(0., REDSHIFTS[-1], 500)
    density = spline(z)
    if np.any(density <= 0):
        return None
    w = -1 + (1 + z) / (3 * density) * spline(z, 1)
    if np.any(np.abs(w) > 10) or not np.all(np.isfinite(w)):
        return None
    tail = [2.331, 2.35, 2.5, 3., 5., 10., 100., 1500.]
    return 1 / (1 + np.r_[z, tail][::-1]), np.r_[w, -np.ones(len(tail))][::-1]


class DensityTransfers(CambTransfers):
    def get_can_support_params(self):
        return set(super().get_can_support_params() or []) | set(PARAMETERS)


class DensityCAMB(CAMB):
    """CAMB background and perturbations with a tabulated PPF equation of state."""

    def get_can_support_params(self):
        return list(super().get_can_support_params() or []) + PARAMETERS

    def get_helper_theories(self):
        self._camb_transfers = DensityTransfers(
            self, "camb.transfers", {"stop_at_error": self.stop_at_error}, timing=self.timer
        )
        self._camb_transfers.requires = self._transfer_requires
        return {"camb.transfers": self._camb_transfers}

    def set(self, params_values_dict, state):
        values = params_values_dict.copy()
        table = equation_of_state([values.pop(key) for key in PARAMETERS])
        if table is None:
            return False
        params = super().set(values, state)
        if params is not False and params is not None:
            params.set_dark_energy_w_a(a=table[0], w=table[1], dark_energy_model="ppf")
        return params
