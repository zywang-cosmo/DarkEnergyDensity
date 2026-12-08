"""Paper-specific distance measurements for the joint analysis."""
from pathlib import Path
import tomllib

from cobaya.likelihood import Likelihood
import numpy as np
from sne_rp import CompressedSN

DATA = Path(__file__).parent / "data"


class CMBDistancePrior(Likelihood):
    """Gaussian in R, acoustic angular scale and physical baryon density."""

    def initialize(self):
        with (DATA / "cmb_spa.toml").open("rb") as stream:
            prior = tomllib.load(stream)
        self.mean = np.array(prior["mean"])
        self.cholesky = np.linalg.cholesky(prior["covariance"])
        self.z_star = prior["redshift"]

    def get_requirements(self):
        return {"comoving_radial_distance": {"z": [self.z_star]}, "H0": None,
                "omegam": None, "ombh2": None, "CAMBdata": None}

    def logp(self, **params):
        distance = self.provider.get_comoving_radial_distance([self.z_star])[0]
        rs = self.provider.get_CAMBdata().sound_horizon(self.z_star)
        shift = np.sqrt(self.provider.get_param("omegam")) * distance * self.provider.get_param("H0") / 299792.458
        prediction = [shift, np.pi * distance / rs, self.provider.get_param("ombh2")]
        residual = np.linalg.solve(self.cholesky, prediction - self.mean)
        return -0.5 * (residual @ residual)


class SupernovaDistances(CompressedSN):
    """Select one of the three supernova samples in the dark-energy paper."""

    def initialize(self):
        if self.dataset in ("pantheonplus_recalibrated", "union3_1"):
            if self.product_file:
                raise ValueError("Specify dataset or product_file, not both")
            self.product_file = str(DATA / f"{self.dataset}.toml")
            self.dataset = None
        super().initialize()

    def get_requirements(self):
        # The flat-universe analysis evaluates radial distances at the SN and
        # last-scattering redshifts with the same CAMB distance collector.
        return {"comoving_radial_distance": {"z": self.z}, "H0": None}

    def logp(self, **params):
        distance = self.provider.get_comoving_radial_distance(self.z)
        h0 = self.provider.get_param("H0")
        theory = np.log(distance * h0 / (299792.458 * self.z)) + self.log_scale
        residual = np.linalg.solve(self.chol, self.mean - theory)
        return -0.5 * (residual @ residual)
