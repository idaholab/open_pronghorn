"""Compare both channel halves with Bech et al. (1995), ERCOFTAC 071."""

import numpy as np
from TestHarness.validation import ValidationCase


class TestCase(ValidationCase):
    @staticmethod
    def validParams():
        params = ValidationCase.validParams()
        params.addParam(
            "profile_csv",
            "couette_csv_profile_FINAL.csv",
            "Velocity profile written by this variant of the case",
        )
        return params

    def getOutputFiles(self):
        return [str(self.getParam("profile_csv"))]

    def testValidation(self):
        data = np.genfromtxt(self.getOutputFiles()[0], delimiter=",", names=True)
        distance, velocity = np.loadtxt(
            "umean.csv", delimiter=",", skiprows=1, unpack=True
        )
        # The DNS uses the nearest plate as its velocity reference. Include
        # the exact no-slip values for samples inside the first half-cell.
        y = np.r_[0.0, data["y"], 2.0]
        u = np.r_[-1.0, data["vel_x"], 1.0]
        lower = 1.0 + np.interp(distance, y, u)
        upper = 1.0 - np.interp(2.0 - distance, y, u)
        errors = np.r_[lower - velocity, upper - velocity]
        self.addScalarData(
            "velocity_rmse",
            np.sqrt(np.mean(errors**2)),
            "RMS error in wall-relative velocity normalized by plate speed",
            "-",
            bounds=(0.0, 0.01),
        )
        # The RMS can hide a local deviation, which for the two-layer models
        # appears in the buffer layer. Allow 2% of the plate speed at any point.
        self.addScalarData(
            "velocity_max_error",
            np.max(np.abs(errors)),
            "Maximum error in wall-relative velocity normalized by plate speed",
            "-",
            bounds=(0.0, 0.02),
        )
        # At each wall mu_t = 0. With h = U_w = 1, Re_tau^2 = Re * |du/dy|.
        slopes = np.diff(u)[[0, -1]] / np.diff(y)[[0, -1]]
        for wall, gradient in zip(("lower", "upper"), slopes):
            self.addScalarData(
                f"re_tau_{wall}",
                np.sqrt(1300 * gradient),
                f"Friction Reynolds number at the {wall} plate",
                "-",
                nominal=82.2,
                rel_err=0.05,
            )
