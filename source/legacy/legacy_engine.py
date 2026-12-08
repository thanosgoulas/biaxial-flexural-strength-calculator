"""Calculation classes copied verbatim from BiaxialFlexuralStrengthCalculator.py the Python version (lines 152-264).
Reference implementation for testing the v1.0 port. Do not edit."""
import math
import numpy as np
HAS_PLOTTING = True

# ============================================================
# Calculation engines
# ============================================================
class StrengthCalculator:
    """Closed-form solutions for biaxial flexural strength tests."""

    @staticmethod
    def ring_on_ring(F, h, nu, D_S, D_L, D):
        """
        ASTM C1499 ring-on-ring or piston-on-ring.
        sigma = (3F / 2 pi h^2) * [(1-nu)(D_S^2 - D_L^2)/(2 D^2) + (1+nu) ln(D_S/D_L)]
        Inputs in SI: F [N], lengths [m]. Returns Pa.
        """
        if h <= 0 or D <= 0 or D_L <= 0 or D_S <= 0:
            raise ValueError("All dimensions must be positive.")
        if D_L >= D_S:
            raise ValueError("Load ring diameter D_L must be smaller than support ring diameter D_S.")
        if D_S > D:
            raise ValueError("Support ring diameter D_S cannot exceed specimen diameter D.")
        term1 = (1 - nu) * (D_S**2 - D_L**2) / (2 * D**2)
        term2 = (1 + nu) * math.log(D_S / D_L)
        sigma = (3 * F) / (2 * math.pi * h**2) * (term1 + term2)
        return sigma

    @staticmethod
    def piston_on_three_balls(F, h, nu, r_support, r_load, r_specimen):
        """
        ISO 6872 piston-on-three-balls (Wachtman / dental ceramic standard).
        sigma = -0.2387 * F * (X - Y) / h^2
        with
          X = (1 + nu) ln((r2/r3)^2) + (1 - nu) (r2^2 - r3^2) / (2 r1^2)
          Y = (1 + nu) [1 + ln((r1/r3)^2)] + (1 - nu) (r1^2 - r3^2) / r3^2
        where:
          r1 = radius of support circle (centres of three balls)
          r2 = radius of loaded area at tensile surface; ISO 6872 recommends
               r2 = h/3 when the piston contact radius is unknown
          r3 = radius of specimen
        Inputs in SI: F [N], lengths [m]. Returns Pa.
        """
        if h <= 0 or r_support <= 0 or r_load <= 0 or r_specimen <= 0:
            raise ValueError("All dimensions must be positive.")
        if r_support >= r_specimen:
            raise ValueError("Support radius r1 must be smaller than specimen radius r3.")
        r1, r2, r3 = r_support, r_load, r_specimen
        X = (1 + nu) * math.log((r2 / r3)**2) + (1 - nu) * (r2**2 - r3**2) / (2 * r1**2)
        Y = (1 + nu) * (1 + math.log((r1 / r3)**2)) + (1 - nu) * (r1**2 - r3**2) / r3**2
        sigma = -0.2387 * F * (X - Y) / h**2
        return sigma

    @staticmethod
    def ball_on_three_balls(F, h, f_factor):
        """
        B3B test (Börger, Supancic, Danzer).
        sigma = f * F / h^2
        f is a dimensionless factor obtained from FEA based on
        specimen radius, support ball radius and Poisson's ratio.
        Inputs: F [N], h [m], f [dimensionless].
        Returns Pa.
        """
        if h <= 0:
            raise ValueError("Thickness must be positive.")
        if f_factor <= 0:
            raise ValueError("f-factor must be positive.")
        return f_factor * F / h**2


# ============================================================
# Weibull statistics
# ============================================================
class WeibullAnalysis:
    """Two-parameter Weibull analysis using maximum likelihood estimation."""

    @staticmethod
    def fit(strengths):
        """
        Maximum likelihood estimation of Weibull modulus m and characteristic
        strength sigma_0 for a 2-parameter distribution.
        Returns (m, sigma_0, n).
        """
        if not HAS_PLOTTING:
            raise RuntimeError("NumPy is required for Weibull analysis.")
        x = np.asarray([s for s in strengths if s > 0], dtype=float)
        n = len(x)
        if n < 2:
            raise ValueError("Need at least 2 valid strength values.")

        # Newton-Raphson on the MLE equation for m
        lnx = np.log(x)
        m = 1.0  # initial guess
        for _ in range(200):
            xm = x ** m
            S = xm.sum()
            S1 = (xm * lnx).sum()
            S2 = (xm * lnx * lnx).sum()
            f = S1 / S - lnx.mean() - 1.0 / m
            fprime = (S2 * S - S1 * S1) / (S * S) + 1.0 / (m * m)
            step = f / fprime
            m_new = m - step
            if m_new <= 0:
                m_new = m / 2
            if abs(m_new - m) < 1e-9:
                m = m_new
                break
            m = m_new

        sigma_0 = (np.mean(x ** m)) ** (1.0 / m)
        return float(m), float(sigma_0), n

    @staticmethod
    def probability_of_failure(strengths):
        """Median rank probability of failure: P_i = (i - 0.5) / n."""
        x = np.asarray(sorted(strengths), dtype=float)
        n = len(x)
        ranks = np.arange(1, n + 1)
        P = (ranks - 0.5) / n
        return x, P
