"""Independent species-amount minimization for OxideEquilibriumTests.cpp.

Run python3 -B @simulation/test/oxide_reference.py in the importer environment.
This deliberately shares the pure-material laws but neither the Chebyshev
coefficients nor the equilibrium solver. It is an offline reference, not a
dependency of the fast tests.
"""
from pathlib import Path
import sys

import numpy
from scipy.optimize import minimize
from scipy.special import xlogy

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from import_oxide_potentials import potentials

# Columns are species in importer order. Rows are moles of MgO, FeO and silica.
STOICHIOMETRY = numpy.array([[1., 0., 1., 0., 0., 0., 1., 0., 0.],
                             [0., 1., 0., 1., 0., 0., 0., 1., 0.],
                             [0., 0., 1., 1., 1., 1., 0., 0., 1.]])
OXIDE_MOLES = numpy.array([1., .12, .84])
MOLAR_MASSES = STOICHIOMETRY.T @ numpy.array([.040304, .071844, .060083])


def reference(pressure, temperature):
    thermal = 8.31446261815324 * temperature
    standard = potentials(pressure, temperature) / thermal
    interaction = (numpy.array([-127000., -100000.])
                   + (pressure - 1.e5) * numpy.array([1.31e-6, .47e-6])
                   - (temperature - 1500.) * numpy.array([3.4, 53.])) / thermal

    def objective(amounts):
        energy = amounts @ standard
        for phase in (amounts[:2], amounts[2:4], amounts[6:]):
            energy += xlogy(phase, phase).sum() - xlogy(phase.sum(), phase.sum())
        if amounts[6:].sum() > 0.:
            energy += amounts[8] * (amounts[6:8] @ interaction) / amounts[6:].sum()
        return energy

    result = minimize(objective, numpy.full(9, .1), method="SLSQP",
                      constraints={"type": "eq", "fun": lambda amounts: STOICHIOMETRY @ amounts - OXIDE_MOLES},
                      bounds=[(0., None)] * 9, options={"ftol": 1.e-12, "maxiter": 600})
    if not result.success or numpy.max(abs(STOICHIOMETRY @ result.x - OXIDE_MOLES)) > 1.e-9:
        raise ValueError(result.message)
    mass = result.x * MOLAR_MASSES
    return result.fun * thermal, mass[6:].sum() / mass.sum(), result.x[7]


if __name__ == "__main__":
    for pressure, temperature in ((50.e9, 3450.), (130.e9, 5000.)):
        energy, liquid, ferrous = reference(pressure, temperature)
        print(f"{pressure:g} Pa {temperature:g} K  G {energy:.5f} J  liquid {liquid:.5f}  FeO(l) {ferrous:.5f} mol")
