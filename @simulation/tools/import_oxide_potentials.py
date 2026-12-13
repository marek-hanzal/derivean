"""Generate Gibbs potentials with BurnMan 2.1.0, NumPy and SciPy. See docs/credits.md."""
from math import exp, log
from pathlib import Path

import numpy
from burnman.minerals import SLB_2011
from numpy.polynomial import chebyshev
from scipy.integrate import quad

REFERENCE_PRESSURE = 100000.
REFERENCE_TEMPERATURE = 298.15
PRESSURE = (25.e9, 140.e9)
TEMPERATURE = (2000., 5500.)
SOLIDS = (SLB_2011.periclase(), SLB_2011.wuestite(), SLB_2011.mg_perovskite(), SLB_2011.fe_perovskite(),
          SLB_2011.stishovite(), SLB_2011.seifertite())
QUARTZ = SLB_2011.quartz()
SILICA_ANCHOR = 1710.


def reference():
    # Chase (1998), NIST WebBook solid MgO, FeO and alpha-quartz, Shomate entropy for quartz.
    reduced = REFERENCE_TEMPERATURE / 1000.
    quartz_entropy = (-6.076591 * log(reduced) + 251.6755 * reduced - 324.7964 * reduced**2 / 2.
                      + 168.5604 * reduced**3 / 3. - .002548 / (2. * reduced**2) - 27.96962)
    oxides = (SOLIDS[0], SOLIDS[1], QUARTZ)
    for mineral in oxides:
        mineral.set_state(REFERENCE_PRESSURE, REFERENCE_TEMPERATURE)
    enthalpy = numpy.array([-601240., -272040., -910856.8]) - [item.H for item in oxides]
    entropy = numpy.array([26.85, 60.75, quartz_entropy]) - [item.S for item in oxides]
    QUARTZ.set_state(REFERENCE_PRESSURE, SILICA_ANCHOR)
    return enthalpy, entropy, QUARTZ.gibbs


ENTHALPY, ENTROPY, QUARTZ_GIBBS = reference()
OXIDES = numpy.array([[1, 0, 0], [0, 1, 0], [1, 0, 1], [0, 1, 1], [0, 0, 1], [0, 0, 1],
                      [1, 0, 0], [0, 1, 0], [0, 0, 1]])


def silica_liquid(pressure, temperature):
    # Miyazaki & Korenaga (2019), equations 4–7, Table 2, n=1 excluding chondrite.
    # Integrate at fixed P_ref and then fixed T so dG/dP and -dG/dT share one potential.
    anchor = SILICA_ANCHOR
    heating = (47.928 * (temperature - anchor)
               + 3.32 * (temperature * log(temperature / REFERENCE_TEMPERATURE)
                         - anchor * log(anchor / REFERENCE_TEMPERATURE) - (temperature - anchor))
               + .0559 / 2. * ((temperature - REFERENCE_TEMPERATURE)**2 - (anchor - REFERENCE_TEMPERATURE)**2))

    def volume(sample):
        expansion = 15.4e-6 * exp(-.24 * sample / 26.2e9)
        return 24.5e-6 * (1. + 4.25 * sample / 26.2e9)**(-1. / 4.25) * exp(expansion * (temperature - anchor))

    compression = quad(volume, REFERENCE_PRESSURE, pressure, epsrel=1.e-12)[0]
    return QUARTZ_GIBBS - heating + compression


def potentials(pressure, temperature):
    for mineral in SOLIDS:
        mineral.set_state(pressure, temperature)
    solid = [item.gibbs for item in SOLIDS]
    # Simon curves from Kimura et al. (2017) and Fu et al. (2024). Fusion entropy
    # follows Miyazaki & Korenaga (2019), with the 50 GPa scale in mo_adiabat.
    magnesia = 3098. * (1. + pressure / 11.1e9)**(1. / 2.7)
    # Fu et al. specify 0.00001 GPa (10,000 Pa) as the Simon fit origin,
    # distinct from the 1 bar thermochemical reference.
    ferrous = 1650. * (1. + (pressure - 1.e4) / 12.31e9)**(1. / 3.41)
    decay = 1. - exp(-pressure / 50.e9)
    liquid = [solid[0] + 25.1 * (1. - .96 * decay) * (magnesia - temperature),
              solid[1] + 14.6 * (1. + .38 * decay) * (ferrous - temperature),
              silica_liquid(pressure, temperature)]
    return numpy.array(solid + liquid) + OXIDES @ (ENTHALPY - temperature * ENTROPY)


def quadrature(size, domain):
    nodes = numpy.cos(numpy.pi * (numpy.arange(size) + .5) / size)
    transform = chebyshev.chebvander(nodes, size - 1).T * (2. / size)
    transform[0] *= .5
    return numpy.interp(nodes, [-1., 1.], domain), transform


def generate():
    # Keep the sharp Landau transition analytic in C++. Fitting across it smears the volume derivative.
    transition, = SOLIDS[4].property_modifiers
    assert transition == ["landau", {"Tc_0": -4250., "S_D": .012, "V_D": 1.e-9}]
    SOLIDS[4].property_modifiers = []
    pressures, pressure_transform = quadrature(24, PRESSURE)
    temperatures, temperature_transform = quadrature(16, TEMPERATURE)
    values = numpy.array([[potentials(pressure, temperature) for temperature in temperatures] for pressure in pressures])
    coefficients = pressure_transform @ values.transpose(2, 0, 1) @ temperature_transform.T
    errors = numpy.zeros((3, len(coefficients)))
    for pressure in numpy.linspace(*PRESSURE, 23):
        for temperature in numpy.linspace(*TEMPERATURE, 15):
            exact = potentials(pressure, temperature)
            volume = (potentials(pressure + 1.e5, temperature) - potentials(pressure - 1.e5, temperature)) / 2.e5
            entropy = (potentials(pressure, temperature - .01) - potentials(pressure, temperature + .01)) / .02
            horizontal = numpy.interp(pressure, PRESSURE, [-1., 1.])
            vertical = numpy.interp(temperature, TEMPERATURE, [-1., 1.])
            for index, polynomial in enumerate(coefficients):
                def evaluate(value):
                    return chebyshev.chebval2d(horizontal, vertical, value)
                fitted = evaluate(polynomial)
                derivative = evaluate(chebyshev.chebder(polynomial, axis=0)) * 2. / (PRESSURE[1] - PRESSURE[0])
                opposite = -evaluate(chebyshev.chebder(polynomial, axis=1)) * 2. / (TEMPERATURE[1] - TEMPERATURE[0])
                differences = [abs(fitted - exact[index]), abs(derivative / volume[index] - 1.),
                               abs(opposite - entropy[index])]
                errors[:, index] = numpy.maximum(errors[:, index], differences)
    print("Maximum errors in Gibbs energy (J/mol), relative volume and entropy (J/mol/K)", errors)
    if not numpy.all(errors < numpy.array([.01, 1.e-5, .001])[:, None]):
        raise ValueError("Gibbs fit or a derivative outside tolerance")
    target = Path(__file__).resolve().parents[1] / "assets" / "OxidePotentials.bin"
    target.write_bytes(coefficients.astype("<f8").tobytes())


if __name__ == "__main__":
    generate()
