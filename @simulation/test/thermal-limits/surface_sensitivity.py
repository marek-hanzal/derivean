"""Reproduce the conditional estimates in docs/thermal-limits.md with Python's standard library.

Table locators and assumptions are in docs/credits.md, Surface limits.
These are independent inventory scales. No interface to the game or elapsed time.
"""

from math import expm1, log1p, pi, sqrt

standard_pressure_pascals = 100_000
gas_constant_joules_per_mole_kelvin = 8.314462618
gravity_constant_cubic_meters_per_kilogram_second_squared = 6.67430e-11
planet_mass_kilograms = 5.97217e24
iron_kilograms_per_mole = 55.845e-3
silicate_kilograms_per_mole = (2 * 24.305 + 28.085 + 4 * 15.999) * 1e-3

# NIST-JANAF Fe-008, Mg-030, O-012, Fe-007. Enthalpies in kJ/mol.
# T (K), log10 Kf for Fe(g), silicate and SiO, condensed H(T)-H(298.15 K) for iron and silicate,
# formation H(T) for Fe(g), silicate and SiO. Mg(g) and O2 are the elements' references.
samples = (
    (2300, -2.168, 24.418, 6.141, 95.050, 429.175, 366.822, -2369.298, -167.236),
    (2400, -1.822, 22.179, 5.983, 99.653, 449.676, 364.641, -2363.384, -168.132),
    (2500, -1.505, 20.124, 5.836, 104.255, 470.178, 362.490, -2357.515, -169.035),
)


def report_shell(mass_kilograms, mean_density_floor, pressure_pascals, condensed, conversion):
    radius_ceiling = (3 * mass_kilograms / (4 * pi * mean_density_floor)) ** (1 / 3)
    pressure_scale = gravity_constant_cubic_meters_per_kilogram_second_squared * mass_kilograms**2 / (
        8 * pi * radius_ceiling**4
    )
    ratio = pressure_pascals / pressure_scale
    if not 0 < ratio < 1:
        raise ValueError(f"thin shell unavailable for pressure ratio {ratio}")
    fraction = ratio / (1 + sqrt(1 - ratio))
    # Independent solution for uniform density at the assumed minimum mean density.
    uniform = -expm1(1.5 * log1p(-ratio / 3))
    if not 0 < uniform <= fraction:
        raise ArithmeticError(f"uniform mass fraction {uniform} outside (0, {fraction}]")
    mass = mass_kilograms * fraction
    print(
        f"  {mean_density_floor} kg/m^3, {pressure_pascals:.3f} Pa, M={mass_kilograms:.6g} kg:"
        f" uniform center {3 * pressure_scale / 1e9:.3f} GPa, fraction <= {fraction:.7g}, mass <= {mass:.7g} kg,"
        f" condensed {mass * condensed:.7g} J, conversion {mass * conversion:.7g} J"
    )


def report_sensitivity(iron_fraction):
    iron_moles = iron_fraction / iron_kilograms_per_mole
    silicate_moles = (1 - iron_fraction) / silicate_kilograms_per_mole
    increments = {}
    for (temperature, iron_logarithm, silicate_logarithm, monoxide_logarithm, iron_increment,
         silicate_increment, iron_formation, silicate_formation, monoxide_formation) in samples:
        iron_pressure = standard_pressure_pascals * 10**iron_logarithm
        # One restricted comparison for pure Mg2SiO4. No fit or extrapolation between rows.
        silicate_pressure = standard_pressure_pascals * 4.5 * (
            10 ** (monoxide_logarithm - silicate_logarithm) / (4 * 1.5**1.5)
        ) ** (1 / 4.5)
        condensed = 1000 * (iron_moles * iron_increment + silicate_moles * silicate_increment)
        increments[temperature] = condensed
        enthalpy = 1000 * (iron_moles * iron_formation + silicate_moles * (monoxide_formation - silicate_formation))
        conversion = enthalpy - (iron_moles + 4.5 * silicate_moles) * gas_constant_joules_per_mole_kelvin * temperature
        print(
            f"{temperature} K, Fe {iron_fraction:.0%}: pure scales {iron_pressure:.3f} / {silicate_pressure:.3f} Pa,"
            f" condensed rise {condensed:.3f} J/kg, conversion {enthalpy:.3f} J/kg (H), {conversion:.3f} J/kg (U)"
        )
        report_shell(planet_mass_kilograms, 2000, iron_pressure + silicate_pressure, condensed, conversion)
        if temperature == 2400:
            for density_floor in (2000, 3000, 5000, 7000):
                report_shell(planet_mass_kilograms, density_floor, standard_pressure_pascals, condensed, conversion)
            report_shell(0.9 * planet_mass_kilograms, 2000, standard_pressure_pascals, condensed, conversion)
    print(f"Fe {iron_fraction:.0%}, 2400 to 2500 K at 1 bar: {increments[2500] - increments[2400]:.3f} J/kg")


if __name__ == "__main__":
    report_sensitivity(0.30)
    report_sensitivity(0.31)
