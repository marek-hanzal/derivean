"""Check the local mechanical response independently of the flow sampled at the opening of a tick."""

import math

from verify_planet_material_mcp import CORE_DEPTH_METERS, require_match

SUPPORT_DURATION_SECONDS = 100_000 * 31_557_600
INTACT_SHEAR_MODULUS_PASCALS = 29.2e9
DISCONNECTION_MELT_FRACTION = 0.4


def expected_strength(thermal, pressure):
    # Mantle convection in docs/architecture.md. Use a logistic solid weight and
    # natural logs for the Bower interpolation with the Huang liquid endpoint.
    melt = thermal["meltMassFraction"]
    solid_weight = 1 / (1 + math.exp(2 * (melt - 0.4) / 0.15))
    temperature = thermal["temperatureKelvin"]
    solidus = thermal["solidusKelvin"]
    cold_correction = 18.43 * max(0, solidus - temperature) / (2 * (solidus + temperature))
    viscosity = 0.01 * math.exp(solid_weight * (math.log(1e23) + cold_correction))

    # Schultz (1994), Table 1, and Foley & Becker (2009), §2.1, in docs/credits.md.
    # Monteux et al. (2016), §3.1 motivates the melt scale only. The connected
    # fraction and 100 MPa per 6.5 GPa of overburden are game assumptions.
    connected = max(0, DISCONNECTION_MELT_FRACTION - melt) / DISCONNECTION_MELT_FRACTION
    modulus = INTACT_SHEAR_MODULUS_PASCALS * connected
    shear = connected * min(100e6, 2.5e6 + pressure / 65)
    # Head et al. (2019), equation 7, at fixed strain.
    retained = math.exp(-SUPPORT_DURATION_SECONDS * modulus / viscosity)
    return {
        "dynamicViscosityPascalSeconds": viscosity,
        "shearModulusPascals": modulus,
        "tensileStrengthPascals": connected * 1.1e6,
        "shearStrengthPascals": shear,
        "retainedShearModulusPascals": modulus * retained,
        "retainedShearStrengthPascals": shear * retained,
    }


def verify_strength(volume, probe):
    depth = volume["depthMeters"]
    thickness = volume["shellThicknessMeters"]
    assert type(thickness) in (int, float) and 0 <= thickness <= CORE_DEPTH_METERS + volume["surfaceHeightMeters"], (
        depth, thickness, "m of connected silicate")
    assert volume["supportDurationSeconds"] == SUPPORT_DURATION_SECONDS, (depth, volume["supportDurationSeconds"], "s")
    strength = volume.get("silicateStrength")
    if probe is not None:
        assert probe["supportDurationSeconds"] == SUPPORT_DURATION_SECONDS
        assert probe["shellThicknessMeters"] == thickness, (depth, probe["shellThicknessMeters"], thickness, "m")
        assert probe.get("silicateStrength") == strength, (depth, probe.get("silicateStrength"), strength)

    thermal = volume["materialProfile"].get("silicate")
    if thermal is None:
        assert strength is None, (depth, strength)
        return
    pressure = volume["hydrostatics"]["pressurePascals"]
    expected = expected_strength(thermal, pressure)
    assert isinstance(strength, dict) and strength.keys() == expected.keys(), (depth, strength, expected.keys())
    initial_values = {
        "retainedShearModulusPascals": expected["shearModulusPascals"],
        "retainedShearStrengthPascals": expected["shearStrengthPascals"],
    }
    for name, value in expected.items():
        actual = strength[name]
        assert type(actual) in (int, float) and math.isfinite(actual) and actual >= 0, (depth, name, actual)
        if name in initial_values:
            # Up to ~745 e-folds amplify log-viscosity roundoff. One subnormal
            # step also covers rounding at the boundary of exponential underflow.
            tolerance = math.ulp(0.0) * initial_values[name]
            assert math.isclose(actual, value, rel_tol=5e-11, abs_tol=tolerance), (
                depth, pressure, thermal, name, actual, value, "Pa", "5e-11 relative or", tolerance, "Pa")
        else:
            require_match(f"{name} at {depth} m, {pressure} Pa and {thermal}", actual, value)
