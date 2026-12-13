"""Reconstruct the two moving rock boundaries from exact stocks, independently of the probe's relief profile."""

import math

from verify_faults import seconds
from verify_planet_material_mcp import (CORE_RADIUS_METERS, GRAVITATIONAL_CONSTANT, PLANET_MASS_KILOGRAMS,
                                        RADIUS_METERS, TOP_SILICATE_PLANE, balance_counts, signed_count)

BASE_RADIUS = RADIUS_METERS * 63 / 64
COMPENSATION_RADIUS = RADIUS_METERS * 15 / 16
# Dziewonski & Anderson (1981), PREM Table I. Only the ratio of midpoint densities in g/cm³
# is borrowed. The same silicate mass fills all four reference shells (three at one density).
DENSITY_RATIO = (2.6910 + 0.6924 * 127 / 128) / (7.1089 - 3.8045 * 123 / 128)
SURFACE_VOLUME = 4 * math.pi / 3 * (RADIUS_METERS**3 - BASE_RADIUS**3)
DEEP_VOLUME = 4 * math.pi / 3 * (BASE_RADIUS**3 - CORE_RADIUS_METERS**3)
# Wang et al. (2018), table 3. Use the nominal 67.5% silicate share of the reference planet.
BASAL_DENSITY = 0.675 * PLANET_MASS_KILOGRAMS / (DEEP_VOLUME + DENSITY_RATIO * SURFACE_VOLUME)
SURFACE_DENSITY = DENSITY_RATIO * BASAL_DENSITY
# Seager et al. (2007), equations 1–2. The outer shell contributes no gravity at the base.
SURFACE_GRAVITY = GRAVITATIONAL_CONSTANT * PLANET_MASS_KILOGRAMS / RADIUS_METERS**2
BASAL_GRAVITY = GRAVITATIONAL_CONSTANT * (PLANET_MASS_KILOGRAMS - SURFACE_VOLUME * SURFACE_DENSITY) / BASE_RADIUS**2
COUNTS_PER_KILOGRAM = 2**50


def check(site, quantity, actual, expected, scale):
    # Allow binary64 rounding in the independently normalized densities, powers and inversions.
    # Use the input scale when opposite terms cancel, including the small density contrast.
    tolerance = 32 * math.ulp(scale)
    assert math.isfinite(tolerance) and abs(actual - expected) <= tolerance, (
        site, quantity, actual, expected, tolerance)


def displacement(radius, solid_angle, volume):
    # Invert the sector integral of r² dr (Hemingway & Matsuyama 2017, equation 9).
    # Subtracting two rounded planet radii would lose small accepted transfers.
    return radius * math.expm1(math.log1p(3 * volume / (solid_angle * radius**3)) / 3)


def verify_shape(site, solid_angle, surface_counts, basal_counts, height, base, pressure):
    upper = surface_counts / COUNTS_PER_KILOGRAM / SURFACE_DENSITY
    lower = basal_counts / COUNTS_PER_KILOGRAM / BASAL_DENSITY
    expected_height = displacement(RADIUS_METERS, solid_angle, upper + lower)
    expected_base = displacement(BASE_RADIUS, solid_angle, lower)
    uncompensated = displacement(RADIUS_METERS, solid_angle, upper)
    scale = max(abs(uncompensated), abs(expected_base), abs(expected_height))
    check(site, "surface m", height, expected_height, scale)
    check(site, "base m", base, expected_base, abs(expected_base))
    # Hemingway & Matsuyama (2017), section 2.3. Small relief, outward positive at both
    # interfaces. Only the raw hydrostatic anomaly is measured on the common sphere.
    expected_pressure = math.fsum((SURFACE_DENSITY * SURFACE_GRAVITY * expected_height,
                                   (BASAL_DENSITY - SURFACE_DENSITY) * BASAL_GRAVITY * expected_base))
    check(site, "pressure Pa", pressure, expected_pressure, scale * BASAL_DENSITY * SURFACE_GRAVITY)
    return uncompensated, scale


def stocks(column):
    return tuple(balance_counts(cell["volume"]["materialProfile"]["portions"][0])[0] for cell in column)


def counts(flow, field):
    return [signed_count(value) for value in flow[field]]


def verify_flow(site, cell, change, layer, name, other):
    flow = cell["volume"]["mantleFlow"]
    assert flow["cellIndex"] == cell["cellIndex"] and flow["silicateLayer"] == layer, site
    assert flow["resolvedTransportApplied"] and flow["massFractionBits"] == change["massFractionBits"] == 50
    duration = seconds(cell["observedClock"]) - seconds(flow["start"])
    assert flow["durationSeconds"] == change["durationSeconds"] == duration > 0, (site, duration, "s")
    assert flow["openingHeightMeters"] == change["openingSurfaceHeightMeters"], site
    assert flow["openingBasalDisplacementMeters"] == change["openingBasalDisplacementMeters"], site
    assert math.isfinite(change["openingDynamicSupportMeters"]), site
    assert math.isfinite(change["openingUpperSupportMeters"]), site
    sheet = counts(flow, "outwardSheetMassCounts")
    assert len(sheet) == 4, site
    if layer == 3:
        assert signed_count(change["sheetMassGainCounts"]) == -sum(sheet), (site, sheet)
    else:
        assert sheet == [0] * 4, site
    outward = counts(flow, "outwardMassCounts")
    mobile = counts(flow, "outward" + name.capitalize() + "MassCounts")
    assert len(outward) == 6 and len(mobile) == 4 and counts(flow, "outward" + other + "MassCounts") == [0] * 4
    gain = signed_count(change[name + "MassGainCounts"])
    magma = signed_count(change["magmaMassGainCounts"])
    radial = magma if layer == 3 else -magma
    assert gain == signed_count(flow["massGainCounts"]) == -sum(outward) == radial - sum(mobile), (
        site, layer, gain, outward, mobile, radial, "mass counts")
    assert flow["massGainKilograms"] == change[name + "MassGainKilograms"] == gain / COUNTS_PER_KILOGRAM, site
    assert flow["outwardMassKilograms"] == [value / COUNTS_PER_KILOGRAM for value in outward], site
    return gain


def verify_column(column, initial, anchor, opening):
    surface, basal = column
    site = surface["cellIndex"], surface["observedClock"]
    area = surface["areaSquareMeters"]
    assert area == basal["areaSquareMeters"] == initial[0]["areaSquareMeters"] > 0, site
    solid_angle = area / RADIUS_METERS**2
    relief = surface["volume"]["relief"]
    assert basal["volume"]["relief"] == relief and relief["compensationRadiusMeters"] == COMPENSATION_RADIUS, site
    height, base = relief["surfaceHeightMeters"], relief["basalDisplacementMeters"]
    thickness = RADIUS_METERS - BASE_RADIUS + height - base
    check(site, "thickness m", relief["thicknessMeters"], thickness, thickness)
    for cell, name, plane, density in ((surface, "surface", TOP_SILICATE_PLANE, SURFACE_DENSITY),
                                       (basal, "basal", TOP_SILICATE_PLANE - 1, BASAL_DENSITY)):
        volume = cell["volume"]
        profile = volume["materialProfile"]
        portion, = profile["portions"]
        assert portion["material"] == "silicate" and profile["ownerAddress"]["root"][2] == plane, site
        assert profile["ownerAddress"] == portion["originAddress"] == volume["address"], site
        assert volume["surfaceHeightMeters"] == cell["surfaceHeightMeters"] == height, site
        check(site, name + " density kg/m³", relief[name + "DensityKilogramsPerCubicMeter"], density, density)
        check(site, name + " stock kg/m³", profile["densityKilogramsPerCubicMeter"], density, density)

    current = stocks(column)
    upper, lower = (now - start for now, start in zip(current, stocks(initial), strict=True))
    uncompensated, scale = verify_shape(site, solid_angle, upper, lower, height, base, relief["pressureAnomalyPascals"])
    check(site, "uncompensated m", relief["uncompensatedHeightMeters"], uncompensated, scale)
    if seconds(surface["observedClock"]) == 0:
        assert "change" not in relief and all("mantleFlow" not in cell["volume"] for cell in column), site
        return

    change = relief["change"]
    surface_gain = verify_flow(site, surface, change, 3, "surface", "Basal")
    basal_gain = verify_flow(site, basal, change, 2, "basal", "Surface")
    start = surface["volume"]["mantleFlow"]["start"]
    assert start == basal["volume"]["mantleFlow"]["start"] and seconds(start) == anchor, (site, start, anchor)
    opening_height = change["openingSurfaceHeightMeters"]
    opening_base = change["openingBasalDisplacementMeters"]
    opening_pressure = change["openingPressureAnomalyPascals"]
    verify_shape(site, solid_angle, upper - surface_gain, lower - basal_gain, opening_height, opening_base,
                 opening_pressure)
    if opening is not None:
        before = opening[0]["volume"]["relief"]
        assert (opening_height, opening_base, opening_pressure) == (
            before["surfaceHeightMeters"], before["basalDisplacementMeters"], before["pressureAnomalyPascals"]), site
        assert stocks(opening) == (current[0] - surface_gain, current[1] - basal_gain), (site, "opening mass counts")

    radius = RADIUS_METERS + opening_height
    rise = displacement(radius, solid_angle, surface_gain / COUNTS_PER_KILOGRAM / SURFACE_DENSITY)
    adjustment = displacement(radius + rise, solid_angle, basal_gain / COUNTS_PER_KILOGRAM / BASAL_DENSITY)
    check(site, "upper gain m", change["surfaceHeightGainMeters"], rise, abs(rise))
    check(site, "basal gain m", change["basalHeightGainMeters"], adjustment, abs(adjustment))
    combined = math.fsum((opening_height, change["surfaceHeightGainMeters"], change["basalHeightGainMeters"]))
    check(site, "combined height m", combined, height, max(scale, abs(opening_height), abs(rise), abs(adjustment)))

    sheet = signed_count(change["sheetMassGainCounts"])
    magma = signed_count(change["magmaMassGainCounts"])
    upper_adjustment = surface_gain - magma - sheet
    compensation = basal_gain + magma + sheet
    assert signed_count(change["upperAdjustmentMassGainCounts"]) == upper_adjustment, site
    assert signed_count(change["compensationMassGainCounts"]) == compensation, site
    exchanged = sheet / COUNTS_PER_KILOGRAM
    upper_volume = exchanged / SURFACE_DENSITY
    lower_volume = exchanged / BASAL_DENSITY
    sheet_rise = displacement(radius, solid_angle, upper_volume - lower_volume)
    upper_rise = displacement(radius + sheet_rise, solid_angle,
                              upper_adjustment / COUNTS_PER_KILOGRAM / SURFACE_DENSITY)
    lower_rise = displacement(radius + sheet_rise + upper_rise, solid_angle,
                              compensation / COUNTS_PER_KILOGRAM / BASAL_DENSITY)
    check(site, "connected sheet m", change["sheetHeightGainMeters"], sheet_rise,
          abs(displacement(radius, solid_angle, upper_volume)))
    check(site, "upper adjustment m", change["upperAdjustmentHeightGainMeters"], upper_rise, abs(upper_rise))
    check(site, "basal compensation m", change["compensationHeightGainMeters"], lower_rise, abs(lower_rise))
    magma_mass = magma / COUNTS_PER_KILOGRAM
    magma_volume = magma_mass / SURFACE_DENSITY - magma_mass / BASAL_DENSITY
    magma_rise = displacement(radius + sheet_rise + upper_rise + lower_rise, solid_angle, magma_volume)
    magma_scale = abs(displacement(radius, solid_angle, magma_mass / SURFACE_DENSITY))
    check(site, "magma m", change["magmaHeightGainMeters"], magma_rise, magma_scale)
    check(site, "processes m", math.fsum((sheet_rise, upper_rise, lower_rise, magma_rise)),
          math.fsum((rise, adjustment)), max(abs(displacement(radius, solid_angle, upper_volume)), magma_scale,
                                            abs(upper_rise), abs(lower_rise), abs(rise), abs(adjustment)))
