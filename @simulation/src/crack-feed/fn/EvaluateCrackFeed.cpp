#include "crack-feed/fn/EvaluateCrackFeed.hpp"

#include "crack-fill-cooling/fn/CrackFillCoolingProfile.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crackFeed {

std::optional<CrackFeed> evaluateCrackFeed(const CrackFeedGeometry& geometry, double feedKilograms,
    double ageSeconds, const conductiveLayerColumn::ConductiveColumnProperties& properties) noexcept {
    const auto profile = crackFillCooling::makeCrackFillCoolingProfile(
        geometry.apertureMeters, geometry.wallTemperatureKelvin, properties);
    if (!profile || !std::isfinite(feedKilograms) || !std::isfinite(ageSeconds) || ageSeconds < 0.0 ||
        !std::isfinite(geometry.inletLengthMeters) || geometry.inletLengthMeters <= 0.0 ||
        !std::isfinite(geometry.slotLengthMeters) || geometry.slotLengthMeters <= 0.0 ||
        !std::isfinite(geometry.slotWallHeightMeters) || geometry.slotWallHeightMeters <= 0.0 ||
        !std::isfinite(geometry.pressureDropPascals) || geometry.pressureDropPascals < 0.0 ||
        !std::isfinite(geometry.liquidViscosityPascalSeconds) || geometry.liquidViscosityPascalSeconds <= 0.0)
        return std::nullopt;

    const double density = properties.densityKilogramsPerCubicMeter;
    const double massPerMeter = density * geometry.apertureMeters * geometry.slotWallHeightMeters;
    const double slotCapacity = massPerMeter * geometry.slotLengthMeters;
    const double inletMass = massPerMeter * geometry.inletLengthMeters;
    // Cubic law for opposing no-slip walls. Restricted feed takes the pressure drop across the inlet.
    const double openMassRate = massPerMeter * geometry.apertureMeters * geometry.apertureMeters *
        geometry.pressureDropPascals / (12.0 * geometry.liquidViscosityPascalSeconds * geometry.inletLengthMeters);
    const double liquidusEnthalpy = profile->liquidusEnthalpyJoulesPerKilogram;
    if (!std::isfinite(slotCapacity) || slotCapacity <= 0.0 || !std::isfinite(inletMass) || inletMass <= 0.0 ||
        feedKilograms < inletMass || !std::isfinite(openMassRate) ||
        !std::isfinite(feedKilograms * liquidusEnthalpy)) return std::nullopt;

    const double inletEnthalpy = crackFillCooling::crackFillSpecificEnthalpy(*profile, ageSeconds);
    CrackFeed result{
        .clearInletApertureMeters = geometry.apertureMeters * crackFillCooling::crackFillLiquidFraction(*profile, inletEnthalpy),
        .inletFreezeSeconds = profile->freezeSeconds,
        .inletMassKilograms = inletMass,
        .remainingFeedKilograms = feedKilograms - inletMass,
        .retainedEnthalpyJoules = inletMass * inletEnthalpy,
        .heatToWallsJoules = inletMass * (liquidusEnthalpy - inletEnthalpy),
    };
    const double deliverable = std::min(result.remainingFeedKilograms, slotCapacity);
    // Canonical midpoint rates are independent of the requested age, including for a partial last interval.
    // 64 intervals keep the integrated cubic-law volume within 0.1% of the analytic fixture.
    constexpr int intervalCount = 64;
    const double intervalSeconds = profile->freezeSeconds / intervalCount;
    const double drivenUntil = std::min(ageSeconds, profile->freezeSeconds);
    for (int interval = 0; interval < intervalCount && result.deliveredKilograms < deliverable; ++interval) {
        const double startSeconds = interval * intervalSeconds;
        if (startSeconds >= drivenUntil) break;
        const double midpointSeconds = startSeconds + intervalSeconds / 2.0;
        const double midpointEnthalpy = crackFillCooling::crackFillSpecificEnthalpy(*profile, midpointSeconds);
        const double openingFraction = crackFillCooling::crackFillLiquidFraction(*profile, midpointEnthalpy);
        const double rate = openMassRate * openingFraction * openingFraction * openingFraction;
        const double duration = std::min(intervalSeconds, drivenUntil - startSeconds);
        const double mass = std::min(deliverable - result.deliveredKilograms, rate * duration);
        if (mass <= 0.0) continue;

        const double placementSeconds = startSeconds + (mass / rate) / 2.0;
        const double specificEnthalpy = crackFillCooling::crackFillSpecificEnthalpy(*profile, ageSeconds - placementSeconds);
        result.deliveredKilograms += mass;
        result.deliveredLiquidKilograms += mass * crackFillCooling::crackFillLiquidFraction(*profile, specificEnthalpy);
        result.retainedEnthalpyJoules += mass * specificEnthalpy;
        result.heatToWallsJoules += mass * (liquidusEnthalpy - specificEnthalpy);
    }
    result.remainingFeedKilograms -= result.deliveredKilograms;
    result.reachedMeters = result.deliveredKilograms / massPerMeter;
    // Constant-head pressure work is dissipated into the controlled bath in addition to the conducted heat.
    result.driveWorkJoules = result.deliveredKilograms / density * geometry.pressureDropPascals;
    if (!std::isfinite(result.retainedEnthalpyJoules) || !std::isfinite(result.heatToWallsJoules) ||
        !std::isfinite(result.driveWorkJoules)) return std::nullopt;
    return result;
}

} // namespace derivean::simulation::crackFeed
