#include "crack-fill-cooling/fn/EvaluateCrackFillCooling.hpp"

#include "crack-fill-cooling/fn/CrackFillCoolingProfile.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::crackFillCooling {

double crackFillCapacityKilograms(
    std::span<const CrackFillFace> faces, double apertureMeters, double densityKilogramsPerCubicMeter) noexcept {
    const double area = std::accumulate(faces.begin(), faces.end(), 0.0,
        [](double total, const CrackFillFace& face) { return total + face.areaSquareMeters; });
    return densityKilogramsPerCubicMeter * apertureMeters * area;
}

std::optional<CrackFillCooling> evaluateCrackFillCooling(
    std::span<const CrackFillFace> faces, double apertureMeters, double feedKilograms, double secondsAfterPlacement,
    const conductiveLayerColumn::ConductiveColumnProperties& properties) {
    if (!std::isfinite(feedKilograms) || feedKilograms < 0.0 ||
        !std::isfinite(secondsAfterPlacement) || secondsAfterPlacement < 0.0 ||
        std::ranges::any_of(faces, [](const CrackFillFace& face) {
            return !std::isfinite(face.areaSquareMeters) || face.areaSquareMeters <= 0.0;
        })) return std::nullopt;

    const double density = properties.densityKilogramsPerCubicMeter;
    const double capacity = crackFillCapacityKilograms(faces, apertureMeters, density);
    if (!std::isfinite(capacity) || capacity <= 0.0) return std::nullopt;
    const double placedKilograms = std::min(capacity, feedKilograms);
    const double fillFraction = placedKilograms / capacity;

    CrackFillCooling result;
    result.feedRemainingKilograms = feedKilograms - placedKilograms;
    result.bondedAreasSquareMeters.reserve(faces.size());
    for (const auto& face : faces) {
        const auto profile = makeCrackFillCoolingProfile(apertureMeters, face.wallTemperatureKelvin, properties);
        if (!profile) return std::nullopt;

        const double filledArea = fillFraction * face.areaSquareMeters;
        const double mass = density * apertureMeters * filledArea;
        const double specificEnthalpy = crackFillSpecificEnthalpy(*profile, secondsAfterPlacement);
        const double liquidMass = mass * crackFillLiquidFraction(*profile, specificEnthalpy);
        result.liquidMassKilograms += liquidMass;
        result.solidMassKilograms += mass - liquidMass;
        result.fillEnthalpyJoules += mass * specificEnthalpy;
        result.heatToWallsJoules += mass * (profile->liquidusEnthalpyJoulesPerKilogram - specificEnthalpy);
        result.bondedAreasSquareMeters.push_back(secondsAfterPlacement >= profile->freezeSeconds ? filledArea : 0.0);
        if (mass > 0.0) result.lastFreezeSeconds = std::max(result.lastFreezeSeconds, profile->freezeSeconds);
    }
    if (!std::isfinite(result.fillEnthalpyJoules) || !std::isfinite(result.heatToWallsJoules)) return std::nullopt;
    return result;
}

} // namespace derivean::simulation::crackFillCooling
