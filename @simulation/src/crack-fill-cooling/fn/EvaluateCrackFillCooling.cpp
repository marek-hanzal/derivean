#include "crack-fill-cooling/fn/EvaluateCrackFillCooling.hpp"

#include "cooling-channel/fn/CoolingChannelThermodynamics.hpp"
#include "phase-change/fn/PhaseThermodynamics.hpp"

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
    const auto& phase = properties.material.phase;
    const double heatCapacity = properties.material.specificHeatCapacityJoulesPerKilogramKelvin;
    const double density = properties.densityKilogramsPerCubicMeter;
    const double conductivity = properties.conductivityWattsPerMeterKelvin;
    if (!std::isfinite(apertureMeters) || apertureMeters <= 0.0 ||
        !std::isfinite(feedKilograms) || feedKilograms < 0.0 ||
        !std::isfinite(secondsAfterPlacement) || secondsAfterPlacement < 0.0 ||
        !std::isfinite(heatCapacity) || heatCapacity <= 0.0 || !std::isfinite(density) || density <= 0.0 ||
        !std::isfinite(conductivity) || conductivity <= 0.0 || !std::isfinite(phase.solidusKelvin) ||
        !std::isfinite(phase.liquidusKelvin) || phase.solidusKelvin <= 0.0 || phase.liquidusKelvin <= phase.solidusKelvin ||
        !std::isfinite(phase.fusionEnthalpyJoulesPerKilogram) || phase.fusionEnthalpyJoulesPerKilogram < 0.0 ||
        std::ranges::any_of(faces, [&](const CrackFillFace& face) {
            return !std::isfinite(face.areaSquareMeters) || face.areaSquareMeters <= 0.0 ||
                !std::isfinite(face.wallTemperatureKelvin) || face.wallTemperatureKelvin <= 0.0 ||
                face.wallTemperatureKelvin >= phase.solidusKelvin;
        })) return std::nullopt;

    const double capacity = crackFillCapacityKilograms(faces, apertureMeters, density);
    if (!std::isfinite(capacity) || capacity <= 0.0) return std::nullopt;
    const double placedKilograms = std::min(capacity, feedKilograms);
    const double fillFraction = placedKilograms / capacity;
    const double mushyHeatCapacity = heatCapacity *
        (1.0 + phaseChange::computeLatentEnthalpySlopeRatio(heatCapacity, phase));
    const double conductancePerMass = 4.0 * conductivity / (density * apertureMeters * apertureMeters);
    const double initialSpecificEnthalpy = coolingChannel::specificLiquidEnthalpy(phase.liquidusKelvin, properties.material);
    if (!std::isfinite(mushyHeatCapacity) || !std::isfinite(conductancePerMass) || conductancePerMass <= 0.0 ||
        !std::isfinite(initialSpecificEnthalpy * placedKilograms)) return std::nullopt;

    CrackFillCooling result;
    result.feedRemainingKilograms = feedKilograms - placedKilograms;
    result.bondedAreasSquareMeters.reserve(faces.size());
    for (const auto& face : faces) {
        const double filledArea = fillFraction * face.areaSquareMeters;
        const double mass = density * apertureMeters * filledArea;
        const double solidusAboveWall = phase.solidusKelvin - face.wallTemperatureKelvin;
        const double liquidusAboveWall = phase.liquidusKelvin - face.wallTemperatureKelvin;
        const double freezeSeconds = mushyHeatCapacity / conductancePerMass * std::log(liquidusAboveWall / solidusAboveWall);
        if (!std::isfinite(freezeSeconds)) return std::nullopt;
        const bool frozen = secondsAfterPlacement >= freezeSeconds;
        const double temperature = face.wallTemperatureKelvin + (frozen ?
            solidusAboveWall * std::exp(-(secondsAfterPlacement - freezeSeconds) * conductancePerMass / heatCapacity) :
            liquidusAboveWall * std::exp(-secondsAfterPlacement * conductancePerMass / mushyHeatCapacity));
        const double liquidMass = frozen ? 0.0 : mass * phaseChange::computeMeltFraction(temperature, phase);
        result.liquidMassKilograms += liquidMass;
        result.solidMassKilograms += mass - liquidMass;
        result.fillEnthalpyJoules += mass * (frozen ? heatCapacity : mushyHeatCapacity) *
            (temperature - phase.solidusKelvin);
        result.bondedAreasSquareMeters.push_back(frozen ? filledArea : 0.0);
        if (mass > 0.0) result.lastFreezeSeconds = std::max(result.lastFreezeSeconds, freezeSeconds);
    }
    result.heatToWallsJoules = placedKilograms * initialSpecificEnthalpy - result.fillEnthalpyJoules;
    return result;
}

} // namespace derivean::simulation::crackFillCooling
