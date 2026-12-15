#pragma once

#include "crustal-tectonics/schema/TectonicColumnDiagnostics.hpp"
#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/fn/MeasureColumnNeighborhood.hpp"
#include "tectonic-relief/schema/TectonicColumnDescriptor.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::tectonicRelief {

inline void configureVolcanicEdificeDescriptor(
    TectonicColumnDescriptor& descriptor, const simulation::crustalTectonics::TectonicColumnDiagnostics& diagnostic,
    const ColumnNeighborhoodMetrics& neighborhood, std::uint32_t columnIndex, double planetRadiusMeters,
    const glm::dvec3& normalUnit, const glm::dvec3& eastUnit, const glm::dvec3& northUnit, double columnElevationMeters,
    double temperatureKelvin, double volcanicCrustFactor, std::uint64_t detailSeed, double& columnUpliftBound,
    double& columnDepressionBound, bool& hasAnyActiveVolcanoes) noexcept {
    const bool activelyErupting = diagnostic.volcanicEruptionRateMetersPerSecond > 0.0;
    const bool localVolcanicProminence = !activelyErupting &&
                                         diagnostic.faultRegime != simulation::crustalTectonics::FaultRegime::normal &&
                                         columnElevationMeters > neighborhood.neighborMaximumElevationMeters + 550.0 &&
                                         (temperatureKelvin > neighborhood.neighborMeanTemperatureKelvin + 25.0 ||
                                          diagnostic.convectiveHeatFluxWattsPerSquareMeter > 0.12);
    if (!activelyErupting && !localVolcanicProminence) {
        return;
    }

    const double eruptionScale =
        computeLogarithmicRateScale(diagnostic.volcanicEruptionRateMetersPerSecond, 1.0e-15, 4.0);
    const double volcanicStrength =
        activelyErupting
            ? std::clamp(0.50 + 0.50 * eruptionScale, 0.50, 1.0)
            : std::clamp((columnElevationMeters - neighborhood.neighborMaximumElevationMeters) / 2400.0, 0.28, 0.72);
    const double maximumCellSpacingMeters = neighborhood.minimumNeighborArcRadians * planetRadiusMeters;
    const double maximumAllowedConeRadius = (0.28 * maximumCellSpacingMeters) / volcanicMoatOuterRatio;
    const double coneRadiusMeters = std::min(9'000.0 + 7'500.0 * volcanicStrength, maximumAllowedConeRadius);
    if (!(coneRadiusMeters > 600.0)) {
        return;
    }

    const double ventAzimuth = 2.0 * std::numbers::pi * hashColumnUnitFraction(detailSeed, columnIndex, 0x303ULL);
    const double ventOffsetFraction = 0.09 + 0.06 * hashColumnUnitFraction(detailSeed, columnIndex, 0x404ULL);
    const double ventOffsetRadians = ventOffsetFraction * neighborhood.minimumNeighborArcRadians;
    const glm::dvec3 offsetDirection = std::cos(ventAzimuth) * eastUnit + std::sin(ventAzimuth) * northUnit;
    descriptor.volcanicVentDirectionUnit =
        glm::normalize(normalUnit * std::cos(ventOffsetRadians) + offsetDirection * std::sin(ventOffsetRadians));
    descriptor.volcanicConeRadiusMeters = coneRadiusMeters;
    descriptor.volcanicCalderaRadiusMeters = coneRadiusMeters * volcanicCalderaToConeRadiusRatio;
    descriptor.volcanicEdificeHeightMeters = volcanicCrustFactor * (850.0 + 1'550.0 * volcanicStrength);
    descriptor.volcanicEruptionIntensity = activelyErupting ? (volcanicCrustFactor * volcanicStrength) : 0.0;
    columnUpliftBound += 1.15 * descriptor.volcanicEdificeHeightMeters;
    columnDepressionBound += 0.45 * descriptor.volcanicEdificeHeightMeters;
    if (descriptor.volcanicEruptionIntensity > 0.0) {
        hasAnyActiveVolcanoes = true;
    }
}

} // namespace derivean::engine::tectonicRelief
