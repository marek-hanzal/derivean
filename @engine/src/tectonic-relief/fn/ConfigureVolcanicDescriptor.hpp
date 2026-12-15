#pragma once

#include "crustal-tectonics/schema/ColumnMorphologyState.hpp"
#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/fn/SmoothInterpolation.hpp"
#include "tectonic-relief/schema/TectonicColumnDescriptor.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::tectonicRelief {

// Configures a persistent, volume-conserving volcanic edifice strictly from authoritative PlanetaryMorphologyMemory
// (V_edifice = (pi/3) * R^2 * H; Crisp 1984). Never fabricates cones without recorded erupted volcanic volume,
// and locks the summit strictly to the authoritative volcanicVentDirectionUnit (0.0 m offset from POI coordinates).
inline void configureVolcanicEdificeDescriptor(TectonicColumnDescriptor& descriptor,
                                               const simulation::crustalTectonics::ColumnMorphologyState& columnMemory,
                                               bool isActivelyErupting, double minimumNeighborArcRadians,
                                               double columnAreaSquareMeters, double planetRadiusMeters,
                                               const glm::dvec3& columnDirectionUnit, double basaltCompositionFactor,
                                               double volcanicCrustFactor, double& columnUpliftBound,
                                               double& columnDepressionBound, bool& hasAnyVolcanoes,
                                               bool& hasAnyHotVolcanicVents) noexcept {
    const double totalEruptedVolumeCubicMeters = columnMemory.cumulativeVolcanicVolumeCubicMeters;
    const double effectiveDepositMeters =
        columnMemory.cumulativeVolcanicDepositMeters > 0.0
            ? columnMemory.cumulativeVolcanicDepositMeters
            : (columnAreaSquareMeters > 0.0 ? totalEruptedVolumeCubicMeters / columnAreaSquareMeters : 0.0);
    const double retainedEdificeVolumeCubicMeters =
        std::min(totalEruptedVolumeCubicMeters, effectiveDepositMeters * volcanicConduitCatchmentAreaSquareMeters);
    if (!(volcanicCrustFactor > 0.05) ||
        !(retainedEdificeVolumeCubicMeters >= minimumVolcanicEdificeVolumeCubicMeters)) {
        return;
    }

    // Basaltic shields (~6 deg, slope ~0.105) vs intermediate silicate stratovolcanoes (~11 deg, slope ~0.190).
    const double shieldSlopeTangent = 0.105 + 0.085 * (1.0 - std::clamp(basaltCompositionFactor, 0.0, 1.0));
    const double rawHeightMeters = std::cbrt(
        (3.0 * shieldSlopeTangent * shieldSlopeTangent * retainedEdificeVolumeCubicMeters) / std::numbers::pi);
    const double edificeHeightMeters =
        volcanicCrustFactor * std::clamp(rawHeightMeters, 0.0, maximumVolcanicEdificeHeightMeters);
    if (!(edificeHeightMeters > 25.0)) {
        return;
    }

    const double rawConeRadiusMeters = edificeHeightMeters / shieldSlopeTangent;
    const double minimumCellSpacingMeters = minimumNeighborArcRadians * planetRadiusMeters;
    const double maximumAllowedConeRadiusMeters = (0.38 * minimumCellSpacingMeters) / volcanicMoatOuterRatio;
    const double coneRadiusMeters = std::min(rawConeRadiusMeters, maximumAllowedConeRadiusMeters);
    if (!(coneRadiusMeters >= minimumVolcanicConeRadiusMeters)) {
        return;
    }

    const glm::dvec3 storedVent = toDoubleVector3(columnMemory.volcanicVentDirectionUnit);
    descriptor.volcanicVentDirectionUnit =
        glm::length(storedVent) > 0.5 ? glm::normalize(storedVent) : columnDirectionUnit;
    descriptor.volcanicEdificeHeightMeters = edificeHeightMeters;
    descriptor.volcanicConeRadiusMeters = coneRadiusMeters;
    descriptor.volcanicCalderaRadiusMeters = coneRadiusMeters * volcanicCalderaToConeRadiusRatio;
    descriptor.volcanicVentTemperatureKelvin = std::max(0.0, columnMemory.volcanicVentTemperatureKelvin);
    descriptor.cumulativeVolcanicVolumeCubicMeters = totalEruptedVolumeCubicMeters;
    descriptor.isActivelyErupting = isActivelyErupting;

    columnUpliftBound += 1.05 * edificeHeightMeters;
    columnDepressionBound += 0.35 * edificeHeightMeters;
    hasAnyVolcanoes = true;
    if (descriptor.volcanicVentTemperatureKelvin > minimumVolcanicVentIncandescenceKelvin) {
        hasAnyHotVolcanicVents = true;
    }
}

} // namespace derivean::engine::tectonicRelief
