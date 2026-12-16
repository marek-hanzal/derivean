#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

[[nodiscard]] inline glm::vec3 toFloatVector3(const core::Vector3Double& vector) noexcept {
    return {static_cast<float>(vector.coordinateX), static_cast<float>(vector.coordinateY),
            static_cast<float>(vector.coordinateZ)};
}

[[nodiscard]] inline std::vector<std::uint32_t> collectExpandedVoronoiNeighborhood(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const std::uint32_t> touchedVoronoiCells) {
    std::vector<std::uint32_t> candidates;
    candidates.reserve(touchedVoronoiCells.size() * 7U);
    for (const std::uint32_t cellIndex : touchedVoronoiCells) {
        if (cellIndex >= surfaceGrid.totalCellCount) {
            continue;
        }
        candidates.push_back(cellIndex);
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = surfaceGrid.cellNeighborIndices[cellIndex][slot];
            if (neighborIndex < surfaceGrid.totalCellCount) {
                candidates.push_back(neighborIndex);
            }
        }
    }
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
    return candidates;
}

// Continuous permeability-weighted conduit center on the unit sphere (zero discrete threshold cliff, identical across
// Stage A, Stage B, and FocusActiveFluidConduits).
[[nodiscard]] inline core::Vector3Double computePermeabilityWeightedConduitDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellIndex) noexcept {
    if (cellIndex >= surfaceGrid.totalCellCount) {
        return {1.0, 0.0, 0.0};
    }
    const core::Vector3Double cellDirection = surfaceGrid.cellDirections[cellIndex];
    if (crustalSurface == nullptr || crustalSurface->cellCount != surfaceGrid.totalCellCount) {
        return cellDirection;
    }

    const auto evaluatePermeabilityWeight = [&](std::uint32_t index) noexcept -> double {
        double damage = 0.0;
        if (index < crustalSurface->plasticDamage.size() && std::isfinite(crustalSurface->plasticDamage[index])) {
            damage = std::clamp(static_cast<double>(crustalSurface->plasticDamage[index]), 0.0, 1.0);
        }
        double strainRate = 0.0;
        if (index < crustalSurface->strainRateInvariantPerSecond.size() &&
            std::isfinite(crustalSurface->strainRateInvariantPerSecond[index])) {
            strainRate = std::max(static_cast<double>(crustalSurface->strainRateInvariantPerSecond[index]), 0.0);
        }
        const double normalizedStrain = strainRate / (strainRate + referenceTectonicStrainRatePerSecond);
        return 1.0 + 1.8 * damage + 1.6 * normalizedStrain;
    };

    const double centerWeight = evaluatePermeabilityWeight(cellIndex);
    core::Vector3Double offsetSum{0.0, 0.0, 0.0};
    double excessWeightSum = 0.0;
    const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = surfaceGrid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex >= surfaceGrid.totalCellCount) {
            continue;
        }
        const double neighborWeight = evaluatePermeabilityWeight(neighborIndex);
        const double excessWeight = std::max(0.0, neighborWeight - centerWeight);
        if (excessWeight > 0.0) {
            const core::Vector3Double delta =
                core::subtractVectors(surfaceGrid.cellDirections[neighborIndex], cellDirection);
            offsetSum = core::addVectors(offsetSum, core::scaleVector(delta, excessWeight));
            excessWeightSum += excessWeight;
        }
    }
    if (!(excessWeightSum > 0.0)) {
        return cellDirection;
    }
    const double shiftScale = 0.22 / (excessWeightSum + centerWeight + 2.0);
    const core::Vector3Double shifted = core::addVectors(cellDirection, core::scaleVector(offsetSum, shiftScale));
    const double shiftedLength = core::computeVectorLength(shifted);
    return shiftedLength > 1.0e-12 ? core::scaleVector(shifted, 1.0 / shiftedLength) : cellDirection;
}

[[nodiscard]] inline double computeTargetEdificeSlopeFromViscosity(double viscosityPascalSeconds) noexcept {
    const double safeViscosity = std::max(viscosityPascalSeconds, 1.0e-3);
    const double logViscosityFactor = std::clamp((std::log10(safeViscosity) - 2.0) / 4.0, 0.0, 1.0);
    return 0.28 + 0.30 * logViscosityFactor;
}

// Smoothly separates localized sub-cell constructible fluid edifice volume from deep merged regional flood plateaus
// (C-infinity smooth saturation at the isostatic edifice height/radius envelope; total volume V_plateau + V_localized
// equals V_total identically).
[[nodiscard]] inline double computeConstructibleLocalizedFluidVolumeCubicMeters(
    double totalFluidThicknessMeters, double cellAreaSquareMeters, double viscosityPascalSeconds) noexcept {
    if (!(totalFluidThicknessMeters > 1.0e-4) || !(cellAreaSquareMeters > 1.0)) {
        return 0.0;
    }
    const double totalVolumeCubicMeters = totalFluidThicknessMeters * cellAreaSquareMeters;
    const double targetSlope = computeTargetEdificeSlopeFromViscosity(viscosityPascalSeconds);
    constexpr double maximumEdificeRadiusMeters = 10'500.0;
    constexpr double maximumEdificeHeightMeters = 3'000.0;
    const double effectiveRadiusCapMeters =
        std::min(maximumEdificeRadiusMeters, maximumEdificeHeightMeters / targetSlope);
    const double maximumConstructibleVolume = std::numbers::pi * 0.24 * targetSlope * effectiveRadiusCapMeters *
                                              effectiveRadiusCapMeters * effectiveRadiusCapMeters;
    return maximumConstructibleVolume * std::tanh(totalVolumeCubicMeters / std::max(maximumConstructibleVolume, 1.0));
}

[[nodiscard]] inline float computeLocalizedFluidMeanThicknessMeters(float totalFluidThicknessMeters,
                                                                    double planetRadiusSquared,
                                                                    double cellSolidAngleSteradians,
                                                                    float viscosityPascalSeconds) noexcept {
    const double area = planetRadiusSquared * cellSolidAngleSteradians;
    if (!(area > 1.0) || !(totalFluidThicknessMeters > 1.0e-4f)) {
        return 0.0f;
    }
    const double localizedVolume = computeConstructibleLocalizedFluidVolumeCubicMeters(
        static_cast<double>(totalFluidThicknessMeters), area, static_cast<double>(viscosityPascalSeconds));
    return static_cast<float>(localizedVolume / area);
}

// Turcotte & Schubert (2014) thin-plate flexural wavenumber squared & yield scale for Stage A cells.
inline void computeStageAFlexuralParameters(double crustalThicknessMeters, double competence, double plasticDamage,
                                            double cellSpacingSquaredMeters, float& wavenumberSquaredOut,
                                            float& yieldScaleOut) noexcept {
    const double effectiveElasticThickness =
        std::clamp(0.18 * crustalThicknessMeters * competence * (1.0 - 0.55 * plasticDamage), 750.0, 5'500.0);
    const double youngModulus = referenceLithosphereYoungModulusPascals * competence;
    const double flexuralRigidity =
        (youngModulus * effectiveElasticThickness * effectiveElasticThickness * effectiveElasticThickness) /
        (12.0 * (1.0 - referenceLithospherePoissonRatio * referenceLithospherePoissonRatio));
    const double flexuralWavelength =
        std::clamp(2.0 * std::numbers::pi *
                       std::pow(flexuralRigidity / referenceBuoyancyRestoringGradientNewtonsPerCubicMeter, 0.25),
                   2'800.0, 12'000.0);
    const double wavenumber = (2.0 * std::numbers::pi * std::sqrt(cellSpacingSquaredMeters)) / flexuralWavelength;
    wavenumberSquaredOut = static_cast<float>(wavenumber * wavenumber);
    yieldScaleOut = static_cast<float>(std::clamp(0.18 * effectiveElasticThickness * competence, 90.0, 460.0));
}

} // namespace derivean::engine::regionalCrustCascade
