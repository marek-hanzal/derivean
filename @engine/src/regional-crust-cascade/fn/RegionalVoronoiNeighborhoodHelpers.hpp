#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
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

// Returns true strictly when a cell's surface fluid is physically active/mobile (positive radiative fluid heat flux or
// skin temperature at/above surface-cap EOS solidus). Cold solidified historical rock NEVER re-flows on Stage A/B.
[[nodiscard]] inline bool isRegionalSurfaceFluidMobile(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface,
    const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup, std::uint32_t cellIndex) noexcept {
    if (crustalSurface == nullptr || cellIndex >= crustalSurface->cellCount) {
        return false;
    }
    if (cellIndex < crustalSurface->surfaceFluidHeatFluxWattsPerSquareMeter.size()) {
        const float heatFlux = crustalSurface->surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex];
        if (std::isfinite(heatFlux) && heatFlux > 0.0f) {
            return true;
        }
    }
    if (cellIndex < crustalSurface->surfaceSkinTemperatureKelvin.size()) {
        const float skinKelvin = crustalSurface->surfaceSkinTemperatureKelvin[cellIndex];
        if (std::isfinite(skinKelvin)) {
            double solidusKelvin = 1'200.0;
            const std::uint32_t capLayer = simulation::crustalSurface::surfaceCapLayerIndex;
            if (cellIndex < crustalSurface->layerPrimarySpeciesKeys[capLayer].size()) {
                const std::uint8_t primaryKey = crustalSurface->layerPrimarySpeciesKeys[capLayer][cellIndex];
                if (primaryKey < simulation::crustalSurface::maximumIndexedSpeciesKey &&
                    speciesLookup.equations[primaryKey] != nullptr &&
                    speciesLookup.equations[primaryKey]->solidus.referenceTemperatureKelvin > 100.0) {
                    solidusKelvin = speciesLookup.equations[primaryKey]->solidus.referenceTemperatureKelvin;
                }
            }
            if (static_cast<double>(skinKelvin) >= solidusKelvin) {
                return true;
            }
        }
    }
    return false;
}

[[nodiscard]] inline double readMobileSurfaceFluidThicknessMeters(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface,
    const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup, std::uint32_t cellIndex) noexcept {
    if (crustalSurface == nullptr || cellIndex >= crustalSurface->emplacedSurfaceFluidThicknessMeters.size() ||
        !isRegionalSurfaceFluidMobile(crustalSurface, speciesLookup, cellIndex)) {
        return 0.0;
    }
    const float rawThickness = crustalSurface->emplacedSurfaceFluidThicknessMeters[cellIndex];
    return (std::isfinite(rawThickness) && rawThickness > 1.0e-4f) ? static_cast<double>(rawThickness) : 0.0;
}

// Separates regional flood-sheet baselines (median of 1-ring Voronoi neighbors) from actual localized eruptive excess,
// strictly restricted to physically mobile fluid (cold solidified historical rock returns exact 0.0 m).
[[nodiscard]] inline double computeLocalizedExcessFluidThicknessMeters(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface,
    const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup, std::uint32_t cellIndex) noexcept {
    if (crustalSurface == nullptr || cellIndex >= surfaceGrid.totalCellCount ||
        crustalSurface->emplacedSurfaceFluidThicknessMeters.size() != surfaceGrid.totalCellCount) {
        return 0.0;
    }
    const double centerFluid = readMobileSurfaceFluidThicknessMeters(crustalSurface, speciesLookup, cellIndex);
    if (!(centerFluid > 1.0e-4)) {
        return 0.0;
    }
    std::array<double, 6U> neighborFluids{};
    std::uint32_t neighborSampleCount = 0U;
    const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = surfaceGrid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex >= surfaceGrid.totalCellCount) {
            continue;
        }
        neighborFluids[neighborSampleCount++] =
            readMobileSurfaceFluidThicknessMeters(crustalSurface, speciesLookup, neighborIndex);
    }
    if (neighborSampleCount == 0U) {
        return centerFluid;
    }
    std::sort(neighborFluids.begin(), neighborFluids.begin() + static_cast<std::ptrdiff_t>(neighborSampleCount));
    const double medianBaseline =
        (neighborSampleCount % 2U == 1U)
            ? neighborFluids[neighborSampleCount / 2U]
            : 0.5 * (neighborFluids[neighborSampleCount / 2U - 1U] + neighborFluids[neighborSampleCount / 2U]);
    return std::max(0.0, centerFluid - medianBaseline);
}

// Smoothly bounds localized sub-cell constructible eruptive excess volume so regional flood plateaus remain flat while
// genuine fissure vents receive conserved eruptive volume ready for downhill gravity-current solidification.
[[nodiscard]] inline double computeConstructibleLocalizedFluidVolumeCubicMeters(
    double localizedExcessThicknessMeters, double cellAreaSquareMeters, double viscosityPascalSeconds) noexcept {
    if (!(localizedExcessThicknessMeters > 1.0e-4) || !(cellAreaSquareMeters > 1.0)) {
        return 0.0;
    }
    const double excessVolumeCubicMeters = localizedExcessThicknessMeters * cellAreaSquareMeters;
    const double targetSlope = computeTargetEdificeSlopeFromViscosity(viscosityPascalSeconds);
    constexpr double maximumConduitRadiusMeters = 4'200.0;
    constexpr double maximumConduitHeightMeters = 950.0;
    const double effectiveRadiusCapMeters =
        std::min(maximumConduitRadiusMeters, maximumConduitHeightMeters / targetSlope);
    const double maximumConstructibleVolume = std::numbers::pi * 0.24 * targetSlope * effectiveRadiusCapMeters *
                                              effectiveRadiusCapMeters * effectiveRadiusCapMeters;
    return maximumConstructibleVolume * std::tanh(excessVolumeCubicMeters / std::max(maximumConstructibleVolume, 1.0));
}

[[nodiscard]] inline float computeLocalizedExcessFluidMeanThicknessMeters(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface,
    const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup, std::uint32_t cellIndex,
    double planetRadiusSquared, float viscosityPascalSeconds) noexcept {
    if (cellIndex >= surfaceGrid.totalCellCount) {
        return 0.0f;
    }
    const double excessThicknessMeters =
        computeLocalizedExcessFluidThicknessMeters(surfaceGrid, crustalSurface, speciesLookup, cellIndex);
    const double area = planetRadiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
    if (!(area > 1.0) || !(excessThicknessMeters > 1.0e-4)) {
        return 0.0f;
    }
    const double localizedVolume = computeConstructibleLocalizedFluidVolumeCubicMeters(
        excessThicknessMeters, area, static_cast<double>(viscosityPascalSeconds));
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
    const double flexuralWaveFactor =
        (2.0 * std::numbers::pi * std::sqrt(cellSpacingSquaredMeters)) / flexuralWavelength;
    wavenumberSquaredOut = static_cast<float>(flexuralWaveFactor * flexuralWaveFactor);
    yieldScaleOut = static_cast<float>(std::clamp(0.18 * effectiveElasticThickness * competence, 90.0, 460.0));
}

} // namespace derivean::engine::regionalCrustCascade
