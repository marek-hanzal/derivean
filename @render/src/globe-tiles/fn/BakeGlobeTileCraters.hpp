#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/fn/PrepareRegionalImpactCraterSet.hpp"
#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "globe-tiles/constant/GlobeTileSettings.hpp"
#include "globe-tiles/fn/GlobeCubeProjection.hpp"
#include "globe-tiles/schema/GlobeTileKey.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateImpactCraterOpticalOverlay.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateSolidifiedCoolingPlateRelief.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::render::world {

inline constexpr double globeTileGardenedRegolithCutoffSpacingMeters = 400.0;
inline constexpr std::uint8_t globeTileRegionalCraterHoistMinimumLevel = 4U;

[[nodiscard]] inline std::uint32_t selectGlobeTileNyquistCraterEndBandIndex(double texelSpacingMeters) noexcept {
    std::uint32_t endBandIndex = 0U;
    while (endBandIndex < simulation::crustalImpacts::mesoscaleBandCount &&
           simulation::crustalImpacts::mesoscaleBandMaximumDiameterMeters[endBandIndex] >= 1.5 * texelSpacingMeters) {
        ++endBandIndex;
    }
    return endBandIndex;
}

inline void prepareGlobeTileRegionalImpactCraters(
    const engine::surfaceExplorer::AuthoritativeCrustalReliefData& authoritativeRelief, const GlobeTileKey& tileKey,
    double meanSurfaceRadiusMeters, std::uint32_t endBandIndex,
    simulation::crustalImpacts::RegionalImpactCraterSet& regionalCratersOut) {
    const auto& relief = authoritativeRelief.relief;
    regionalCratersOut.valid = false;
    if (tileKey.levelOfDetail < globeTileRegionalCraterHoistMinimumLevel || !relief.grid || !relief.impactCatalog ||
        !relief.impactSpatialIndex || !relief.impactSpatialIndex->hasAnyActiveCraters) {
        return;
    }
    const auto toCoreDirection = [](const glm::dvec3& direction) noexcept {
        return core::Vector3Double{direction.x, direction.y, direction.z};
    };
    const std::uint32_t lastTexel = globeTileTotalTexelsPerSide - 1U;
    const glm::dvec3 centerUnit =
        computeGlobeTileTexelUnitDirection(tileKey, globeTileTotalTexelsPerSide / 2U, globeTileTotalTexelsPerSide / 2U);
    const core::Vector3Double centerCore = toCoreDirection(centerUnit);
    const std::array<core::Vector3Double, 4U> boundaryDirections{{
        toCoreDirection(computeGlobeTileTexelUnitDirection(tileKey, 0U, 0U)),
        toCoreDirection(computeGlobeTileTexelUnitDirection(tileKey, lastTexel, 0U)),
        toCoreDirection(computeGlobeTileTexelUnitDirection(tileKey, 0U, lastTexel)),
        toCoreDirection(computeGlobeTileTexelUnitDirection(tileKey, lastTexel, lastTexel)),
    }};
    double maximumCornerArcMeters = 0.0;
    for (const core::Vector3Double& corner : boundaryDirections) {
        const double deltaX = corner.coordinateX - centerCore.coordinateX;
        const double deltaY = corner.coordinateY - centerCore.coordinateY;
        const double deltaZ = corner.coordinateZ - centerCore.coordinateZ;
        const double chordLength = std::sqrt(deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ);
        const double arcMeters = 2.0 * meanSurfaceRadiusMeters * std::asin(std::min(0.5 * chordLength, 1.0));
        maximumCornerArcMeters = std::max(maximumCornerArcMeters, arcMeters);
    }
    std::uint32_t hintTriangleIndex = std::numeric_limits<std::uint32_t>::max();
    const auto centerLocation =
        derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(*relief.grid, centerCore, hintTriangleIndex);
    simulation::crustalImpacts::prepareRegionalImpactCraterSet(
        *relief.grid, *relief.impactCatalog, *relief.impactSpatialIndex, centerCore, maximumCornerArcMeters * 1.04,
        boundaryDirections, centerLocation.nearestCellIndex, regionalCratersOut, endBandIndex);
}

inline void applyGlobeTileImpactCraterEvaluation(
    const engine::surfaceExplorer::AuthoritativeCrustalReliefData& authoritativeRelief,
    const core::Vector3Double& directionCore, std::uint32_t nearestCellIndex,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters, std::uint32_t endBandIndex,
    bool includeGardenedRegolith, bool elevationOnly, double& elevationMetersInOut,
    glm::vec3* matteAlbedoRgbInOut) noexcept {
    const auto& relief = authoritativeRelief.relief;
    const auto craterSample =
        (regionalImpactCraters != nullptr && regionalImpactCraters->valid)
            ? simulation::crustalImpacts::evaluateRegionalImpactCraterSetAtDirection(
                  *relief.grid, *relief.impactCatalog, *relief.impactSpatialIndex, *regionalImpactCraters,
                  directionCore, nearestCellIndex, &vertexCellIndices, &barycentricWeights, endBandIndex,
                  includeGardenedRegolith, false, elevationOnly)
            : simulation::crustalImpacts::evaluateImpactCraterBandsAtDirection(
                  *relief.grid, *relief.impactCatalog, *relief.impactSpatialIndex, directionCore, nearestCellIndex,
                  endBandIndex, includeGardenedRegolith, false, elevationOnly, &vertexCellIndices, &barycentricWeights);
    elevationMetersInOut += craterSample.elevationDeltaMeters;
    if (elevationOnly || matteAlbedoRgbInOut == nullptr) {
        return;
    }
    const bool hasOpticalContribution =
        craterSample.exposedOpticalExcavationDepthMeters > 0.0 || craterSample.wallTalusFraction > 0.0 ||
        craterSample.ejectaThicknessMeters > 0.0 || craterSample.ejectaRayIntensity > 0.0 ||
        craterSample.brecciaDamageBoost > 0.0 || craterSample.boulderCoverage > 0.0 ||
        craterSample.regolithRoughnessVariation != 0.0;
    if (hasOpticalContribution) {
        engine::surfaceExplorer::applyImpactCraterOpticalOverlay(
            craterSample.exposedOpticalExcavationDepthMeters, craterSample.wallTalusFraction,
            craterSample.ejectaThicknessMeters, craterSample.ejectaRayIntensity, craterSample.brecciaDamageBoost,
            craterSample.boulderCoverage, craterSample.regolithRoughnessVariation, *matteAlbedoRgbInOut);
    }
}

inline void applyGuardedGlobeTileBasaltAndCraters(
    const engine::surfaceExplorer::AuthoritativeCrustalReliefData& authoritativeRelief,
    const core::Vector3Double& directionCore, const glm::dvec3& unitDirection, std::uint32_t nearestCellIndex,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    double safeRadiusMeters, double texelSpacingMeters, bool hasCraters,
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters, std::uint32_t endBandIndex,
    bool includeGardenedRegolith, const engine::surfaceExplorer::SurfaceOpticalProperties& sampledOpticalProperties,
    double& elevationMetersInOut, glm::vec3& matteAlbedoRgbInOut) noexcept {
    const auto& relief = authoritativeRelief.relief;
    bool skipAbyssalBasaltCrust =
        relief.hasSolidifiedBasaltCrust && engine::surfaceExplorer::isDeepSubmergedAbyssalHydrosphereBed(
                                               &relief.hydrosphere, relief.hasAuthoritativeSurfaceWater,
                                               vertexCellIndices, barycentricWeights, elevationMetersInOut);
    bool appliedCratersDuringProbe = false;
    if (skipAbyssalBasaltCrust && hasCraters) {
        double probedElevationMeters = elevationMetersInOut;
        applyGlobeTileImpactCraterEvaluation(authoritativeRelief, directionCore, nearestCellIndex, vertexCellIndices,
                                             barycentricWeights, activeRegionalCraters, endBandIndex,
                                             includeGardenedRegolith, true, probedElevationMeters, nullptr);
        skipAbyssalBasaltCrust = engine::surfaceExplorer::isDeepSubmergedAbyssalHydrosphereBed(
            &relief.hydrosphere, relief.hasAuthoritativeSurfaceWater, vertexCellIndices, barycentricWeights,
            probedElevationMeters);
        if (skipAbyssalBasaltCrust) {
            elevationMetersInOut = probedElevationMeters;
            appliedCratersDuringProbe = true;
        }
    }
    if (relief.hasSolidifiedBasaltCrust && !skipAbyssalBasaltCrust) {
        const glm::vec3 preBasaltAlbedoRgb = matteAlbedoRgbInOut;
        engine::surfaceExplorer::applySolidifiedCoolingPlateOverlay(
            relief.cellSolidifiedBasaltCrustWeight, vertexCellIndices, barycentricWeights, unitDirection,
            safeRadiusMeters, relief.planetSeed, elevationMetersInOut, &matteAlbedoRgbInOut, texelSpacingMeters,
            relief.cellLiquidMassFractions);
        if (sampledOpticalProperties.snowIceCover > 0.0f) {
            matteAlbedoRgbInOut =
                glm::mix(matteAlbedoRgbInOut, preBasaltAlbedoRgb, sampledOpticalProperties.snowIceCover);
        }
    }
    if (!appliedCratersDuringProbe && hasCraters) {
        applyGlobeTileImpactCraterEvaluation(authoritativeRelief, directionCore, nearestCellIndex, vertexCellIndices,
                                             barycentricWeights, activeRegionalCraters, endBandIndex,
                                             includeGardenedRegolith, false, elevationMetersInOut,
                                             &matteAlbedoRgbInOut);
    }
}

} // namespace derivean::render::world
