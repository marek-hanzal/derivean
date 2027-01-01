#pragma once

#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-explorer/schema/FarFieldSupportColumnSample.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

inline constexpr double farFieldAimBandBBaseFilterWidthMeters = 16.0;
inline constexpr double farFieldAimBandBMaximumFilterWidthMeters = 240.0;
inline constexpr double farFieldAimBandBFilterSlopePerMeter = 0.011;
inline constexpr double farFieldAimMinimumFilterWidthMeters = 0.25;
inline constexpr double farFieldAimNearFieldFilterRatio = 0.016;
inline constexpr double farFieldAimSeaIceFreeboardThreshold = 0.05;

// Matches Band A/B/C wavelength-Nyquist filter width progression so long-range aim raymarching intersects the same
// macro archetype peaks, canyons, troughs, bastions, and horizon silhouettes rendered on screen.
[[nodiscard]] inline double computeFarFieldAimHorizontalFilterWidthMeters(double rayDistanceMeters) noexcept {
    const double safeDistanceMeters =
        (std::isfinite(rayDistanceMeters) && rayDistanceMeters > 0.0) ? rayDistanceMeters : 0.0;
    if (safeDistanceMeters <= canonicalBandAMaximumDistanceMeters) {
        return std::clamp(farFieldAimNearFieldFilterRatio * safeDistanceMeters, farFieldAimMinimumFilterWidthMeters,
                          farFieldAimBandBBaseFilterWidthMeters);
    }
    return std::clamp(farFieldAimBandBBaseFilterWidthMeters +
                          farFieldAimBandBFilterSlopePerMeter *
                              (safeDistanceMeters - canonicalBandAMaximumDistanceMeters),
                      farFieldAimBandBBaseFilterWidthMeters, farFieldAimBandBMaximumFilterWidthMeters);
}

// Evaluates authoritative analytical archetype solid-bed and liquid-surface support elevations at any range
// (0.5 m .. 250 km) with zero micro-clutter allocation, falling back to legacy continuous relief only for
// non-planetary reference surfaces.
[[nodiscard]] inline FarFieldSupportColumnSample sampleFarFieldAimSupportColumn(
    const SurfaceRelief* relief, glm::dvec3 unitDirection, double radiusMeters, double rayDistanceMeters,
    std::uint32_t& hintTriangleIndexInOut) noexcept {
    FarFieldSupportColumnSample column{};
    if (relief == nullptr) {
        return column;
    }
    if (!isPlanetarySurfaceTerrainEligible(relief)) {
        double continuousElevationMeters = 0.0;
        const SurfaceMaterialSample sample = sampleSurfaceReliefWithHint(
            *relief, unitDirection, hintTriangleIndexInOut, &continuousElevationMeters, nullptr, nullptr, true);
        const auto& ocean = sample.oceanSurfaceDecomposition;
        column.solidElevationMeters = continuousElevationMeters;
        if (ocean.hasWater && std::isfinite(ocean.waterSurfaceReferenceElevationMeters)) {
            column.hasFluidSurface = true;
            column.fluidSurfaceElevationMeters = ocean.waterSurfaceReferenceElevationMeters;
        }
        return column;
    }

    column.planetaryArchetypeSurface = true;
    const core::Vector3Double unitDirectionCore{unitDirection.x, unitDirection.y, unitDirection.z};
    const terrainArchetypes::WorldArchetypeContext archetypeContext =
        terrainArchetypes::sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            *relief->planetaryCells, unitDirectionCore, radiusMeters, hintTriangleIndexInOut, nullptr, nullptr, relief);

    constexpr terrainArchetypes::ArchetypeDebugSettings volumeOnlyDebugSettings{};
    const multiscaleField::MultiscaleFieldContext multiscaleContext =
        terrainArchetypes::evaluateWorldArchetypeMultiscaleField(archetypeContext);
    const terrainArchetypes::RegionalArchetypeWeights regionalWeights =
        terrainArchetypes::evaluateRegionalArchetype(archetypeContext, multiscaleContext, volumeOnlyDebugSettings);

    double solidElevationMeters = archetypeContext.solidSeabedElevationMeters;
    if (std::isfinite(archetypeContext.liveDepositedThicknessMeters) &&
        archetypeContext.liveDepositedThicknessMeters > 0.0) {
        solidElevationMeters += archetypeContext.liveDepositedThicknessMeters;
    }

    if (!regionalWeights.isFallback &&
        regionalWeights.primaryIdentifier != terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean &&
        regionalWeights.primaryIdentifier != terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean) {
        const double filterWidthMeters = computeFarFieldAimHorizontalFilterWidthMeters(rayDistanceMeters);
        const terrainArchetypes::ArchetypeLandCornerElevationSample landSample =
            terrainArchetypes::evaluateArchetypeLandCornerElevationSample(
                archetypeContext.unitDirection, archetypeContext, regionalWeights, 1.0, filterWidthMeters, nullptr,
                nullptr, nullptr, false, &multiscaleContext);
        if (landSample.valid && std::isfinite(landSample.solidBedElevationMeters)) {
            solidElevationMeters = landSample.solidBedElevationMeters;
        }
    }
    column.solidElevationMeters = solidElevationMeters;

    if (archetypeContext.hasWater && std::isfinite(archetypeContext.waterSurfaceReferenceElevationMeters)) {
        double fluidSurfaceElevationMeters = archetypeContext.waterSurfaceReferenceElevationMeters;
        const bool hasSeaIceFreeboard = archetypeContext.seaIceBlendWeight >= surfaceConsolidatedSeaIceThreshold ||
                                        archetypeContext.surfaceIceFraction > farFieldAimSeaIceFreeboardThreshold;
        if (hasSeaIceFreeboard && std::isfinite(archetypeContext.seaIceFreeboardDeltaMeters)) {
            fluidSurfaceElevationMeters += std::max(0.0, archetypeContext.seaIceFreeboardDeltaMeters);
        }
        column.hasFluidSurface = true;
        column.fluidSurfaceElevationMeters = fluidSurfaceElevationMeters;
    }
    return column;
}

// Intersects a planetary ray with the outer relief bounding sphere at radiusMeters + outerReliefMeters.
[[nodiscard]] inline bool intersectOuterReliefSphere(double radiusMeters, double originElevationMeters,
                                                     double outerReliefMeters, double radialProjection,
                                                     double minimumRayDistanceMeters, double& nearDistanceMetersOut,
                                                     double& farDistanceMetersOut) noexcept {
    const double linearCoefficient = (radiusMeters + originElevationMeters) * radialProjection;
    const double constantTerm =
        (originElevationMeters - outerReliefMeters) * (2.0 * radiusMeters + originElevationMeters + outerReliefMeters);
    const double discriminant = linearCoefficient * linearCoefficient - constantTerm;
    if (!std::isfinite(discriminant) || discriminant < 0.0) {
        return false;
    }
    const double squareRootDiscriminant = std::sqrt(discriminant);
    if (linearCoefficient >= 0.0) {
        nearDistanceMetersOut = -linearCoefficient - squareRootDiscriminant;
        const double denominator = linearCoefficient + squareRootDiscriminant;
        farDistanceMetersOut = denominator > 0.0 ? (-constantTerm / denominator) : 0.0;
    } else {
        farDistanceMetersOut = -linearCoefficient + squareRootDiscriminant;
        nearDistanceMetersOut = constantTerm / farDistanceMetersOut;
    }
    return std::isfinite(nearDistanceMetersOut) && std::isfinite(farDistanceMetersOut) &&
           farDistanceMetersOut > minimumRayDistanceMeters;
}

// Combined solid + fluid support elevation (the higher interface) used by aim-teleport landing.
[[nodiscard]] inline double sampleFarFieldAimSupportElevationMeters(const SurfaceRelief* relief,
                                                                    glm::dvec3 unitDirection, double radiusMeters,
                                                                    double rayDistanceMeters,
                                                                    std::uint32_t& hintTriangleIndexInOut) noexcept {
    const double supportElevationMeters =
        sampleFarFieldAimSupportColumn(relief, unitDirection, radiusMeters, rayDistanceMeters, hintTriangleIndexInOut)
            .supportElevationMeters();
    return std::isfinite(supportElevationMeters) ? supportElevationMeters : 0.0;
}

} // namespace derivean::engine::surfaceExplorer::detail
