#pragma once

#include "surface-explorer/schema/FarFieldSupportColumnSample.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

inline constexpr double farFieldAimSeaIceFreeboardThreshold = 0.05;

// Evaluates authoritative observer-independent analytical archetype solid-bed and liquid-surface support elevations
// at any range (0.5 m .. 250 km) using canonicalSurfaceBaseElevationFilterWidthMeters so CPU ground elevation, Jolt
// fallback collision, far-field aim/teleport, point inspection, and ColumnContextClipmap Rings 0..5 agree bit-for-bit.
[[nodiscard]] inline FarFieldSupportColumnSample sampleFarFieldAimSupportColumn(
    const SurfaceRelief* relief, glm::dvec3 unitDirection, double radiusMeters,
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
        if (relief->liveMesoElevation != nullptr) {
            double liveMesoDeltaMeters = 0.0;
            if (relief->liveMesoElevation->sampleElevationDeltaAtDirectionMeters(unitDirection, liveMesoDeltaMeters) &&
                std::isfinite(liveMesoDeltaMeters)) {
                continuousElevationMeters += liveMesoDeltaMeters;
            }
        }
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
        const terrainArchetypes::ArchetypeLandCornerElevationSample landSample =
            terrainArchetypes::evaluateArchetypeLandCornerElevationSample(
                archetypeContext.unitDirection, archetypeContext, regionalWeights, 1.0,
                terrainArchetypes::canonicalSurfaceBaseElevationFilterWidthMeters, nullptr, nullptr, nullptr, false,
                &multiscaleContext);
        if (landSample.valid && std::isfinite(landSample.solidBedElevationMeters)) {
            solidElevationMeters = landSample.solidBedElevationMeters;
        }
    }
    if (relief->liveMesoElevation != nullptr && !archetypeContext.hasLiveDepositedMaterialOverride) {
        double liveMesoDeltaMeters = 0.0;
        if (relief->liveMesoElevation->sampleElevationDeltaAtDirectionMeters(unitDirection, liveMesoDeltaMeters) &&
            std::isfinite(liveMesoDeltaMeters)) {
            solidElevationMeters += liveMesoDeltaMeters;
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
                                                                    std::uint32_t& hintTriangleIndexInOut) noexcept {
    const double supportElevationMeters =
        sampleFarFieldAimSupportColumn(relief, unitDirection, radiusMeters, hintTriangleIndexInOut)
            .supportElevationMeters();
    return std::isfinite(supportElevationMeters) ? supportElevationMeters : 0.0;
}

} // namespace derivean::engine::surfaceExplorer::detail
