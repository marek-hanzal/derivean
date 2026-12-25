#pragma once

#include "surface-relief/fn/ApplyAuthoritativeImpactCraterOverlay.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/schema/ImpactCraterOpticalState.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"

#include <array>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer::detail {

[[nodiscard]] inline MultiscaleLandformEvaluation applyCachedAuthoritativeLandformRelief(
    const AuthoritativeCrustalReliefData& cachedRelief, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights, glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
    double surfaceTemperatureKelvin, double& elevationMetersInOut,
    SurfaceProcessPointSample* resolvedProcessSampleOut = nullptr,
    bool* resolvedProcessSampleValidOut = nullptr) noexcept {
    if (!cachedRelief.processFields.valid) {
        return {};
    }
    return applyMultiscaleLandformRelief(
        MultiscaleLandformReliefInputs{
            .processFields = &cachedRelief.processFields,
            .cellPlasticDamages = cachedRelief.cellPlasticDamages,
            .cellLiquidMassFractions = cachedRelief.cellLiquidMassFractions,
            .hydrosphere = &cachedRelief.hydrosphere,
            .hasAuthoritativeSurfaceWater = cachedRelief.hasAuthoritativeSurfaceWater,
            .vertexCellIndices = vertexCellIndices,
            .barycentricWeights = barycentricWeights,
            .surfaceDirectionUnit = surfaceDirectionUnit,
            .planetRadiusMeters = planetRadiusMeters,
            .planetSeed = cachedRelief.planetSeed,
            .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
            .cellDirections = cachedRelief.surfaceGrid
                                  ? std::span<const core::Vector3Double>(cachedRelief.surfaceGrid->cellDirections)
                                  : std::span<const core::Vector3Double>{},
        },
        elevationMetersInOut, resolvedProcessSampleOut, resolvedProcessSampleValidOut);
}

// Guards solidified basalt crust identically to EvaluatePlanetaryCascadePoint (skipping deep > 510 m submerged beds
// unless an impact crater lifts the bed above the abyssal threshold) for exact 4-sampler parity.
inline void applyGuardedAuthoritativeBasaltAndCraters(
    const AuthoritativeCrustalReliefData& cachedRelief, const world::voronoiSphere::VoronoiSphereGrid& grid,
    const core::Vector3Double& directionCore, const glm::dvec3& surfaceDirectionUnit, std::uint32_t nearestCellIndex,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    double planetRadiusMeters, double& elevationMetersInOut, glm::vec3* albedoInOut,
    const SurfaceOpticalProperties* sampledOpticalProperties, ImpactCraterOpticalState* craterOpticalStateOut,
    double filterWidthMeters = 0.25) noexcept {
    bool skipAbyssalBasaltCrust =
        cachedRelief.hasSolidifiedBasaltCrust &&
        isDeepSubmergedAbyssalHydrosphereBed(&cachedRelief.hydrosphere, cachedRelief.hasAuthoritativeSurfaceWater,
                                             vertexCellIndices, barycentricWeights, elevationMetersInOut);
    bool appliedCratersDuringProbe = false;
    const bool hasCraters = cachedRelief.impactCatalog && cachedRelief.impactSpatialIndex;
    if (skipAbyssalBasaltCrust && hasCraters) {
        double probedElevationMeters = elevationMetersInOut;
        applyAuthoritativeImpactCraterOverlay(grid, *cachedRelief.impactCatalog, *cachedRelief.impactSpatialIndex,
                                              directionCore, nearestCellIndex, probedElevationMeters, nullptr, nullptr,
                                              nullptr, &vertexCellIndices, &barycentricWeights);
        skipAbyssalBasaltCrust =
            isDeepSubmergedAbyssalHydrosphereBed(&cachedRelief.hydrosphere, cachedRelief.hasAuthoritativeSurfaceWater,
                                                 vertexCellIndices, barycentricWeights, probedElevationMeters);
        if (skipAbyssalBasaltCrust) {
            elevationMetersInOut = probedElevationMeters;
            appliedCratersDuringProbe = true;
        }
    }
    if (cachedRelief.hasSolidifiedBasaltCrust && !skipAbyssalBasaltCrust) {
        const glm::vec3 preBasaltAlbedo = albedoInOut != nullptr ? *albedoInOut : glm::vec3{0.0f};
        applySolidifiedBasaltCrustOverlay(
            cachedRelief.cellSolidifiedBasaltCrustWeight, vertexCellIndices, barycentricWeights, surfaceDirectionUnit,
            planetRadiusMeters, cachedRelief.planetSeed, elevationMetersInOut, albedoInOut, filterWidthMeters,
            cachedRelief.cellLiquidMassFractions, cachedRelief.cellMeltPercolationThresholds);
        if (albedoInOut != nullptr && sampledOpticalProperties != nullptr &&
            sampledOpticalProperties->snowIceCover > 0.0f) {
            *albedoInOut = glm::mix(*albedoInOut, preBasaltAlbedo, sampledOpticalProperties->snowIceCover);
        }
    }
    if (!appliedCratersDuringProbe && hasCraters) {
        applyAuthoritativeImpactCraterOverlay(grid, *cachedRelief.impactCatalog, *cachedRelief.impactSpatialIndex,
                                              directionCore, nearestCellIndex, elevationMetersInOut, albedoInOut,
                                              craterOpticalStateOut, nullptr, &vertexCellIndices, &barycentricWeights);
    }
}

} // namespace derivean::engine::surfaceExplorer::detail
