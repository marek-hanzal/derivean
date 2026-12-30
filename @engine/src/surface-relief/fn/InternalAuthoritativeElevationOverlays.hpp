#pragma once

#include "surface-relief/fn/ApplyAuthoritativeImpactCraterOverlay.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateSolidifiedCoolingPlateRelief.hpp"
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
    const PlanetarySurfaceRelief& relief = cachedRelief.relief;
    if (!relief.processFields.valid) {
        return {};
    }
    return applyMultiscaleLandformRelief(
        MultiscaleLandformReliefInputs{
            .processFields = &relief.processFields,
            .cellPlasticDamages = relief.cellPlasticDamages,
            .cellLiquidMassFractions = relief.cellLiquidMassFractions,
            .hydrosphere = &relief.hydrosphere,
            .hasAuthoritativeSurfaceWater = relief.hasAuthoritativeSurfaceWater,
            .vertexCellIndices = vertexCellIndices,
            .barycentricWeights = barycentricWeights,
            .surfaceDirectionUnit = surfaceDirectionUnit,
            .planetRadiusMeters = planetRadiusMeters,
            .planetSeed = relief.planetSeed,
            .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
            .cellDirections = relief.grid ? std::span<const core::Vector3Double>(relief.grid->cellDirections)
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
    const PlanetarySurfaceRelief& relief = cachedRelief.relief;
    bool skipAbyssalBasaltCrust =
        relief.hasSolidifiedBasaltCrust &&
        isDeepSubmergedAbyssalHydrosphereBed(&relief.hydrosphere, relief.hasAuthoritativeSurfaceWater,
                                             vertexCellIndices, barycentricWeights, elevationMetersInOut);
    bool appliedCratersDuringProbe = false;
    const bool hasCraters = relief.impactCatalog && relief.impactSpatialIndex;
    if (skipAbyssalBasaltCrust && hasCraters) {
        double probedElevationMeters = elevationMetersInOut;
        applyAuthoritativeImpactCraterOverlay(grid, *relief.impactCatalog, *relief.impactSpatialIndex, directionCore,
                                              nearestCellIndex, probedElevationMeters, nullptr, nullptr, nullptr,
                                              &vertexCellIndices, &barycentricWeights);
        skipAbyssalBasaltCrust =
            isDeepSubmergedAbyssalHydrosphereBed(&relief.hydrosphere, relief.hasAuthoritativeSurfaceWater,
                                                 vertexCellIndices, barycentricWeights, probedElevationMeters);
        if (skipAbyssalBasaltCrust) {
            elevationMetersInOut = probedElevationMeters;
            appliedCratersDuringProbe = true;
        }
    }
    if (relief.hasSolidifiedBasaltCrust && !skipAbyssalBasaltCrust) {
        const glm::vec3 preBasaltAlbedo = albedoInOut != nullptr ? *albedoInOut : glm::vec3{0.0f};
        applySolidifiedCoolingPlateOverlay(relief.cellSolidifiedBasaltCrustWeight, vertexCellIndices,
                                           barycentricWeights, surfaceDirectionUnit, planetRadiusMeters,
                                           relief.planetSeed, elevationMetersInOut, albedoInOut, filterWidthMeters,
                                           relief.cellLiquidMassFractions);
        if (albedoInOut != nullptr && sampledOpticalProperties != nullptr &&
            sampledOpticalProperties->snowIceCover > 0.0f) {
            *albedoInOut = glm::mix(*albedoInOut, preBasaltAlbedo, sampledOpticalProperties->snowIceCover);
        }
    }
    if (!appliedCratersDuringProbe && hasCraters) {
        applyAuthoritativeImpactCraterOverlay(grid, *relief.impactCatalog, *relief.impactSpatialIndex, directionCore,
                                              nearestCellIndex, elevationMetersInOut, albedoInOut,
                                              craterOpticalStateOut, nullptr, &vertexCellIndices, &barycentricWeights);
    }
}

} // namespace derivean::engine::surfaceExplorer::detail
