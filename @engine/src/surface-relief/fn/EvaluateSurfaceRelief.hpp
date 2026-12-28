#pragma once

#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/DualStageSurfaceMaterialSample.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceExplorer {

inline constexpr std::uint32_t invalidDelaunayTriangleHint = std::numeric_limits<std::uint32_t>::max();

[[nodiscard]] inline glm::dvec2 readSurfaceVoxelCellCenterMeters(glm::ivec2 cell) noexcept {
    return (glm::dvec2{cell} + 0.5) / static_cast<double>(surfaceCellsPerMeter);
}

[[nodiscard]] inline float readPlanetaryCellTemperatureKelvin(const PlanetarySurfaceRelief& relief,
                                                              std::size_t cellIndex) noexcept {
    return cellIndex < relief.cellSurfaceTemperaturesKelvin.size() ? relief.cellSurfaceTemperaturesKelvin[cellIndex]
                                                                   : 0.0f;
}

[[nodiscard]] inline glm::vec3 readPlanetaryCellMatteAlbedoRgb(const PlanetarySurfaceRelief& relief,
                                                               std::size_t cellIndex) noexcept {
    return cellIndex < relief.cellMatteAlbedoRgb.size() ? relief.cellMatteAlbedoRgb[cellIndex]
                                                        : defaultMatteSurfaceAlbedoRgb;
}

// Samples unified authoritative surface elevation, radiating skin temperature, regional continuum cascade,
// physical impact craters, and 4-layer optical stratigraphy.
[[nodiscard]] SurfaceMaterialSample samplePlanetarySurfaceWithHint(
    const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    double* continuousElevationOut = nullptr,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false, const SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr,
    double filterWidthMeters = 0.25) noexcept;

[[nodiscard]] DualStageSurfaceMaterialSample samplePlanetarySurfaceDualStageWithHint(
    const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    PlanetaryCascadeEvaluationMode evaluationMode, bool cacheOnlyNonBlocking,
    PlanetaryCascadeTileFootprint* footprint = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false, const SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr,
    double filterWidthMeters = 0.25);

[[nodiscard]] SurfaceVoxelColumn readPlanetarySurfaceVoxelColumn(const PlanetarySurfaceRelief& relief,
                                                                 glm::dvec3 surfaceDirection) noexcept;

[[nodiscard]] double readPlanetarySurfaceElevationMeters(const PlanetarySurfaceRelief& relief,
                                                         glm::dvec3 surfaceDirection) noexcept;

[[nodiscard]] double resolvePlanetarySampleMoltenBulkTemperatureKelvin(
    const SurfaceMaterialSample& sample, const LocalSurfaceFlowSnapshot* localFlow,
    double surfaceTemperatureOverrideKelvin = -1.0, double fallbackSolidusKelvin = defaultMagmaCrustSolidusKelvin,
    double fallbackLiquidusKelvin = defaultMagmaCrustLiquidusKelvin, double fallbackPercolation = 0.40) noexcept;

[[nodiscard]] SurfaceMaterialSample sampleSurfaceReliefWithHint(
    const SurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    double* continuousElevationOut = nullptr,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false, const SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr,
    double filterWidthMeters = 0.25) noexcept;

[[nodiscard]] DualStageSurfaceMaterialSample sampleSurfaceReliefDualStageWithHint(
    const SurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    PlanetaryCascadeEvaluationMode evaluationMode, bool cacheOnlyNonBlocking,
    PlanetaryCascadeTileFootprint* footprint = nullptr, bool includeDepositedBolideVoxels = true,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false);

[[nodiscard]] SurfaceVoxelColumn sampleSurfaceVoxelColumn(const SurfaceRelief& relief,
                                                          glm::dvec3 surfaceDirection) noexcept;

[[nodiscard]] double sampleSurfaceReliefElevationMeters(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                                        double radiusMeters = 0.0) noexcept;

} // namespace derivean::engine::surfaceExplorer
