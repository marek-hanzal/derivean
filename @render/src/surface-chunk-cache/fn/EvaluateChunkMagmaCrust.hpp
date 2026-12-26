#pragma once

#include "regional-surface-geometry/fn/PackSurfaceChunkMagmaCrust.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct ChunkMagmaCrustContext {
    double planetRadiusMeters = 6'371'000.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
    double meltPercolationThreshold = 0.40;
    double elapsedSeconds = 0.0;
    std::uint64_t worldCrustSeed = 0U;
    bool enabled = false;
};

[[nodiscard]] ChunkMagmaCrustContext makeChunkMagmaCrustContext(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary, double radiusMeters) noexcept;

[[nodiscard]] inline bool planetaryHasAnyMoltenSurface(const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                                       double /*solidusTemperatureKelvin*/) noexcept {
    return planetary != nullptr && planetary->hasAuthoritativeMoltenSurface;
}

[[nodiscard]] inline std::uint64_t computeStaticChunkMagmaCrustEpoch(float chunkEdgeMeters,
                                                                     double elapsedSeconds) noexcept {
    const double refreshSeconds = chunkEdgeMeters <= 128.0f
                                      ? engine::surfaceExplorer::nearStaticMagmaCrustRefreshSeconds
                                      : engine::surfaceExplorer::farStaticMagmaCrustRefreshSeconds;
    return static_cast<std::uint64_t>(std::floor(std::max(0.0, elapsedSeconds) / refreshSeconds));
}

[[nodiscard]] bool applyChunkMagmaCrustToPlanetarySample(const ChunkMagmaCrustContext& context,
                                                         glm::dvec3 surfaceDirectionUnit, double filterWidthMeters,
                                                         engine::surfaceExplorer::SurfaceMaterialSample& sample,
                                                         double& elevationMetersInOut,
                                                         AppliedMagmaCrustVertexSummary* summaryOut = nullptr) noexcept;

// Samples single-stage planetary relief, applies horizon-unified magma-ocean crust strictly to pre-bolide molten
// planetary state, and then applies active live bolide/seismic overlays without duplicating secondary stage structs.
[[nodiscard]] engine::surfaceExplorer::SurfaceMaterialSample sampleStaticPlanetaryWithMagmaCrust(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, glm::dvec3 surfaceDirectionUnit,
    std::uint32_t& hintTriangleIndex, bool usesReliefOverlay, const ChunkMagmaCrustContext& crustContext,
    double filterWidthMeters, bool includeDepositedBolideVoxels, bool& appliedAnyMagmaCrustInOut,
    double& elevationMetersOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false,
    const engine::surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr,
    AppliedMagmaCrustVertexSummary* magmaCrustSummaryOut = nullptr);

// Compatibility dual-stage wrapper preserving identical primary/secondary output for callers expecting DualStage.
[[nodiscard]] engine::surfaceExplorer::DualStageSurfaceMaterialSample sampleStaticPlanetaryDualStageWithMagmaCrust(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, glm::dvec3 surfaceDirectionUnit,
    std::uint32_t& hintTriangleIndex, engine::surfaceExplorer::PlanetaryCascadeEvaluationMode evaluationMode,
    bool cacheOnlyNonBlocking, bool usesReliefOverlay, const ChunkMagmaCrustContext& crustContext,
    double filterWidthMeters, bool includeDepositedBolideVoxels, bool& appliedAnyMagmaCrustInOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    bool elevationOnly = false,
    const engine::surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr);

} // namespace derivean::render::world
