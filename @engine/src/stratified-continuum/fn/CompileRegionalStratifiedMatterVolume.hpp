#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedContinuum {

struct StratifiedTileCompilationParameters {
    std::uint32_t columnCountEast = 128U;
    std::uint32_t columnCountNorth = 128U;
    double columnSpacingMeters = 1.0;
    double edgeBlendMarginMeters = 6.0;
    double columnDepthBelowLowestSurfaceMeters = 14.0;
    std::uint32_t initialEvolutionStepCount = 0U;
    double initialEvolutionStepDeltaSeconds = 43'200.0;
    bool requireActiveOutcropFeature = false;
    core::WorkQueue* workQueue = nullptr;
};

// Compiles a planet-anchored, 1T == NT bitwise-deterministic StratifiedMatterVolumeTile directly from authoritative
// disaggregated 16-horizon ColumnStratigraphy, 3D brittle-discontinuity deformation, JointCleavageTensor fracture
// susceptibility, and perched subsurface fluid tables, with zero fabricated initial voids.
[[nodiscard]] std::shared_ptr<StratifiedMatterVolumeTile> compileRegionalStratifiedMatterVolumeTile(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary, const StratifiedMatterVolumeTileKey& tileKey,
    double planetRadiusMeters, const StratifiedTileCompilationParameters& parameters = {});

// Wraps an explicit mutable StratifiedMatterVolume in a planet-anchored tangent tile with refreshed elevation bounds.
[[nodiscard]] std::shared_ptr<StratifiedMatterVolumeTile> buildExplicitStratifiedMatterVolumeTile(
    const StratifiedMatterVolumeTileKey& tileKey, const glm::dvec3& centerDirectionUnit, const glm::dvec3& eastAxisUnit,
    const glm::dvec3& northAxisUnit, double planetRadiusMeters, double edgeBlendMarginMeters,
    StratifiedContinuumMaterialCatalog catalog, StratifiedMatterVolume volume);

} // namespace derivean::engine::stratifiedContinuum
