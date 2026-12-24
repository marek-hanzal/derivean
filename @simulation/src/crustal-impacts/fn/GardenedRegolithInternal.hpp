#pragma once

#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/schema/GardenedRegolithEvaluation.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts::detail {

// Computes per-cell rigid-plate coherence in [0, 1] from worst incident same-generation chord/triangle Cauchy-Green
// singular-value distortion (1.0 for rigid SO(3) plate drift; smoothly tapers to 0.0 across tectonically sheared
// crust).
[[nodiscard]] std::vector<double> computeCellMaterialRigidCoherence(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const std::vector<core::Vector3Double>& cellMaterialOriginUnitDirections);

// Computes the fraction of surviving sub-40 m gardened regolith formed strictly AFTER a surface flood of
// floodBurialDepthMeters, including Band-4 atmospheric entry screening and cumulative degradation optical depth.
[[nodiscard]] double computeSubFortyMeterPostFloodGardenedRegolithStrength(const ImpactCraterCatalog& catalog,
                                                                           std::uint32_t cellIndex,
                                                                           double floodBurialDepthMeters) noexcept;

[[nodiscard]] GardenedRegolithEvaluation evaluateGardenedRegolithChurnNoise(
    const core::Vector3Double& materialDirection, double planetRadiusMeters, std::uint64_t generationSeed,
    bool elevationOnly) noexcept;

void accumulateGardenedRegolithMicroFeatures(const CubeSphereFaceCoordinate& faceCoordinate, double planetRadiusMeters,
                                             std::uint64_t generationSeed, std::uint32_t broadRegolithGridResolution,
                                             double broadRegolithCellWidthMeters,
                                             std::uint32_t fineRegolithGridResolution,
                                             double fineRegolithCellWidthMeters, bool elevationOnly,
                                             GardenedRegolithEvaluation& evaluationInOut) noexcept;

} // namespace derivean::simulation::crustalImpacts::detail
