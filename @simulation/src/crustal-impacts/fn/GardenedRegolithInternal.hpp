#pragma once

#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/schema/GardenedRegolithEvaluation.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::crustalImpacts::detail {

// Computes the fraction of surviving gardened regolith formed strictly AFTER a surface flood of floodBurialDepthMeters.
[[nodiscard]] double computeVertexPostFloodGardenedRegolithStrength(const ImpactCraterCatalog& catalog,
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
