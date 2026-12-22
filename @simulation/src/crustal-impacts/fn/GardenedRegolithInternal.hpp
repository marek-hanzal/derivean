#pragma once

#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/schema/GardenedRegolithEvaluation.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::crustalImpacts::detail {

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
