#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

// Mutable Multi-Span Run-Length-Encoded porous continuum volume over a regular tile grid.
// Column index = northIndex * columnCountEast + eastIndex owns sorted non-overlapping solid intervals
// spans[columnSpanOffsets[columnIndex] .. columnSpanOffsets[columnIndex + 1]).
struct StratifiedMatterVolume {
    std::uint32_t columnCountEast = 0U;
    std::uint32_t columnCountNorth = 0U;
    double columnSpacingMeters = defaultColumnSpacingMeters;
    double originEastMeters = 0.0;
    double originNorthMeters = 0.0;
    double basalElevationMeters = 0.0;
    std::vector<std::uint32_t> columnSpanOffsets{};
    std::vector<StratifiedColumnSpan> spans{};
    StratifiedVolumeBoundaryFluxes cumulativeBoundaryFluxes{};
};

} // namespace derivean::engine::stratifiedContinuum
