#pragma once

#include "globe-tiles/constant/GlobeTileSettings.hpp"

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches GlobeTileNodeRecord in ThermalGlobeUniforms.slang byte-for-byte (32 bytes, 16-byte aligned).
struct alignas(16) GlobeTileNodeRecord {
    // Child node indices ordered by quadrant bitmask (columnBit | (rowBit << 1)); 0xFFFFFFFF indicates no child.
    glm::uvec4 childNodeIndices{
        globeTileInvalidNodeIndex,
        globeTileInvalidNodeIndex,
        globeTileInvalidNodeIndex,
        globeTileInvalidNodeIndex,
    };
    // x = texture array sliceIndex, y = tile levelOfDetail, z = bit_cast<uint32>(baseElevationMeters),
    // w = bit_cast<uint32>(texelSpacingMeters).
    glm::uvec4 sliceLevelBaseAndSpacing{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GlobeTileNodeRecord) == 32U);

} // namespace derivean::render::world
