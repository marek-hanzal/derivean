#pragma once

#include <cstdint>

namespace derivean::terrain::sparseSdf {

struct DirtyClipmapCoordinate {
    std::int32_t cellX = 0;
    std::int32_t cellZ = 0;
    std::uint32_t storageIndex = 0U;
    std::uint32_t mortonStorageIndex = 0U;
    bool fluidOnlyPatch = false;
};

} // namespace derivean::terrain::sparseSdf
