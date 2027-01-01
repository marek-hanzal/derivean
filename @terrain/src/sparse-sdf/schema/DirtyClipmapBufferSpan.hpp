#pragma once

#include <cstdint>

namespace derivean::terrain::sparseSdf {

struct DirtyClipmapBufferSpan {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t cellCount = 0U;
};

} // namespace derivean::terrain::sparseSdf
