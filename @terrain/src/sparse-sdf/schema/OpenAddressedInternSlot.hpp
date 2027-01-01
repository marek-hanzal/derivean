#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"

#include <cstdint>

namespace derivean::terrain::sparseSdf {

struct OpenAddressedInternSlot {
    std::uint64_t hash = 0U;
    std::uint32_t entryIndex = sparseSdfInternInvalidSlotIndex;
};

} // namespace derivean::terrain::sparseSdf
