#pragma once

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Split per-tile revision signature separating deep structural geology from live surficial state (snow, rain, cooling)
// so transient local weather or cooling invalidates only affected tiles without rebuilding static bedrock structure.
struct ArchetypeTileRevisionSignature {
    std::uint64_t structuralSignature = 0U;
    std::uint64_t surficialStateSignature = 0U;

    bool operator==(const ArchetypeTileRevisionSignature&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
