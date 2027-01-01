#pragma once

#include "sparse-sdf/schema/GpuColumnStratigraphyRecord.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"

#include <cstdint>

namespace derivean::terrain::sparseSdf {

struct CachedVoronoiColumnStratigraphy {
    engine::terrainArchetypes::SharedColumnHorizonProfile horizons{};
    GpuColumnStratigraphyRecord packedRecord{};
    std::uint64_t packedHash = 0U;
    bool valid = false;
};

} // namespace derivean::terrain::sparseSdf
