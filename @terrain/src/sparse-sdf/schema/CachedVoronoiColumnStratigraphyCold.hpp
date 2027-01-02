#pragma once

#include "sparse-sdf/schema/GpuColumnStratigraphyRecord.hpp"

#include <cstdint>

namespace derivean::terrain::sparseSdf {

// Cold 544-byte packed GPU stratigraphy record and hash accessed strictly once per unique Voronoi column during
// epoch table interning (isolated from hot parallel cell-sampling reads of SharedColumnHorizonProfile).
struct CachedVoronoiColumnStratigraphyCold {
    GpuColumnStratigraphyRecord packedRecord{};
    std::uint64_t packedHash = 0U;
};

static_assert(sizeof(CachedVoronoiColumnStratigraphyCold) == 544U);

} // namespace derivean::terrain::sparseSdf
