#pragma once
#include <cstdint>

namespace derivean::engine::terrainDetail {
// Last source revisions that changed these inputs within one run. Use the immutable
// region handle for cache identity, including across restores and independent builds.
struct RegionRevision {
    std::uint64_t geometry;
    std::uint64_t material;
    std::uint64_t thermal;

    bool operator==(const RegionRevision&) const = default;
};
} // namespace derivean::engine::terrainDetail
