#pragma once

#include "planet/fn/WorldQuery.hpp"
#include "terrain/type/Edits.hpp"
#include "voxel/type/Mesh.hpp"

#include <memory>

namespace derivean::geomorphology {
struct CascadeSampleProvider;
} // namespace derivean::geomorphology

namespace derivean {

inline constexpr double ChunkMeters = ChunkSide * double(VoxelSize);

// Work order for one column of chunks in the active local ENU tangent frame.
struct ColumnRequest {
    int x{}, z{};
    uint64_t ticket{};
    uint64_t epoch{};
    geometry::TangentAnchor anchor;
    bool surface{};
    int low{}, high{-1};
    int floorLevel{WorldFloorLevel};
    bool mesh{};
    std::vector<std::pair<int, ChunkEdits>> edits;
    std::vector<int> refreshLevels;  // regenerate these existing chunks from the same natural snapshot
    std::shared_ptr<const geomorphology::CascadeSampleProvider> cascade;
    uint64_t cascadeRevision{};
};

struct ColumnChunk {
    ChunkVoxels voxels;
    bool meshed{};
    FaceMesh faces;
};

struct ColumnResult {
    int x{}, z{};
    uint64_t ticket{};
    uint64_t epoch{};
    uint64_t cascadeRevision{};
    bool surface{};
    int low{}, high{-1};
    int sky{};
    std::vector<ColumnChunk> chunks;
    double milliseconds{};
};

// Pure lock-free voxel column generator reading directly from the immutable SpherePlanet.
ColumnResult generateColumn(const planet::Planet& planet, const ColumnRequest& request);

} // namespace derivean
