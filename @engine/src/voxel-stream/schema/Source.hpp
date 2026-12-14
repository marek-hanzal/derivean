#pragma once
#include "planet-run/schema/Revision.hpp"
#include "planet-run/service/MaterialColumn.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::voxelStream {
struct Source {
    planetRun::Revision revision;
    world::MatterView matter;
    std::shared_ptr<const planetRun::MaterialColumn> material;

    bool operator==(const Source&) const = default;
};
} // namespace derivean::engine::voxelStream
