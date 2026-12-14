#pragma once
#include "voxel-stream/schema/RegionCoordinate.hpp"
#include "voxel-stream/schema/RegionProduct.hpp"
#include "voxel-stream/schema/RegionStatus.hpp"
#include <string>

namespace derivean::engine::voxelStream {
struct RegionEntry {
    RegionCoordinate coordinate;
    RegionStatus status = RegionStatus::pending;
    std::shared_ptr<const RegionProduct> product;
    std::string error;
};
} // namespace derivean::engine::voxelStream
