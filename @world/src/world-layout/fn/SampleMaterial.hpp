#pragma once
#include "world-layout/schema/MaterialSample.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include "world-voxel/fn/IntersectCube.hpp"

namespace derivean::world {
[[nodiscard]] std::optional<MaterialSample> sampleMaterial(const MaterialInventory& inventory,
                                                           const VolumePartition& partition, const MetricCube& cube);
[[nodiscard]] bool hasPassage(const MaterialSample& sample, std::size_t share, unsigned fromSide, unsigned toSide);
} // namespace derivean::world
