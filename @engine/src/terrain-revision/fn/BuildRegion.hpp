#pragma once
#include "terrain-detail/schema/Coverage.hpp"
#include <expected>
#include <string>

namespace derivean::engine::terrainDetail {
[[nodiscard]] std::expected<RegionIdentifier, std::string> identifyRegion(const world::MaterialVolume& volume);
[[nodiscard]] std::shared_ptr<const Region> buildRegion(const voxelStream::Source& source, RegionIdentifier identifier,
                                                        std::vector<Triangle> triangles, const Coverage* previous,
                                                        const std::shared_ptr<const Region>& original);
} // namespace derivean::engine::terrainDetail
