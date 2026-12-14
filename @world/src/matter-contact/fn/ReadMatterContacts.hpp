#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-contact/schema/MatterContactReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstdint>
#include <expected>
#include <string>

namespace derivean::world {
// Closed crop of the known owner's four faces. A flat crop may contain a face of positive area.
[[nodiscard]] std::expected<MatterContactReading, std::string> readMatterContacts(const MatterView& view,
                                                                                std::uint32_t point,
                                                                                SpaceBox region);
} // namespace derivean::world
