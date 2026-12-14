#pragma once
#include "matter-section/schema/SectionPlane.hpp"
#include "matter-section/schema/SectionReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <string>

namespace derivean::world {
// Clip the exact stored half-spaces for any committed field representation.
[[nodiscard]] std::expected<SectionReading, std::string> readExactSection(const MatterView& view, SectionPlane plane);
} // namespace derivean::world
