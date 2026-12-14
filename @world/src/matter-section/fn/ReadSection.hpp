#pragma once
#include "matter-section/schema/SectionReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <string>

namespace derivean::world {
// S01 projection with rounded contact ownership. Use readExactSection for physical support.
[[nodiscard]] std::expected<SectionReading, std::string> readSection(const MatterView& view, SectionPlane plane);
[[nodiscard]] Vector3Double sectionPosition(const SectionPlane& plane, SectionCoordinate coordinate);
} // namespace derivean::world
