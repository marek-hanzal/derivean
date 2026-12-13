#pragma once
#include "matter-section/schema/SectionReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::world {
[[nodiscard]] std::expected<SectionReading, std::string> readSection(const MatterView& view, SectionPlane plane);
[[nodiscard]] Vector3Double sectionPosition(const SectionPlane& plane, SectionCoordinate coordinate);
} // namespace derivean::world
