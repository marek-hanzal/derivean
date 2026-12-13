#pragma once
#include "matter-section/schema/SectionReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::world {
[[nodiscard]] std::expected<SectionReading, std::string> readSection(const MatterView& view, SectionPlane plane);
// Retains the parent plane and its unit-square coordinates, including when clipping a previous window.
[[nodiscard]] std::expected<SectionReading, std::string> clipSection(const SectionReading& source,
                                                                     SectionCoordinate lower, SectionCoordinate upper);
[[nodiscard]] Vector3Double sectionPosition(const SectionPlane& plane, SectionCoordinate coordinate);
} // namespace derivean::world
