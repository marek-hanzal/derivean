#pragma once
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter-section/schema/SectionCoordinate.hpp"
#include "matter-section/schema/SectionReading.hpp"
#include <cstddef>
#include <expected>
#include <string>

namespace derivean::world {
// Follow the section's declared geometry. An affine trace requires an exact section.
[[nodiscard]] std::expected<MaterialFieldSample, std::string> readSectionTrace(const SectionReading& section,
                                                                               std::size_t patchIndex,
                                                                               SectionCoordinate coordinate);
} // namespace derivean::world
