#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::planetRestoration {
[[nodiscard]] std::expected<world::SpatialLayout, std::string> archivedLayout(const world::MaterialFields& fields,
                                                                              std::span<const std::size_t> layers,
                                                                              std::size_t initialPointCount,
                                                                              bool refinementAllowed);
} // namespace derivean::engine::planetRestoration
