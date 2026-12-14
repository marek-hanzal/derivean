#pragma once
#include "matter/schema/MaterialFields.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::planetRestoration {
// Check the S09e child slots without substituting a coarse volume for any current S01 owner.
[[nodiscard]] std::expected<void, std::string> checkPartition(const world::MaterialFields& fields,
                                                              std::span<const std::size_t> layers,
                                                              std::size_t initialPointCount);
} // namespace derivean::engine::planetRestoration
