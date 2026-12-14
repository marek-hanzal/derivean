#pragma once
#include "planet-run/service/PlanetRun.hpp"
#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetRestoration {
// The selected status retains a single immutable S03 publication.
[[nodiscard]] std::expected<std::vector<std::byte>, std::string> encode(const planetRun::Status& status);

// Rebuild an unpublished, paused status under the identity reserved by the run owner.
[[nodiscard]] std::expected<planetRun::Status, std::string> decode(std::span<const std::byte> bytes,
                                                                std::uint64_t runIdentity);
} // namespace derivean::engine::planetRestoration
