#pragma once
#include "planet-restoration/schema/RestoredPlanet.hpp"
#include <cstddef>
#include <expected>
#include <span>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::engine::planetRestoration {
// The selected status retains a single immutable S03 publication.
[[nodiscard]] std::expected<std::vector<std::byte>, std::string> encode(const planetRun::Status& status);

// Rebuild an unpublished, paused status. The run owner reconciles its reserved identity with the file's origin.
[[nodiscard]] std::expected<RestoredPlanet, std::string> decode(std::span<const std::byte> bytes,
                                                               std::uint64_t runIdentity,
                                                               std::stop_token cancellation = {});
} // namespace derivean::engine::planetRestoration
