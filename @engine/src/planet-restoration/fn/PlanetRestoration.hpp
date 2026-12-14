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

// Rebuild an unpublished, paused status. Use the next available identity when the first equals the file's origin.
[[nodiscard]] std::expected<planetRun::Status, std::string> decode(std::span<const std::byte> bytes,
                                                                   std::uint64_t firstAvailableIdentity,
                                                                   std::size_t workerCount = 4);
} // namespace derivean::engine::planetRestoration
