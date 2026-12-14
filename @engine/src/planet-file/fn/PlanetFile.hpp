#pragma once

#include <cstddef>
#include <expected>
#include <filesystem>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetFile {

/// The byte limit is inclusive and checked before allocating for the file.
[[nodiscard]] std::expected<std::vector<std::byte>, std::string> readPlanetFile(const std::filesystem::path& path,
                                                                                std::size_t maximumBytes);

/// Synchronously write a sibling file, then publish it with one native replacement.
[[nodiscard]] std::expected<void, std::string> writePlanetFileAtomically(const std::filesystem::path& path,
                                                                         std::span<const std::byte> bytes);

} // namespace derivean::engine::planetFile
