#pragma once
#include "planet-archive/schema/Archive.hpp"
#include "planet-archive/schema/MaterialCounts.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::planetArchive {

constexpr std::size_t pointRecordBytes = 140;
constexpr std::size_t componentRecordBytes = 12;

[[nodiscard]] std::expected<MaterialCounts, std::string> validateArchiveMatter(const Archive& archive);
// The caller has validated the material columns and table sizes with validateArchiveMatter.
void appendArchiveMatter(std::vector<std::byte>& bytes, const world::MaterialFields& matter,
                         std::span<const std::size_t> layerByPoint);
// The caller has verified the full length of all tables against the declared counts.
[[nodiscard]] std::expected<void, std::string> takeArchiveMatter(std::span<const std::byte>& bytes,
                                                                 std::uint64_t revision, MaterialCounts counts,
                                                                 Archive& archive);

} // namespace derivean::engine::planetArchive
