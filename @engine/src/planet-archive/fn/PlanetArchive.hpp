#pragma once
#include "planet-archive/constant/ProductionGraphSchema.hpp"
#include "planet-archive/schema/Archive.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::engine::planetArchive {
// A caller selecting a different graph owns the field codec and validation for its continuation.
[[nodiscard]] std::expected<std::vector<std::byte>, std::string> encodeArchive(
    const Archive& archive, GraphSchema graph = productionGraphSchema);
[[nodiscard]] std::expected<Archive, std::string> decodeArchive(std::span<const std::byte> bytes,
                                                                GraphSchema expectedGraph = productionGraphSchema);
} // namespace derivean::engine::planetArchive
