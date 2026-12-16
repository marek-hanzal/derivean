#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetArchive {

[[nodiscard]] std::size_t computeImpactCraterCatalogArchiveBytes(
    const simulation::crustalImpacts::ImpactCraterCatalog& catalog, std::uint32_t cellCount) noexcept;

[[nodiscard]] std::expected<void, std::string> appendImpactCraterCatalog(
    std::vector<std::byte>& bytes, const simulation::crustalImpacts::ImpactCraterCatalog& catalog,
    std::uint32_t expectedCellCount);

[[nodiscard]] std::expected<simulation::crustalImpacts::ImpactCraterCatalog, std::string> takeImpactCraterCatalog(
    std::span<const std::byte>& cursor, std::uint32_t expectedCellCount);

} // namespace derivean::engine::planetArchive
