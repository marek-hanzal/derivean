#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "planet-persistence/fn/BinaryArchiveBuffer.hpp"

#include <cstdint>
#include <expected>
#include <string>

namespace derivean::engine::planetPersistence::detail {

void writeImpactCraterCatalog(BinaryArchiveWriter& writer,
                              const simulation::crustalImpacts::ImpactCraterCatalog& catalog);

[[nodiscard]] std::expected<void, std::string> readImpactCraterCatalog(
    BinaryArchiveReader& reader, simulation::crustalImpacts::ImpactCraterCatalog& catalogOut,
    std::uint64_t expectedColumnCount);

} // namespace derivean::engine::planetPersistence::detail
