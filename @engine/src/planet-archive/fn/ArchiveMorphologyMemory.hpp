#pragma once

#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetArchive {

// Serializes persistent planetary tectonic/volcanic morphology memory into deterministic binary64 bytes.
[[nodiscard]] std::expected<std::vector<std::byte>, std::string> encodeMorphologyMemory(
    const simulation::crustalTectonics::PlanetaryMorphologyMemory& memory);

// Deserializes and validates persistent planetary morphology memory against expected Voronoi grid dimensions.
[[nodiscard]] std::expected<simulation::crustalTectonics::PlanetaryMorphologyMemory, std::string>
decodeMorphologyMemory(std::span<const std::byte> bytes, std::uint32_t expectedColumnCount,
                       std::uint32_t expectedEdgeCount);

} // namespace derivean::engine::planetArchive
