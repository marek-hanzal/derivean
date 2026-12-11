#pragma once

#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <charconv>
#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::application {

[[nodiscard]] inline std::optional<std::uint64_t> parsePlanetInput(std::string_view text) {
    std::uint64_t value = 0;
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (result.ec != std::errc{} || result.ptr != text.data() + text.size()) {
        return std::nullopt;
    }
    return value;
}

[[nodiscard]] inline std::optional<std::uint32_t> subdivisionForCellCount(std::uint64_t count) {
    using namespace simulation::sphere;
    if (count == computeIcosahedralCellCount(standardPlanetarySubdivisionLevel)) {
        return standardPlanetarySubdivisionLevel;
    }
    if (count == computeIcosahedralCellCount(highDetailPlanetarySubdivisionLevel)) {
        return highDetailPlanetarySubdivisionLevel;
    }
    return std::nullopt;
}

} // namespace derivean::application
