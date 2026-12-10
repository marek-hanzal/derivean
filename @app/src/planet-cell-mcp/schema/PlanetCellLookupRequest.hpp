#pragma once

#include <cstdint>
#include <optional>

namespace derivean::application {

struct PlanetCellLookupRequest {
    std::optional<std::uint32_t> cellIndex{};
    std::optional<double> latitudeDegrees{};
    std::optional<double> longitudeDegrees{};
};

} // namespace derivean::application
