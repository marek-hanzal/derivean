#pragma once
#include "voxel-render/schema/FlightInterfaces.hpp"
#include <expected>
#include <string>

namespace derivean::engine::terrainDetail {
struct Coverage;
}

namespace derivean::render {
[[nodiscard]] std::expected<std::shared_ptr<const FlightInterfaces>, std::string> prepareFlightInterfaces(
    const engine::terrainDetail::Coverage& coverage, const std::shared_ptr<const FlightInterfaces>& previous);
} // namespace derivean::render
