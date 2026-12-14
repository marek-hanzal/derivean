#pragma once
#include "planet-diagnostics/schema/HomogeneousMotion.hpp"
#include <expected>
#include <string_view>

namespace derivean::world {
struct MaterialFields;
}

namespace derivean::engine::planetDiagnostics::detail {
// The caller has verified the shape of the S01 columns. The optional start is subtracted before rounding.
[[nodiscard]] std::expected<HomogeneousMotion, std::string_view> readHomogeneousMotion(
    const world::MaterialFields& end, const world::MaterialFields* start = nullptr);
} // namespace derivean::engine::planetDiagnostics::detail
