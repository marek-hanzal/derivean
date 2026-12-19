#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-diagnostics/schema/ResolvedMotion.hpp"

#include <expected>
#include <string_view>

namespace derivean::engine::planetDiagnostics {

[[nodiscard]] inline std::expected<ResolvedMotion, std::string_view> readResolvedMotion(
    const simulation::planetColumns::PlanetColumns& /*columns*/, bool /*homogeneousOnly*/ = false) noexcept {
    return ResolvedMotion{};
}

} // namespace derivean::engine::planetDiagnostics
