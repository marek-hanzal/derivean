#pragma once
#include "motion-balance/fn/IntegrateMotion.hpp"
#include "planet-diagnostics/schema/ResolvedMotion.hpp"
#include <string_view>

namespace derivean::engine::planetDiagnostics::detail {
// S10 owns the kinetic and angular integrals, including the contribution within each moving volume.
[[nodiscard]] inline std::expected<ResolvedMotion, std::string_view> readResolvedMotion(
    const world::MaterialFields& end, const world::MaterialFields* start = nullptr) {
    const auto motion = simulation::motion::integrateMotion(end, start);
    if (!motion) {
        return std::unexpected("S10 could not integrate the committed motion fields");
    }
    return ResolvedMotion{motion->kineticEnergyJoules, motion->angularMomentumKilogramSquareMetersPerSecond};
}
} // namespace derivean::engine::planetDiagnostics::detail
