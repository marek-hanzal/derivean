#pragma once
#include "planet-diagnostics/schema/PlanetMaterialTotals.hpp"
#include "planet-diagnostics/schema/PlanetThermodynamics.hpp"
#include "planet-diagnostics/schema/ResolvedMotion.hpp"
#include <expected>
#include <string_view>

namespace derivean::engine::planetDiagnostics {
struct PlanetInventory {
    std::expected<PlanetMaterialTotals, std::string_view> material;
    std::expected<ResolvedMotion, std::string_view> resolvedMotion;
    // The S09j group is available only when the motion integral represents homogeneous owners.
    std::expected<ResolvedMotion, std::string_view> homogeneousMotion;
    std::expected<PlanetThermodynamics, std::string_view> thermodynamics;
    // Signed S05 gravitational potential, including self energy and each unordered pair once.
    std::expected<double, std::string_view> gravitationalPotentialEnergyJoules;
};
} // namespace derivean::engine::planetDiagnostics
