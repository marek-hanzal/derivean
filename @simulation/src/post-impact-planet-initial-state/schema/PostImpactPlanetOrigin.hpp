#pragma once

#include <cstdint>
#include <optional>

namespace derivean::simulation::postImpact {

struct PostImpactPlanetOrigin {
    std::optional<std::uint64_t> impactSeed;
    double initialMinimumSurfaceTemperatureKelvin = 0.0;
    double initialMaximumSurfaceTemperatureKelvin = 0.0;

    bool operator==(const PostImpactPlanetOrigin&) const noexcept = default;
};

} // namespace derivean::simulation::postImpact
