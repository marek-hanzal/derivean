#pragma once
#include "sample-time/schema/SampleTime.hpp"

namespace derivean::application {
struct PlanetDiagnosticsCursor {
    std::uint64_t runIdentity;
    std::uint64_t revision;
    simulation::time::TimeMode timeMode;

    bool operator==(const PlanetDiagnosticsCursor&) const = default;
};
} // namespace derivean::application
