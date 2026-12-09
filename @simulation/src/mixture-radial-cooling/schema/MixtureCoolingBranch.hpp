#pragma once

#include <cstddef>

namespace derivean::simulation::mixtureRadialCooling {

struct MixtureCoolingBranch {
    double temperatureSlopeKelvinPerJoule;
    std::size_t upperEnthalpyKnotIndex;
    bool inwardConvectionActive;

    bool operator==(const MixtureCoolingBranch&) const = default;
};

} // namespace derivean::simulation::mixtureRadialCooling
