#pragma once

#include <optional>

namespace derivean::simulation::coupledBrittleSection {

struct CoupledBrittleContact {
    std::optional<double> fractureAgeSeconds;
    double forceNewtons = 0.0;
    double openingMeters = 0.0;
};

} // namespace derivean::simulation::coupledBrittleSection
