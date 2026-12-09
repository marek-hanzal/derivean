#pragma once

#include "coupled-brittle-section/schema/CoupledBrittleContact.hpp"

#include <array>

namespace derivean::simulation::coupledBrittleSection {

struct CoupledBrittleReading {
    // Two adjacent contacts ordered from the surface down.
    std::array<CoupledBrittleContact, 2> contacts{};
    std::optional<double> deeperForceChangeAtSurfaceFractureNewtons;
    double elasticEnergySpentJoules = 0.0;
    double newSurfaceEnergyJoules = 0.0;
    double releasedMechanicalEnergyJoules = 0.0;
};

} // namespace derivean::simulation::coupledBrittleSection
