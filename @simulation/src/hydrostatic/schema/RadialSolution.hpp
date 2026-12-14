#pragma once
#include "hydrostatic/schema/RadialDiagnostics.hpp"
#include "hydrostatic/schema/RadialShell.hpp"

namespace derivean::simulation::hydrostatic {
struct RadialSolution {
    std::vector<RadialShell> shells;
    double massKilograms{};
    double volumeCubicMeters{};
    double radiusMeters{};
    double centralPressurePascals{};
    double internalEnergyJoules{};
    double gravitationalEnergyJoules{};
    RadialDiagnostics diagnostics{};
};
} // namespace derivean::simulation::hydrostatic
