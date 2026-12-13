#pragma once

#include <limits>

namespace derivean::simulation::equilibrium {

// Include pressure dependence and the same elemental energy reference
// for every species. The model specifies any additional mixing terms.
struct MolarState {
    double gibbsJoulesPerMole = std::numeric_limits<double>::quiet_NaN();
    double volumeCubicMetersPerMole = std::numeric_limits<double>::quiet_NaN();
    double internalEnergyJoulesPerMole = std::numeric_limits<double>::quiet_NaN();
};

} // namespace derivean::simulation::equilibrium
