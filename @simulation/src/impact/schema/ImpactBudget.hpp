#pragma once

namespace derivean::simulation::impact {

// Historical changes at assembly. Compression is part of the mantle gain.
// The residual has no assigned reservoir in the internal energy fit.
struct ImpactBudget {
    double releasedEnergyJoules;
    double mantleEnergyGainJoules;
    double coreEnergyGainJoules;
    double unassignedEnergyJoules;
    double mantleCompressionJoules;
    double mantleHeatingJoules;
    double inheritedEnthalpyJoulesPerKilogram;
};

} // namespace derivean::simulation::impact
