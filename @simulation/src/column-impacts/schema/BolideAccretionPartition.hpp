#pragma once

#include "column-impacts/schema/ProjectileMaterialComposition.hpp"

namespace derivean::simulation::columnImpacts {

// Conserved mass and incoming enthalpy partition of an accreted bolide between refractory solid phases and volatiles.
struct BolideAccretionPartition {
    double accretedIronMassKilograms = 0.0;
    double accretedSilicateMassKilograms = 0.0;
    double accretedWaterMassKilograms = 0.0;
    double accretedCarbonDioxideMassKilograms = 0.0;
    double accretedNitrogenMassKilograms = 0.0;
    double accretedVolatileMassKilograms = 0.0;
    double solidAccretedMassKilograms = 0.0;
    double solidIncomingEnthalpyJoules = 0.0;
    double volatileIncomingEnthalpyJoules = 0.0;
    double incomingEnthalpyJoules = 0.0;
    ProjectileMaterialComposition solidProjectileMaterial{};
};

} // namespace derivean::simulation::columnImpacts
