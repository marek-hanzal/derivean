#pragma once

#include "column-impacts/schema/ProjectileMaterialComposition.hpp"

namespace derivean::simulation::columnImpacts {

// Exact conservative split of an impacting bolide's accreted solid mass and incoming thermal enthalpy between prompt
// impact-pond metallic-iron diapiric core segregation and dispersed crustal ejecta/melt-sheet retention.
struct PromptImpactIronCorePartition {
    double coreSegregationFraction = 0.0;
    double coreSegregatedIronMassKilograms = 0.0;
    double coreSegregatedEnthalpyJoules = 0.0;
    double crustRetainedMassKilograms = 0.0;
    double crustRetainedEnthalpyJoules = 0.0;
    ProjectileMaterialComposition crustRetainedProjectileMaterial{};
};

} // namespace derivean::simulation::columnImpacts
