#pragma once

#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"

#include <vector>

namespace derivean::simulation::crustalImpacts {

// Evolves existing explicit macro craters across one Deep-Time step: plate-velocity advection, post-impact volcanic
// burial fill, strain-driven tectonic relaxation, and super-solidus remelt erasure.
[[nodiscard]] std::vector<ImpactCraterRecord> updateSurvivingMacroCraters(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const CrustalImpactEvolutionInputs& inputs,
    const std::vector<ImpactCraterRecord>& priorMacroCraters);

// Deterministically enforces maximumSurvivingMacroCraterCount by retaining highest residual relief and largest basins.
void pruneMacroCratersToRetentionBound(std::vector<ImpactCraterRecord>& macroCratersInOut);

} // namespace derivean::simulation::crustalImpacts
