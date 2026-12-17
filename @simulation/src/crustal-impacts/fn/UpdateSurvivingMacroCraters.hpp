#pragma once

#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "history/service/PagedHistoryChannel.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Evolves existing explicit macro craters across one Deep-Time step: plate-velocity advection, post-impact surface
// fluid burial fill, strain-driven tectonic relaxation, and super-solidus remelt erasure.
[[nodiscard]] history::PagedHistoryChannel<ImpactCraterRecord> updateSurvivingMacroCraters(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const CrustalImpactEvolutionInputs& inputs,
    const history::PagedHistoryChannel<ImpactCraterRecord>& priorMacroCraters);

// Deterministically partitions excess macro craters beyond maximumRetentionCount so the caller bakes every evicted
// crater's conserved relief, stratigraphy, and breccia damage permanently into L_surface cells BEFORE removal.
[[nodiscard]] std::vector<ImpactCraterRecord> extractExcessMacroCratersForBaking(
    history::PagedHistoryChannel<ImpactCraterRecord>& macroCratersInOut, std::uint32_t maximumRetentionCount,
    double characteristicCellSpacingMeters);

} // namespace derivean::simulation::crustalImpacts
