#pragma once

#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/schema/AerodynamicDeflationForcing.hpp"
#include "stratified-daytime-coupling/schema/CoseismicLoadingForcing.hpp"
#include "stratified-daytime-coupling/schema/ImpactorExcavationSpecification.hpp"
#include "stratified-daytime-coupling/schema/PorousSurfaceCouplingParameters.hpp"
#include "stratified-daytime-coupling/schema/SlopeInstabilityParameters.hpp"

#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling {

// Complete physical controls and forcing bundle for advancing one coupled DayTime step over
// StratifiedMatterVolume and an optional overlapping surface-flow grid.
struct StratifiedDaytimeStepParameters {
    double stepDeltaSeconds = 1.0;

    bool enablePorousSurfaceCoupling = true;
    PorousSurfaceCouplingParameters porousSurfaceCoupling{};

    bool enableSubsurfaceContinuumStep = true;
    stratifiedContinuum::StratifiedEvolutionParameters continuumEvolution{};

    SlopeInstabilityParameters slopeInstability{};
    CoseismicLoadingForcing coseismicLoading{};
    AerodynamicDeflationForcing aerodynamicDeflation{};
    std::vector<ImpactorExcavationSpecification> impactorExcavations{};

    bool advanceCoupledSurfaceFlow = false;
    std::uint32_t surfaceFlowSubstepCount = 1U;

    std::uint32_t dirtyVolumetricBrickEdgeMeters = defaultDirtyVolumetricBrickEdgeMeters;
    std::uint32_t dirtyCollisionTileEdgeMeters = defaultDirtyCollisionTileEdgeMeters;
    double conservationRelativeTolerance = defaultCoupledConservationRelativeTolerance;

    core::WorkQueue* workQueue = nullptr;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
