#pragma once

#include "stratified-daytime-coupling/schema/CollapsedDebrisRecord.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Aggregate physical outcome and selective invalidation counters emitted by one live DayTime session step.
struct LiveStratifiedDaytimeStepOutcome {
    bool steppedAnyTile = false;
    bool allTileStepsAccepted = true;
    bool anyTileMutated = false;
    bool surfaceFlowModified = false;
    std::size_t activeTileCount = 0U;
    std::size_t mutatedTileCount = 0U;
    std::size_t dirtyVolumetricBrickCount = 0U;
    std::size_t newlyAppliedBolideCraterCount = 0U;
    std::size_t newlyAppliedSeismicWaveCount = 0U;
    double maximumRelativeMassError = 0.0;
    double totalInfiltratedFluidMassKilograms = 0.0;
    double totalSpringDischargedFluidMassKilograms = 0.0;
    double totalNetFluidBoundaryFluxKilograms = 0.0;
    double totalSolidifiedCarrierFluidMassKilograms = 0.0;
    double totalLandslideMovedSolidMassKilograms = 0.0;
    double totalAerodynamicDeflatedSolidMassKilograms = 0.0;
    double totalImpactorExcavatedSolidMassKilograms = 0.0;
    std::uint64_t totalCoseismicCollapsedSpanCount = 0U;
    std::vector<CollapsedDebrisRecord> collapsedDebrisRecords{};
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
