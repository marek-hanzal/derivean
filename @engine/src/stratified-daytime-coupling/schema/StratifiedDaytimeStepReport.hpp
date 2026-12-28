#pragma once

#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-daytime-coupling/schema/CollapsedDebrisRecord.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeMassInventory.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDirtyRegionMask.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"

#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Complete conservation diagnostics, physical process tallies, and selective dirty-region mask
// produced by one coupled DayTime step over StratifiedMatterVolume and surface-flow state.
struct StratifiedDaytimeStepReport {
    bool stepAccepted = false;
    double maximumRelativeMassError = 0.0;
    double maximumSubstepRelativeMassError = 0.0;
    double absoluteTotalMassResidualKilograms = 0.0;

    CoupledDaytimeMassInventory inventoryBefore{};
    CoupledDaytimeMassInventory inventoryAfter{};
    CoupledDaytimeBoundaryFluxes stepBoundaryFluxes{};
    stratifiedContinuum::StratifiedInternalPhaseTransfers stepInternalPhaseTransfers{};

    double infiltratedRainfallFluidMassKilograms = 0.0;
    double infiltratedSurfaceFlowFluidMassKilograms = 0.0;
    double lateralBankImbibedFluidMassKilograms = 0.0;
    double springDischargedFluidMassKilograms = 0.0;
    double springMouthPrecipitatedSolidMassKilograms = 0.0;
    double springMouthSolidifiedFluidMassKilograms = 0.0;

    std::uint64_t landslideDetachedColumnCount = 0U;
    double landslideMovedSolidMassKilograms = 0.0;
    double minimumSlopeFactorOfSafety = std::numeric_limits<double>::infinity();

    std::uint64_t coseismicCollapsedSpanCount = 0U;
    std::uint64_t coseismicFracturedSpanCount = 0U;
    std::vector<CollapsedDebrisRecord> collapsedDebrisRecords{};

    double aerodynamicDeflatedSolidMassKilograms = 0.0;
    double impactorExcavatedSolidMassKilograms = 0.0;
    double impactorDepositedRimSolidMassKilograms = 0.0;

    simulation::surfaceFlow::SurfaceFlowLedger surfaceFlowLedger{};
    StratifiedDirtyRegionMask dirtyRegionMask{};
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
