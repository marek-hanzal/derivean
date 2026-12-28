#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalWeatheringCollapseHelpers.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/schema/CollapsedDebrisRecord.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

inline void resetAirGapCollapseStateAndFlushTalus(
    stratifiedContinuum::detail::DetachedTalusDeposit& pendingFloorTalus,
    std::vector<stratifiedContinuum::StratifiedColumnSpan>& updatedColumnSpans, double basalElevationMeters,
    double ceilingElevationMeters, const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidPerAreaInOut, double& drainedFluidPerAreaInOut,
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>& drainedSolutesPerAreaInOut,
    bool& cascadeCollapseActiveOut, std::size_t& activeAirGapInsertionIndexOut) {
    cascadeCollapseActiveOut = false;
    if (pendingFloorTalus.hasAnyMass()) {
        stratifiedContinuum::detail::depositTalusAtInsertionIndex(
            pendingFloorTalus, updatedColumnSpans, updatedColumnSpans.size(), basalElevationMeters,
            ceilingElevationMeters, catalog, drainedSolidPerAreaInOut, drainedFluidPerAreaInOut,
            drainedSolutesPerAreaInOut);
    }
    activeAirGapInsertionIndexOut = updatedColumnSpans.size();
}

[[nodiscard]] inline CollapsedDebrisRecord buildCollapsedDebrisRecord(
    std::uint32_t eastIndex, std::uint32_t northIndex, const stratifiedContinuum::StratifiedColumnSpan& span,
    double cellAreaSquareMeters, double horizontalAcceleration, double verticalAcceleration, bool exported) noexcept {
    CollapsedDebrisRecord record{};
    record.sourceColumnEastIndex = eastIndex;
    record.sourceColumnNorthIndex = northIndex;
    record.sourceBottomElevationMeters = span.bottomElevationMeters;
    record.sourceTopElevationMeters = span.topElevationMeters;
    record.materialPropertyRowIndex = span.materialPropertyRowIndex;
    record.carrierFluidPropertyRowIndex = span.poreFluid.carrierFluidPropertyRowIndex;
    record.effectiveSolidGrainDensityKilogramsPerCubicMeter = span.effectiveSolidGrainDensityKilogramsPerCubicMeter;
    record.temperatureKelvin = span.temperatureKelvin;
    record.solidMassKilograms = span.solidMassKilogramsPerSquareMeter * cellAreaSquareMeters;
    record.carrierFluidMassKilograms = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter * cellAreaSquareMeters;
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        record.dissolvedSoluteMassKilograms[speciesIndex] =
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * cellAreaSquareMeters;
    }
    record.launchVelocityEastMetersPerSecond = horizontalAcceleration * coseismicBallisticLaunchVelocityScale;
    record.launchVelocityUpMetersPerSecond = verticalAcceleration * coseismicBallisticLaunchVelocityScale;
    record.exportedFromStratifiedVolume = exported;
    return record;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
