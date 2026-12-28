#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalWeatheringCollapseHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/schema/ImpactorExcavationSpecification.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

[[nodiscard]] inline double sampleImpactReferenceElevationMeters(
    const stratifiedContinuum::StratifiedMatterVolume& volume,
    const ImpactorExcavationSpecification& specification) noexcept {
    if (specification.useExplicitReferenceElevation) {
        return specification.explicitReferenceElevationMeters;
    }
    const double spacing = std::max(volume.columnSpacingMeters, minimumCoupledCellSpacingMeters);
    const auto rawEast = static_cast<std::int64_t>(
        std::floor((specification.impactCenterEastMeters - volume.originEastMeters) / spacing));
    const auto rawNorth = static_cast<std::int64_t>(
        std::floor((specification.impactCenterNorthMeters - volume.originNorthMeters) / spacing));
    const auto clampedEast = static_cast<std::uint32_t>(
        std::clamp<std::int64_t>(rawEast, 0, static_cast<std::int64_t>(volume.columnCountEast) - 1));
    const auto clampedNorth = static_cast<std::uint32_t>(
        std::clamp<std::int64_t>(rawNorth, 0, static_cast<std::int64_t>(volume.columnCountNorth) - 1));
    const std::size_t centerColumnIndex =
        static_cast<std::size_t>(clampedNorth) * static_cast<std::size_t>(volume.columnCountEast) + clampedEast;
    return computeStratifiedColumnTopElevationMeters(volume, centerColumnIndex);
}

inline void clipColumnSpansAgainstParaboloidalCavity(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::size_t beginOffset, std::size_t endOffset,
    double cavityFloorMeters, double cavityDepthMeters, double peakShockDamage, double thermalHeatingKelvin,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    std::vector<stratifiedContinuum::StratifiedColumnSpan>& survivingSpansOut,
    stratifiedContinuum::detail::DetachedTalusDeposit& excavatedDepositOut, bool& anyExcavatedOut) {
    using namespace stratifiedContinuum;
    for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
        StratifiedColumnSpan span = volume.spans[spanIndex];
        if (span.topElevationMeters <= cavityFloorMeters) {
            const double shockFactor =
                1.0 / (1.0 + (cavityFloorMeters - span.topElevationMeters) / std::max(cavityDepthMeters, 0.5));
            span.brittleDamageFraction =
                std::clamp(span.brittleDamageFraction + peakShockDamage * shockFactor, 0.0, 1.0);
            span.temperatureKelvin += thermalHeatingKelvin * shockFactor * 0.5;
            synchronizeSpanDerivedState(span, catalog);
            survivingSpansOut.push_back(span);
            continue;
        }
        if (span.bottomElevationMeters >= cavityFloorMeters) {
            anyExcavatedOut = true;
            stratifiedContinuum::detail::accumulateDetachedMatter(
                excavatedDepositOut, span, span.solidMassKilogramsPerSquareMeter,
                span.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter);
            continue;
        }
        anyExcavatedOut = true;
        const double spanThickness = span.topElevationMeters - span.bottomElevationMeters;
        const double removedFraction =
            std::clamp((span.topElevationMeters - cavityFloorMeters) / std::max(spanThickness, 1.0e-12), 0.0, 1.0);
        const double removedSolid = span.solidMassKilogramsPerSquareMeter * removedFraction;
        const double removedFluid = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter * removedFraction;
        std::array<double, maximumReactiveSoluteSpeciesCount> removedSolutes{};
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            removedSolutes[speciesIndex] =
                span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * removedFraction;
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] -= removedSolutes[speciesIndex];
        }
        stratifiedContinuum::detail::accumulateDetachedMatter(excavatedDepositOut, span, removedSolid, removedFluid,
                                                              removedSolutes);
        span.topElevationMeters = cavityFloorMeters;
        span.solidMassKilogramsPerSquareMeter -= removedSolid;
        span.poreFluid.carrierFluidMassKilogramsPerSquareMeter -= removedFluid;
        span.brittleDamageFraction = std::clamp(span.brittleDamageFraction + peakShockDamage, 0.0, 1.0);
        span.temperatureKelvin += thermalHeatingKelvin * 0.5;
        synchronizeSpanDerivedState(span, catalog);
        survivingSpansOut.push_back(span);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
