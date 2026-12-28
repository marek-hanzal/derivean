#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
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

// Sums Melosh (1989) r^-3 ejecta blanket weights over the complete discrete lattice annulus around
// the impact center (including off-tile cells) so border-clipped craters preserve physically consistent
// rim thickness and route the off-tile azimuthal ejecta fraction cleanly into the escape ledger.
[[nodiscard]] inline double computeFullAnnulusMeloshRimWeight(const stratifiedContinuum::StratifiedMatterVolume& volume,
                                                              const ImpactorExcavationSpecification& specification,
                                                              double cavityRadiusMeters,
                                                              double rimOuterRadiusMeters) noexcept {
    if (!(rimOuterRadiusMeters > cavityRadiusMeters) || !(cavityRadiusMeters > 0.0)) {
        return 0.0;
    }
    const double spacing = std::max(volume.columnSpacingMeters, minimumCoupledCellSpacingMeters);
    const auto centerEastLattice = static_cast<std::int64_t>(
        std::floor((specification.impactCenterEastMeters - volume.originEastMeters) / spacing));
    const auto centerNorthLattice = static_cast<std::int64_t>(
        std::floor((specification.impactCenterNorthMeters - volume.originNorthMeters) / spacing));
    const auto searchRadiusCells = static_cast<std::int64_t>(std::ceil(rimOuterRadiusMeters / spacing)) + 1;

    world::CompensatedSum fullAnnulusWeightSum{};
    for (std::int64_t latticeNorth = centerNorthLattice - searchRadiusCells;
         latticeNorth <= centerNorthLattice + searchRadiusCells; ++latticeNorth) {
        const double cellNorthMeters = volume.originNorthMeters + (static_cast<double>(latticeNorth) + 0.5) * spacing;
        const double deltaNorth = cellNorthMeters - specification.impactCenterNorthMeters;
        for (std::int64_t latticeEast = centerEastLattice - searchRadiusCells;
             latticeEast <= centerEastLattice + searchRadiusCells; ++latticeEast) {
            const double cellEastMeters = volume.originEastMeters + (static_cast<double>(latticeEast) + 0.5) * spacing;
            const double radialDistance = std::hypot(cellEastMeters - specification.impactCenterEastMeters, deltaNorth);
            if (radialDistance >= cavityRadiusMeters && radialDistance <= rimOuterRadiusMeters) {
                world::accumulate(fullAnnulusWeightSum, std::pow(cavityRadiusMeters / radialDistance,
                                                                 defaultImpactorEjectaBlanketPowerExponent));
            }
        }
    }
    return world::combined(fullAnnulusWeightSum);
}

inline void clipColumnSpansAgainstParaboloidalCavity(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::size_t beginOffset, std::size_t endOffset,
    double cavityFloorMeters, double cavityDepthMeters, double peakShockDamage, double thermalHeatingKelvin,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    stratifiedContinuum::StratifiedColumnSpanBucket& survivingSpansOut, MultiFluidDetachedDeposit& excavatedDepositOut,
    bool& anyExcavatedOut) {
    using namespace stratifiedContinuum;
    for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
        StratifiedColumnSpan span = volume.spans[spanIndex];
        if (span.topElevationMeters <= cavityFloorMeters) {
            const double shockFactor =
                1.0 / (1.0 + (cavityFloorMeters - span.topElevationMeters) / std::max(cavityDepthMeters, 0.5));
            span.brittleDamageFraction = static_cast<float>(
                std::clamp(static_cast<double>(span.brittleDamageFraction) + peakShockDamage * shockFactor, 0.0, 1.0));
            span.temperatureKelvin = static_cast<float>(static_cast<double>(span.temperatureKelvin) +
                                                        thermalHeatingKelvin * shockFactor * 0.5);
            synchronizeSpanDerivedState(span, catalog);
            survivingSpansOut.push_back(span);
            continue;
        }
        if (span.bottomElevationMeters >= cavityFloorMeters) {
            anyExcavatedOut = true;
            accumulateMultiFluidDetachedMatter(excavatedDepositOut, span, span.solidMassKilogramsPerSquareMeter,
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
        accumulateMultiFluidDetachedMatter(excavatedDepositOut, span, removedSolid, removedFluid, removedSolutes);
        span.topElevationMeters = cavityFloorMeters;
        span.solidMassKilogramsPerSquareMeter -= removedSolid;
        span.poreFluid.carrierFluidMassKilogramsPerSquareMeter -= removedFluid;
        span.brittleDamageFraction =
            static_cast<float>(std::clamp(static_cast<double>(span.brittleDamageFraction) + peakShockDamage, 0.0, 1.0));
        span.temperatureKelvin =
            static_cast<float>(static_cast<double>(span.temperatureKelvin) + thermalHeatingKelvin * 0.5);
        synchronizeSpanDerivedState(span, catalog);
        survivingSpansOut.push_back(span);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
