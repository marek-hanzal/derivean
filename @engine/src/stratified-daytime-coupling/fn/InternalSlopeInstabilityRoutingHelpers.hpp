#pragma once

#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiSpanAirIntervalHelpers.hpp"
#include "stratified-daytime-coupling/schema/CoseismicLoadingForcing.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

struct LandslideRoutedParcel {
    bool active = false;
    bool exportedOffTile = false;
    std::size_t primaryDestinationColumnIndex = 0U;
    double primaryDestinationFloorElevationMeters = std::numeric_limits<double>::infinity();
    std::size_t secondaryDestinationColumnIndex = 0U;
    double secondaryDestinationFloorElevationMeters = std::numeric_limits<double>::infinity();
    bool hasSecondaryDestination = false;
    MultiFluidDetachedDeposit deposit{};
};

[[nodiscard]] inline double computeCoseismicSpatialAttenuation(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::uint32_t eastIndex, std::uint32_t northIndex,
    const CoseismicLoadingForcing& forcing) noexcept {
    if (!(forcing.attenuationRadiusMeters > 0.0)) {
        return 1.0;
    }
    const double eastMeters =
        volume.originEastMeters + (static_cast<double>(eastIndex) + 0.5) * volume.columnSpacingMeters;
    const double northMeters =
        volume.originNorthMeters + (static_cast<double>(northIndex) + 0.5) * volume.columnSpacingMeters;
    const double radialDistance =
        std::hypot(eastMeters - forcing.epicenterEastMeters, northMeters - forcing.epicenterNorthMeters);
    const double normalizedRadius =
        radialDistance / std::max(forcing.attenuationRadiusMeters, minimumCoseismicAttenuationRadiusMeters);
    return 1.0 / (1.0 + normalizedRadius * normalizedRadius);
}

[[nodiscard]] inline double sampleNeighborSlipHorizonElevation(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::size_t neighborColumnIndex,
    std::uint32_t basalMaterialRowIndex, double referenceSlipElevationMeters) noexcept {
    const std::size_t beginOffset = volume.columnSpanOffsets[neighborColumnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[neighborColumnIndex + 1U];
    if (beginOffset >= endOffset) {
        return volume.basalElevationMeters;
    }
    bool foundMatchingHorizon = false;
    double bestElevation = volume.basalElevationMeters;
    double bestDistance = std::numeric_limits<double>::infinity();
    for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
        const auto& span = volume.spans[spanIndex];
        if (span.materialPropertyRowIndex == basalMaterialRowIndex) {
            const double distance = std::abs(span.topElevationMeters - referenceSlipElevationMeters);
            if (distance < bestDistance) {
                bestDistance = distance;
                bestElevation = span.topElevationMeters;
                foundMatchingHorizon = true;
            }
        }
    }
    return foundMatchingHorizon
               ? bestElevation
               : findReachableLandingAirInterval(volume, neighborColumnIndex, referenceSlipElevationMeters)
                     .floorElevationMeters;
}

[[nodiscard]] inline double computeBasalSlipSlopeTangent(const stratifiedContinuum::StratifiedMatterVolume& volume,
                                                         std::size_t columnIndex, std::uint32_t basalMaterialRowIndex,
                                                         double slipElevationMeters,
                                                         double stackTopElevationMeters) noexcept {
    const std::int64_t eastIndex = static_cast<std::int64_t>(columnIndex % volume.columnCountEast);
    const std::int64_t northIndex = static_cast<std::int64_t>(columnIndex / volume.columnCountEast);
    const double spacing = std::max(volume.columnSpacingMeters, minimumCoupledCellSpacingMeters);

    auto sampleAxisSlope = [&](std::int64_t stepEast, std::int64_t stepNorth, bool& hasFreeDownslopeOut) {
        auto trySample = [&](std::int64_t deltaEast, std::int64_t deltaNorth, double& slipHeightOut,
                             double& reachableFloorHeightOut) noexcept -> bool {
            const std::int64_t neighborEast = eastIndex + deltaEast;
            const std::int64_t neighborNorth = northIndex + deltaNorth;
            if (neighborEast < 0 || neighborNorth < 0 ||
                neighborEast >= static_cast<std::int64_t>(volume.columnCountEast) ||
                neighborNorth >= static_cast<std::int64_t>(volume.columnCountNorth)) {
                return false;
            }
            const std::size_t neighborIndex =
                static_cast<std::size_t>(neighborNorth) * static_cast<std::size_t>(volume.columnCountEast) +
                static_cast<std::size_t>(neighborEast);
            slipHeightOut =
                sampleNeighborSlipHorizonElevation(volume, neighborIndex, basalMaterialRowIndex, slipElevationMeters);
            reachableFloorHeightOut =
                findReachableLandingAirInterval(volume, neighborIndex, stackTopElevationMeters).floorElevationMeters;
            return true;
        };

        double negativeSlip = 0.0;
        double negativeFloor = 0.0;
        double positiveSlip = 0.0;
        double positiveFloor = 0.0;
        const bool hasNegative = trySample(-stepEast, -stepNorth, negativeSlip, negativeFloor);
        const bool hasPositive = trySample(stepEast, stepNorth, positiveSlip, positiveFloor);

        const bool negativeLower = hasNegative &&
                                   negativeSlip < slipElevationMeters - minimumLandslideRunoutDropMeters &&
                                   negativeFloor < stackTopElevationMeters - minimumLandslideRunoutDropMeters;
        const bool positiveLower = hasPositive &&
                                   positiveSlip < slipElevationMeters - minimumLandslideRunoutDropMeters &&
                                   positiveFloor < stackTopElevationMeters - minimumLandslideRunoutDropMeters;
        if (!negativeLower && !positiveLower) {
            return 0.0;
        }
        hasFreeDownslopeOut = true;
        if (hasNegative && hasPositive &&
            ((negativeSlip > slipElevationMeters && positiveLower) ||
             (positiveSlip > slipElevationMeters && negativeLower))) {
            return std::abs(negativeSlip - positiveSlip) / (2.0 * spacing);
        }
        const double dropNegative = negativeLower ? (slipElevationMeters - negativeSlip) : 0.0;
        const double dropPositive = positiveLower ? (slipElevationMeters - positiveSlip) : 0.0;
        return std::max(dropNegative, dropPositive) / spacing;
    };

    bool hasFreeDownslope = false;
    const double eastSlope = sampleAxisSlope(1, 0, hasFreeDownslope);
    const double northSlope = sampleAxisSlope(0, 1, hasFreeDownslope);
    return hasFreeDownslope ? std::hypot(eastSlope, northSlope) : 0.0;
}

inline void routeDetachedParcelDownslope(std::size_t sourceColumnIndex, double initialSurfaceElevationMeters,
                                         const stratifiedContinuum::StratifiedMatterVolume& volume,
                                         double effectiveRunoutFriction, std::uint32_t maximumRunoutSteps,
                                         LandslideRoutedParcel& parcelOut) noexcept {
    const double spacing = std::max(volume.columnSpacingMeters, minimumCoupledCellSpacingMeters);
    const std::uint32_t eastCount = volume.columnCountEast;
    const std::uint32_t northCount = volume.columnCountNorth;

    std::size_t currentColumn = sourceColumnIndex;
    double currentElevation = initialSurfaceElevationMeters;
    std::size_t valleyEntryColumn = sourceColumnIndex;
    double valleyEntryElevation = initialSurfaceElevationMeters;
    bool enteredDecelerationZone = false;
    double kineticHeadMeters = 0.0;
    std::int64_t momentumDeltaEast = 0;
    std::int64_t momentumDeltaNorth = 0;

    for (std::uint32_t stepIndex = 0U; stepIndex < maximumRunoutSteps; ++stepIndex) {
        const std::int64_t currentEast = static_cast<std::int64_t>(currentColumn % eastCount);
        const std::int64_t currentNorth = static_cast<std::int64_t>(currentColumn / eastCount);

        bool foundAcceleratingNeighbor = false;
        std::size_t bestNeighborColumn = currentColumn;
        double bestNeighborFloorMeters = currentElevation;
        double bestDropMeters = effectiveRunoutFriction * spacing;
        std::int64_t bestDeltaEast = 0;
        std::int64_t bestDeltaNorth = 0;

        if (!enteredDecelerationZone) {
            for (const auto& [deltaEast, deltaNorth] : stratifiedContinuum::detail::cardinalNeighborOffsets) {
                const std::int64_t neighborEast = currentEast + deltaEast;
                const std::int64_t neighborNorth = currentNorth + deltaNorth;
                if (neighborEast < 0 || neighborNorth < 0 || neighborEast >= static_cast<std::int64_t>(eastCount) ||
                    neighborNorth >= static_cast<std::int64_t>(northCount)) {
                    continue;
                }
                const std::size_t neighborColumn =
                    static_cast<std::size_t>(neighborNorth) * static_cast<std::size_t>(eastCount) +
                    static_cast<std::size_t>(neighborEast);
                const double neighborFloorMeters =
                    findReachableLandingAirInterval(volume, neighborColumn, currentElevation).floorElevationMeters;
                const double dropMeters = currentElevation - neighborFloorMeters;
                if (dropMeters > bestDropMeters) {
                    bestDropMeters = dropMeters;
                    bestNeighborColumn = neighborColumn;
                    bestNeighborFloorMeters = neighborFloorMeters;
                    bestDeltaEast = deltaEast;
                    bestDeltaNorth = deltaNorth;
                    foundAcceleratingNeighbor = true;
                }
            }
        }

        if (foundAcceleratingNeighbor) {
            kineticHeadMeters += bestDropMeters - effectiveRunoutFriction * spacing;
            currentColumn = bestNeighborColumn;
            currentElevation = bestNeighborFloorMeters;
            momentumDeltaEast = bestDeltaEast;
            momentumDeltaNorth = bestDeltaNorth;
            continue;
        }

        // Valley floor / gentle deceleration regime: carry forward along incoming momentum through
        // unobstructed air intervals until kinetic head dissipates or an opposing upslope bank arrests runout.
        if (!enteredDecelerationZone) {
            enteredDecelerationZone = true;
            valleyEntryColumn = currentColumn;
            valleyEntryElevation = currentElevation;
        }
        if (kineticHeadMeters <= 0.0 || (momentumDeltaEast == 0 && momentumDeltaNorth == 0)) {
            break;
        }
        const std::int64_t nextEast = currentEast + momentumDeltaEast;
        const std::int64_t nextNorth = currentNorth + momentumDeltaNorth;
        if (nextEast < 0 || nextNorth < 0 || nextEast >= static_cast<std::int64_t>(eastCount) ||
            nextNorth >= static_cast<std::int64_t>(northCount)) {
            parcelOut.exportedOffTile = true;
            return;
        }
        const std::size_t nextColumn = static_cast<std::size_t>(nextNorth) * static_cast<std::size_t>(eastCount) +
                                       static_cast<std::size_t>(nextEast);
        const double nextFloorMeters =
            findReachableLandingAirInterval(volume, nextColumn, currentElevation).floorElevationMeters;
        const double elevationChangeMeters = nextFloorMeters - currentElevation;
        if (elevationChangeMeters > minimumLandslideRunoutDropMeters) {
            break;
        }
        kineticHeadMeters += (-elevationChangeMeters) - effectiveRunoutFriction * spacing;
        currentColumn = nextColumn;
        currentElevation = nextFloorMeters;
        if (kineticHeadMeters <= 0.0) {
            break;
        }
    }

    parcelOut.exportedOffTile = false;
    parcelOut.primaryDestinationColumnIndex = currentColumn;
    parcelOut.primaryDestinationFloorElevationMeters = currentElevation;
    parcelOut.hasSecondaryDestination = enteredDecelerationZone && (valleyEntryColumn != currentColumn);
    parcelOut.secondaryDestinationColumnIndex = valleyEntryColumn;
    parcelOut.secondaryDestinationFloorElevationMeters = valleyEntryElevation;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
