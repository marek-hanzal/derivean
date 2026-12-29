#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedContinuum::detail {

struct PreparedSpanHydraulics {
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    double midpointElevationMeters = 0.0;
    double thicknessMeters = 0.0;
    double saturatedPermeabilitySquareMeters = 0.0;
    double effectiveSaturationFraction = 0.0;
    double relativePermeability = 0.0;
    double fluidDensityKilogramsPerCubicMeter = referenceFluidDensityKilogramsPerCubicMeter;
    double dynamicViscosityPascalSeconds = 1.0e-3;
    double capillaryHeadMeters = 0.0;
    double totalHydraulicHeadMeters = 0.0;
    double availableFluidMassKilogramsPerSquareMeter = 0.0;
    double remainingPoreVolumeDepthMeters = 0.0;
    double exposedLateralHeightRatio = 0.0;
    bool isTopSpanInColumn = false;
    bool isSaturated = false;
    bool isEffectivelyDry = true;
    bool isIsolatedDry = false;
};

[[nodiscard]] inline bool hasNoAdjacentFluidInNeighborhood(std::size_t columnIndex, std::size_t beginOffset,
                                                           std::size_t endOffset, std::size_t spanIndex,
                                                           const StratifiedMatterVolume& volume) noexcept {
    const auto spanHasFluid = [&](std::size_t index) noexcept {
        return volume.spans[index].poreFluid.carrierFluidMassKilogramsPerSquareMeter > 0.0;
    };
    if ((spanIndex > beginOffset && spanHasFluid(spanIndex - 1U)) ||
        (spanIndex + 1U < endOffset && spanHasFluid(spanIndex + 1U))) {
        return false;
    }
    bool anyNeighborHasFluid = false;
    forEachValidCardinalNeighborColumn(columnIndex, volume, [&](std::int64_t, std::int64_t, std::size_t neighborCol) {
        for (std::size_t index = volume.columnSpanOffsets[neighborCol];
             !anyNeighborHasFluid && index < volume.columnSpanOffsets[neighborCol + 1U]; ++index) {
            anyNeighborHasFluid = spanHasFluid(index);
        }
    });
    return !anyNeighborHasFluid;
}

struct SymmetricContactTransfer {
    std::size_t donorSpanIndex = 0U;
    std::size_t receiverSpanIndex = 0U;
    std::uint32_t donorCarrierFluidRowIndex = 0U;
    double rawFluidVolumeDepthTransferMeters = 0.0;
    double rawFluidMassTransferKilogramsPerSquareMeter = 0.0;
};

[[nodiscard]] inline double computeSeriesHarmonicPermeabilitySquareMeters(
    double firstThicknessMeters, double firstPermeabilitySquareMeters, double secondThicknessMeters,
    double secondPermeabilitySquareMeters) noexcept {
    if (firstPermeabilitySquareMeters <= 0.0 || secondPermeabilitySquareMeters <= 0.0) {
        return 0.0;
    }
    const double totalThickness = firstThicknessMeters + secondThicknessMeters;
    const double seriesResistance = (firstThicknessMeters / firstPermeabilitySquareMeters) +
                                    (secondThicknessMeters / secondPermeabilitySquareMeters);
    return seriesResistance > 0.0 ? (totalThickness / seriesResistance) : 0.0;
}

// Evaluates exact symmetric contact flux between touching spans using canonical (lowIndex, highIndex) ordering
// so rawTransfer(u, v) == rawTransfer(v, u) bitwise regardless of worker thread order.
// Forbids miscible transfer between two non-empty spans carrying distinct carrier fluid rows.
[[nodiscard]] inline SymmetricContactTransfer evaluateSymmetricSpanContactTransfer(
    std::size_t firstSpanIndex, std::size_t secondSpanIndex, double centerDistanceMeters,
    double faceAreaToCellAreaRatio, bool isVerticalContact, double substepDeltaSeconds,
    const std::vector<StratifiedColumnSpan>& spans, const std::vector<PreparedSpanHydraulics>& hydraulics,
    const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    SymmetricContactTransfer transfer{};
    if (centerDistanceMeters <= 1.0e-9 || faceAreaToCellAreaRatio <= 0.0 || substepDeltaSeconds <= 0.0) {
        return transfer;
    }
    const std::size_t lowIndex = std::min(firstSpanIndex, secondSpanIndex);
    const std::size_t highIndex = std::max(firstSpanIndex, secondSpanIndex);
    const PreparedSpanHydraulics& lowState = hydraulics[lowIndex];
    const PreparedSpanHydraulics& highState = hydraulics[highIndex];
    if (lowState.isEffectivelyDry && highState.isEffectivelyDry) {
        return transfer;
    }
    if (!lowState.isEffectivelyDry && !highState.isEffectivelyDry &&
        lowState.carrierFluidPropertyRowIndex != highState.carrierFluidPropertyRowIndex) {
        return transfer;
    }

    const double headDifferenceMeters = lowState.totalHydraulicHeadMeters - highState.totalHydraulicHeadMeters;
    if (std::abs(headDifferenceMeters) <= minimumEquilibriumHeadGradientPerMeter * centerDistanceMeters) {
        return transfer;
    }

    const std::size_t donorIndex = headDifferenceMeters > 0.0 ? lowIndex : highIndex;
    const std::size_t receiverIndex = headDifferenceMeters > 0.0 ? highIndex : lowIndex;
    const PreparedSpanHydraulics& donorState = hydraulics[donorIndex];
    const PreparedSpanHydraulics& receiverState = hydraulics[receiverIndex];
    if (donorState.isEffectivelyDry || donorState.availableFluidMassKilogramsPerSquareMeter <= 0.0 ||
        receiverState.remainingPoreVolumeDepthMeters <= 0.0) {
        return transfer;
    }

    const double interfacePermeabilitySquareMeters =
        isVerticalContact
            ? computeSeriesHarmonicPermeabilitySquareMeters(
                  lowState.thicknessMeters, lowState.saturatedPermeabilitySquareMeters, highState.thicknessMeters,
                  highState.saturatedPermeabilitySquareMeters)
            : computeSeriesHarmonicPermeabilitySquareMeters(1.0, lowState.saturatedPermeabilitySquareMeters, 1.0,
                                                            highState.saturatedPermeabilitySquareMeters);
    const double upwindRelativePermeability = donorState.relativePermeability;
    if (interfacePermeabilitySquareMeters <= 0.0 || upwindRelativePermeability <= 0.0) {
        return transfer;
    }

    // For a dry receiver being intruded by donor carrier fluid, interface viscosity follows the intruding donor fluid.
    const double interfaceViscosity =
        receiverState.isEffectivelyDry
            ? donorState.dynamicViscosityPascalSeconds
            : 0.5 * (lowState.dynamicViscosityPascalSeconds + highState.dynamicViscosityPascalSeconds);
    const double donorDensity = donorState.fluidDensityKilogramsPerCubicMeter;
    const double hydraulicConductivityMetersPerSecond =
        (interfacePermeabilitySquareMeters * upwindRelativePermeability * donorDensity *
         catalog.surfaceGravityMetersPerSecondSquared) /
        std::max(interfaceViscosity, minimumDynamicViscosityPascalSeconds);
    const double darcyFluxMetersPerSecond =
        hydraulicConductivityMetersPerSecond * (std::abs(headDifferenceMeters) / centerDistanceMeters);
    double fluidVolumeDepthTransferMeters = darcyFluxMetersPerSecond * substepDeltaSeconds * faceAreaToCellAreaRatio;

    const StratifiedColumnSpan& donorSpan = spans[donorIndex];
    const StratifiedColumnSpan& receiverSpan = spans[receiverIndex];
    const SolidMatrixPropertyRow receiverSolidRow = evaluateEffectiveSolidMatrixRow(receiverSpan, catalog);
    const CarrierFluidPropertyRow& intrudingFluidRow =
        resolveCarrierFluidRow(catalog, donorState.carrierFluidPropertyRowIndex);

    if (!receiverState.isSaturated) {
        const double targetHeadForReceiver =
            donorState.isSaturated
                ? donorState.totalHydraulicHeadMeters
                : 0.5 * (donorState.totalHydraulicHeadMeters + receiverState.totalHydraulicHeadMeters);
        const double targetCapillaryHeadMeters = targetHeadForReceiver - receiverState.midpointElevationMeters;
        if (targetCapillaryHeadMeters < 0.0) {
            const double targetEffectiveSaturation = computeVanGenuchtenInverseEffectiveSaturation(
                targetCapillaryHeadMeters, receiverSolidRow, intrudingFluidRow);
            const double mobilePorosityDepth =
                receiverSpan.porosityFraction * receiverState.thicknessMeters *
                (1.0 - std::clamp(receiverSolidRow.residualSaturationFraction, 0.0, 0.90));
            const double receiverEquilibriumVolumeDepth =
                mobilePorosityDepth *
                std::max(0.0, targetEffectiveSaturation - receiverState.effectiveSaturationFraction);
            fluidVolumeDepthTransferMeters =
                std::min(fluidVolumeDepthTransferMeters,
                         maximumPairwiseEquilibriumTransferFraction * receiverEquilibriumVolumeDepth);
        }
    }

    if (!donorState.isSaturated) {
        const SolidMatrixPropertyRow donorSolidRow = evaluateEffectiveSolidMatrixRow(donorSpan, catalog);
        const double midpointHead =
            0.5 * (donorState.totalHydraulicHeadMeters + receiverState.totalHydraulicHeadMeters);
        const double targetDonorCapillaryHead = midpointHead - donorState.midpointElevationMeters;
        if (targetDonorCapillaryHead < 0.0) {
            const double targetDonorEffectiveSaturation = computeVanGenuchtenInverseEffectiveSaturation(
                targetDonorCapillaryHead, donorSolidRow, intrudingFluidRow);
            const double mobilePorosityDepth = donorSpan.porosityFraction * donorState.thicknessMeters *
                                               (1.0 - std::clamp(donorSolidRow.residualSaturationFraction, 0.0, 0.90));
            const double donorEquilibriumVolumeDepth =
                mobilePorosityDepth *
                std::max(0.0, donorState.effectiveSaturationFraction - targetDonorEffectiveSaturation);
            fluidVolumeDepthTransferMeters =
                std::min(fluidVolumeDepthTransferMeters,
                         maximumPairwiseEquilibriumTransferFraction * donorEquilibriumVolumeDepth);
        }
    }

    transfer.donorSpanIndex = donorIndex;
    transfer.receiverSpanIndex = receiverIndex;
    transfer.donorCarrierFluidRowIndex = donorState.carrierFluidPropertyRowIndex;
    transfer.rawFluidVolumeDepthTransferMeters = std::max(0.0, fluidVolumeDepthTransferMeters);
    transfer.rawFluidMassTransferKilogramsPerSquareMeter = transfer.rawFluidVolumeDepthTransferMeters * donorDensity;
    return transfer;
}

inline void accumulateSoluteAdvection(double fluidMassTransferred, double donorTotalFluidMass,
                                      const std::array<double, maximumReactiveSoluteSpeciesCount>& donorSoluteMasses,
                                      std::array<double, maximumReactiveSoluteSpeciesCount>& deltaSoluteMasses,
                                      double signMultiplier) noexcept {
    if (fluidMassTransferred <= 0.0 || donorTotalFluidMass <= 0.0) {
        return;
    }
    const double transferredFraction = std::clamp(fluidMassTransferred / donorTotalFluidMass, 0.0, 1.0);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        deltaSoluteMasses[speciesIndex] += signMultiplier * (donorSoluteMasses[speciesIndex] * transferredFraction);
    }
}

template <typename ContactAction>
void visitCanonicalSpanContacts(std::size_t columnIndex, std::size_t spanIndex, const StratifiedMatterVolume& volume,
                                ContactAction&& action) noexcept {
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    const StratifiedColumnSpan& span = volume.spans[spanIndex];

    if (spanIndex > beginOffset) {
        const StratifiedColumnSpan& belowSpan = volume.spans[spanIndex - 1U];
        if (span.bottomElevationMeters <= belowSpan.topElevationMeters + verticalContactToleranceMeters) {
            const double centerDistance = 0.5 * ((span.topElevationMeters - span.bottomElevationMeters) +
                                                 (belowSpan.topElevationMeters - belowSpan.bottomElevationMeters));
            action(spanIndex - 1U, centerDistance, 1.0, true);
        }
    }
    if (spanIndex + 1U < endOffset) {
        const StratifiedColumnSpan& aboveSpan = volume.spans[spanIndex + 1U];
        if (aboveSpan.bottomElevationMeters <= span.topElevationMeters + verticalContactToleranceMeters) {
            const double centerDistance = 0.5 * ((span.topElevationMeters - span.bottomElevationMeters) +
                                                 (aboveSpan.topElevationMeters - aboveSpan.bottomElevationMeters));
            action(spanIndex + 1U, centerDistance, 1.0, true);
        }
    }

    for (const auto& [deltaEast, deltaNorth] : cardinalNeighborOffsets) {
        forEachOverlappingNeighborSpan(columnIndex, span, volume, deltaEast, deltaNorth,
                                       [&](std::size_t neighborSpanIndex, double overlapHeightMeters) {
                                           const double areaRatio =
                                               overlapHeightMeters / std::max(volume.columnSpacingMeters, 1.0e-3);
                                           action(neighborSpanIndex, volume.columnSpacingMeters, areaRatio, false);
                                       });
    }
}

} // namespace derivean::engine::stratifiedContinuum::detail
