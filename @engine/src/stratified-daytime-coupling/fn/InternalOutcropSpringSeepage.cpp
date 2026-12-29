#include "stratified-daytime-coupling/fn/InternalOutcropSpringSeepage.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/FlatColumnBucketArena.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

using namespace derivean::engine::stratifiedContinuum;

namespace {

void computePerchedSpanHeads(const StratifiedMatterVolume& volume, std::size_t beginOffset, std::size_t endOffset,
                             double saturationThreshold, InlineColumnBucket<double, 8U>& spanTotalHeadsOut) {
    const std::size_t localCount = endOffset - beginOffset;
    spanTotalHeadsOut.clear();
    spanTotalHeadsOut.resize(localCount);
    for (std::size_t reverseStep = 0U; reverseStep < localCount; ++reverseStep) {
        const std::size_t localIndex = localCount - 1U - reverseStep;
        const StratifiedColumnSpan& span = volume.spans[beginOffset + localIndex];
        const double midpoint = 0.5 * (span.bottomElevationMeters + span.topElevationMeters);
        const bool saturated = static_cast<double>(span.poreFluid.saturationFraction) >= saturationThreshold;
        if (saturated && localIndex + 1U < localCount) {
            const StratifiedColumnSpan& aboveSpan = volume.spans[beginOffset + localIndex + 1U];
            if (aboveSpan.bottomElevationMeters <= span.topElevationMeters + verticalContactToleranceMeters &&
                static_cast<double>(aboveSpan.poreFluid.saturationFraction) >= saturationThreshold &&
                aboveSpan.carrierFluidPropertyRowIndex == span.carrierFluidPropertyRowIndex) {
                spanTotalHeadsOut[localIndex] = spanTotalHeadsOut[localIndex + 1U];
                continue;
            }
        }
        spanTotalHeadsOut[localIndex] = midpoint;
    }
}

} // namespace

void evaluateColumnOutcropSpringDischarges(std::size_t columnIndex, StratifiedMatterVolume& volume,
                                           const StratifiedContinuumMaterialCatalog& catalog,
                                           const CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                           const PorousSurfaceCouplingParameters& parameters, double stepDeltaSeconds,
                                           std::vector<SpringDischargePacket>& packetsOut,
                                           CoupledDaytimePhaseTransfers& phaseTransfersOut,
                                           double& precipitatedKilogramsOut, double& solidifiedKilogramsOut) {
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    if (beginOffset >= endOffset) {
        return;
    }
    const bool hasValidFlow = surfaceFlowTarget != nullptr && surfaceFlowTarget->isValid();
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const double safeSpacing = std::max(volume.columnSpacingMeters, minimumCoupledCellSpacingMeters);
    const std::int64_t originEast = static_cast<std::int64_t>(columnIndex % volume.columnCountEast);
    const std::int64_t originNorth = static_cast<std::int64_t>(columnIndex / volume.columnCountEast);

    InlineColumnBucket<double, 8U> spanTotalHeads{};
    computePerchedSpanHeads(volume, beginOffset, endOffset, parameters.springSeepageMinimumSaturationFraction,
                            spanTotalHeads);

    for (std::size_t localIndex = 0U; localIndex < (endOffset - beginOffset); ++localIndex) {
        StratifiedColumnSpan& span = volume.spans[beginOffset + localIndex];
        if (static_cast<double>(span.poreFluid.saturationFraction) <
            parameters.springSeepageMinimumSaturationFraction) {
            continue;
        }
        const std::uint32_t fluidRowIndex = clampCarrierFluidRowIndex(span.carrierFluidPropertyRowIndex);
        const auto solidRow = evaluateEffectiveSolidMatrixRow(span, catalog);
        const auto& fluidRow = resolveCarrierFluidRow(catalog, fluidRowIndex);
        const double fluidDensity = std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
        const double thickness =
            std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
        const double midpoint = 0.5 * (span.bottomElevationMeters + span.topElevationMeters);
        const double residualMass = static_cast<double>(span.porosityFraction) * thickness *
                                    std::clamp(solidRow.residualSaturationFraction, 0.0, 0.90) * fluidDensity;
        const double mobileFluid = std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter - residualMass);
        const double conductivity = computeSpanHydraulicConductivityMetersPerSecond(span, catalog, fluidRow, false);
        if (!(mobileFluid > 0.0) || !(conductivity > 0.0)) {
            continue;
        }

        std::array<bool, 4U> directionValid{};
        std::array<bool, 4U> directionToFlow{};
        std::array<std::size_t, 4U> directionFlowCell{};
        std::array<double, 4U> directionRawSeepage{};
        double totalRawSeepage = 0.0;

        for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
            const auto [deltaEast, deltaNorth] = stratifiedContinuum::detail::cardinalNeighborOffsets[directionIndex];
            const std::int64_t neighborEast = originEast + deltaEast;
            const std::int64_t neighborNorth = originNorth + deltaNorth;
            const bool inBounds = neighborEast >= 0 && neighborNorth >= 0 &&
                                  neighborEast < static_cast<std::int64_t>(volume.columnCountEast) &&
                                  neighborNorth < static_cast<std::int64_t>(volume.columnCountNorth);
            double coveredHeight = 0.0;
            std::optional<std::size_t> neighborFlowCell{};
            if (inBounds) {
                stratifiedContinuum::detail::forEachOverlappingNeighborSpan(
                    columnIndex, span, volume, deltaEast, deltaNorth,
                    [&](std::size_t /*neighborSpanIndex*/, double overlapHeight) {
                        coveredHeight += overlapHeight;
                    });
                if (hasValidFlow) {
                    neighborFlowCell = mapStratifiedColumnToSurfaceFlowCellIndex(
                        volume, static_cast<std::uint32_t>(neighborEast), static_cast<std::uint32_t>(neighborNorth),
                        *surfaceFlowTarget);
                    if (neighborFlowCell) {
                        const auto& flowCell = surfaceFlowTarget->state->cells[*neighborFlowCell];
                        if (flowCell.mobileDepthMeters > defaultBankImbibitionMinimumFlowDepthMeters &&
                            (flowCell.bedElevationMeters + flowCell.mobileDepthMeters) >= span.topElevationMeters) {
                            coveredHeight = thickness;
                        }
                    }
                }
            }
            const double exposedHeight = std::max(0.0, thickness - coveredHeight);
            if (exposedHeight <= verticalContactToleranceMeters) {
                continue;
            }
            const double headExcess = std::max(spanTotalHeads[localIndex] - midpoint, 0.5 * exposedHeight);
            const double seepagePerArea = conductivity * (headExcess / safeSpacing) * stepDeltaSeconds *
                                          (exposedHeight / safeSpacing) * fluidDensity;
            if (seepagePerArea > 0.0) {
                const bool compatibleFlow =
                    neighborFlowCell.has_value() && (fluidRowIndex == surfaceFlowTarget->carrierFluidPropertyRowIndex);
                directionValid[directionIndex] = true;
                directionToFlow[directionIndex] = compatibleFlow;
                directionFlowCell[directionIndex] = compatibleFlow ? *neighborFlowCell : 0U;
                directionRawSeepage[directionIndex] = seepagePerArea;
                totalRawSeepage += seepagePerArea;
            }
        }
        if (!(totalRawSeepage > 0.0)) {
            continue;
        }

        const double totalDischargedPerArea =
            totalRawSeepage *
            std::min(1.0, (maximumPairwiseEquilibriumTransferFraction * mobileFluid) / totalRawSeepage);
        const double drainedFraction = std::clamp(
            totalDischargedPerArea / std::max(span.poreFluid.carrierFluidMassKilogramsPerSquareMeter, 1.0e-18), 0.0,
            1.0);
        std::array<double, maximumReactiveSoluteSpeciesCount> dischargedSolutes{};
        span.poreFluid.carrierFluidMassKilogramsPerSquareMeter =
            std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter - totalDischargedPerArea);
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            const double drained =
                span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * drainedFraction;
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] =
                std::max(0.0, span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] - drained);
            dischargedSolutes[speciesIndex] = drained;
        }

        double remainingFluidPerArea = totalDischargedPerArea;
        double spanPrecipitatedKilograms = 0.0;
        double spanSolidifiedKilograms = 0.0;
        applySpringMouthMineralAndMeltPhaseExchange(span, remainingFluidPerArea, dischargedSolutes, catalog, parameters,
                                                    stepDeltaSeconds, cellAreaSquareMeters, phaseTransfersOut,
                                                    spanPrecipitatedKilograms, spanSolidifiedKilograms);
        precipitatedKilogramsOut += spanPrecipitatedKilograms;
        solidifiedKilogramsOut += spanSolidifiedKilograms;
        synchronizeSpanDerivedState(span, catalog);

        for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
            if (!directionValid[directionIndex]) {
                continue;
            }
            const double weight = directionRawSeepage[directionIndex] / totalRawSeepage;
            SpringDischargePacket packet{};
            packet.routesToSurfaceFlowCell = directionToFlow[directionIndex];
            packet.targetFlowCellIndex = directionFlowCell[directionIndex];
            packet.carrierFluidPropertyRowIndex = fluidRowIndex;
            packet.fluidMassKilograms = remainingFluidPerArea * weight * cellAreaSquareMeters;
            packet.fluidDensityKilogramsPerCubicMeter = fluidDensity;
            packet.fluidTemperatureKelvin = static_cast<double>(span.temperatureKelvin);
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                packet.soluteMassKilograms[speciesIndex] =
                    dischargedSolutes[speciesIndex] * weight * cellAreaSquareMeters;
            }
            if (packet.fluidMassKilograms > 0.0) {
                packetsOut.push_back(packet);
            }
        }
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
