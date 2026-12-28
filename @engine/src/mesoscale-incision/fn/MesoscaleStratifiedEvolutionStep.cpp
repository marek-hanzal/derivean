#include "mesoscale-incision/fn/MesoscaleStratifiedEvolutionStep.hpp"

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/ApplyMesoscaleHillslopeTransport.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceFluidHelpers.hpp"
#include "mesoscale-incision/schema/MesoscaleTileSolverWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::mesoscaleIncision {

namespace {

[[nodiscard]] EvaluatedHorizonProperties sampleNodeStratigraphy(const DifferentialIncisionTile& tile,
                                                                const MesoscaleIncisionParameters& parameters,
                                                                std::uint32_t nodeIndex, double localEastMeters,
                                                                double localNorthMeters, double elevationMeters,
                                                                std::uint32_t* outHorizonIndex,
                                                                double* outDistanceToLowerContactMeters) noexcept {
    if (tile.horizonProfiles.empty()) {
        if (outHorizonIndex != nullptr) {
            *outHorizonIndex = 0U;
        }
        if (outDistanceToLowerContactMeters != nullptr) {
            *outDistanceToLowerContactMeters = 1.0e9;
        }
        return EvaluatedHorizonProperties{};
    }
    const std::uint32_t profileIndex =
        nodeIndex < tile.nodeProfileIndices.size() ? tile.nodeProfileIndices[nodeIndex] : 0U;
    const StratifiedHorizonProfile& profile =
        tile.horizonProfiles[std::min<std::size_t>(profileIndex, tile.horizonProfiles.size() - 1U)];
    const double shiftedElevationMeters = nodeIndex < tile.nodeProfileTopElevationMeters.size()
                                              ? (elevationMeters - tile.nodeProfileTopElevationMeters[nodeIndex])
                                              : elevationMeters;
    const brittleDiscontinuity::TectonicStrainRegimeInput& activeRegime =
        nodeIndex < tile.nodeRegimeInputs.size() ? tile.nodeRegimeInputs[nodeIndex] : tile.baseRegimeInput;
    const glm::dvec3 beddingNormalUnit = nodeIndex < tile.nodeRegimeInputs.size()
                                             ? activeRegime.crustMaterialOriginDirection
                                             : tile.radialUpUnitDirection;
    return sampleExposedHorizonAtElevation(
        profile, localEastMeters, localNorthMeters, shiftedElevationMeters, tile.structuralEvaluations[nodeIndex],
        tile.eastUnitDirection, tile.northUnitDirection, beddingNormalUnit, activeRegime.principalStrikeUnitDirection,
        activeRegime.signedHorizontalConvergencePerSecond, parameters.carrierFluidDensityKilogramsPerCubicMeter,
        parameters.carrierFluidDynamicViscosityPascalSeconds, parameters.surfaceGravityMetersPerSecondSquared,
        outHorizonIndex, outDistanceToLowerContactMeters);
}

} // namespace

void executeMesoscaleStratifiedEvolutionStep(DifferentialIncisionTile& tile,
                                             const MesoscaleIncisionParameters& parameters,
                                             const MesoscaleRoutingGraph& routingGraph) {
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    if (gridSide == 0U || routingGraph.topologicalStack.size() != nodeCount) {
        return;
    }

    const double cellAreaSquareMeters = tile.nodeSpacingMeters * tile.nodeSpacingMeters;
    const double halfSpanMeters = 0.5 * static_cast<double>(gridSide - 1U) * tile.nodeSpacingMeters;

    auto& workspace = detail::acquireMesoscaleTileSolverWorkspace();
    workspace.preStepElevationMeters.assign(tile.surfaceElevationMeters.begin(), tile.surfaceElevationMeters.end());
    workspace.incisedDepthMeters.assign(nodeCount, 0.0);
    workspace.sedimentFluxCubicMeters.assign(nodeCount, 0.0);
    workspace.nodeDiffusivity.assign(nodeCount, minimumHillslopeDiffusivitySquareMetersPerYear);
    workspace.nodeCriticalSlope.assign(nodeCount, 1.0);
    workspace.upliftVolumeIncrements.assign(nodeCount, 0.0);
    const auto& preStepElevationMeters = workspace.preStepElevationMeters;
    auto& incisedDepthMeters = workspace.incisedDepthMeters;
    auto& sedimentFluxCubicMeters = workspace.sedimentFluxCubicMeters;
    auto& nodeDiffusivity = workspace.nodeDiffusivity;
    auto& nodeCriticalSlope = workspace.nodeCriticalSlope;
    auto& upliftVolumeIncrements = workspace.upliftVolumeIncrements;

    // Forward pass (receivers before donors): horizon-contact-splitting implicit stream-power incision.
    for (const std::uint32_t nodeIndex : routingGraph.topologicalStack) {
        const std::uint32_t rowIndex = nodeIndex / gridSide;
        const std::uint32_t columnIndex = nodeIndex % gridSide;
        const double localEastMeters = static_cast<double>(columnIndex) * tile.nodeSpacingMeters - halfSpanMeters;
        const double localNorthMeters = static_cast<double>(rowIndex) * tile.nodeSpacingMeters - halfSpanMeters;
        const bool isPinned = detail::isPinnedOrOutletTileNode(tile, rowIndex, columnIndex, nodeIndex);

        const double preElevationMeters = preStepElevationMeters[nodeIndex];
        const double upliftMeters =
            (!isPinned && nodeIndex < tile.tectonicUpliftRateMetersPerYear.size())
                ? std::max(0.0, tile.tectonicUpliftRateMetersPerYear[nodeIndex]) * parameters.stepDurationYears
                : 0.0;
        upliftVolumeIncrements[nodeIndex] = upliftMeters * cellAreaSquareMeters;

        const double liftedElevationMeters = preElevationMeters + upliftMeters;
        const std::uint32_t receiverIndex = routingGraph.receiverNodeIndices[nodeIndex];
        const double receiverSolvedElevationMeters = tile.surfaceElevationMeters[receiverIndex];
        const double nodeDischargeCubicMetersPerSecond =
            routingGraph.accumulatedDischargeCubicMetersPerSecond[nodeIndex];
        const double effectiveDrainageAreaEquivalent =
            nodeDischargeCubicMetersPerSecond / std::max(referenceRunoffDischargeRateMetersPerSecond, 1.0e-12);

        const double glacierFraction = nodeIndex < tile.glacierPresenceFraction.size()
                                           ? std::clamp(tile.glacierPresenceFraction[nodeIndex], 0.0, 1.0)
                                           : 0.0;
        const double vegetationFraction = nodeIndex < tile.vegetationCoverFraction.size()
                                              ? std::clamp(tile.vegetationCoverFraction[nodeIndex], 0.0, 1.0)
                                              : 0.0;
        const double sappingBoost =
            (parameters.enableSeepageSappingCoupling && nodeIndex < tile.subsurfaceFluidTable.seepageFaces.size())
                ? tile.subsurfaceFluidTable.seepageFaces[nodeIndex].sappingErodibilityMultiplier
                : 1.0;
        const double alluviumBoost = 1.0 + (maximumAlluviumErodibilityMultiplier - 1.0) *
                                               std::clamp(tile.alluviumDepthMeters[nodeIndex] / 4.0, 0.0, 1.0);
        const double climateAndProcessFactor = (1.0 + (glacialAbrasionErodibilityMultiplier - 1.0) * glacierFraction) *
                                               (1.0 - maximumVegetationIncisionAttenuation * vegetationFraction) *
                                               sappingBoost * alluviumBoost;

        double currentElevationMeters = liftedElevationMeters;
        const double minimumFloorMeters = std::min(
            liftedElevationMeters, std::max(receiverSolvedElevationMeters, tile.baseLevelElevationMeters[nodeIndex]));
        const bool canIncise = !isPinned && receiverIndex != nodeIndex &&
                               preElevationMeters > preStepElevationMeters[receiverIndex] &&
                               liftedElevationMeters > minimumFloorMeters && effectiveDrainageAreaEquivalent > 0.0;

        std::uint32_t exposedHorizonIndex = 0U;
        double distanceToLowerContactMeters = 1.0e9;
        EvaluatedHorizonProperties currentRock =
            sampleNodeStratigraphy(tile, parameters, nodeIndex, localEastMeters, localNorthMeters,
                                   currentElevationMeters, &exposedHorizonIndex, &distanceToLowerContactMeters);

        if (canIncise) {
            const double dischargeFactor = std::pow(effectiveDrainageAreaEquivalent, streamPowerDischargeExponent) /
                                           std::max(routingGraph.receiverDistanceMeters[nodeIndex], 1.0);
            double remainingDurationYears = parameters.stepDurationYears;

            // Split implicit step at stratigraphic horizon contacts so thin competent caprocks are never skipped.
            for (std::uint32_t crossingIndex = 0U;
                 crossingIndex < maximumHorizonCrossingsPerImplicitStep && remainingDurationYears > 1.0e-6;
                 ++crossingIndex) {
                const double ratePerYear =
                    currentRock.streamPowerErodibilityPerYear * climateAndProcessFactor * dischargeFactor;
                if (!(ratePerYear > 0.0)) {
                    break;
                }
                const double implicitCoefficient = ratePerYear * remainingDurationYears;
                const double trialElevationMeters =
                    (currentElevationMeters + implicitCoefficient * receiverSolvedElevationMeters) /
                    (1.0 + implicitCoefficient);
                const double contactElevationMeters = currentElevationMeters - distanceToLowerContactMeters;

                if (distanceToLowerContactMeters > 1.0e-5 && distanceToLowerContactMeters < 1.0e8 &&
                    contactElevationMeters > minimumFloorMeters && trialElevationMeters < contactElevationMeters) {
                    const double numerator = currentElevationMeters - contactElevationMeters;
                    const double denominator = ratePerYear * (contactElevationMeters - receiverSolvedElevationMeters);
                    const double consumedYears = denominator > 0.0 ? (numerator / denominator) : remainingDurationYears;
                    remainingDurationYears = std::max(0.0, remainingDurationYears - consumedYears);
                    currentElevationMeters = contactElevationMeters;
                    currentRock = sampleNodeStratigraphy(tile, parameters, nodeIndex, localEastMeters, localNorthMeters,
                                                         currentElevationMeters - 1.0e-4, &exposedHorizonIndex,
                                                         &distanceToLowerContactMeters);
                } else {
                    currentElevationMeters = std::max(trialElevationMeters, minimumFloorMeters);
                    remainingDurationYears = 0.0;
                }
            }
        }

        const double erodedMeters = std::max(0.0, liftedElevationMeters - currentElevationMeters);
        tile.surfaceElevationMeters[nodeIndex] = currentElevationMeters;
        tile.alluviumDepthMeters[nodeIndex] = std::max(0.0, tile.alluviumDepthMeters[nodeIndex] - erodedMeters);
        incisedDepthMeters[nodeIndex] = erodedMeters;
        tile.exposedHorizonIndices[nodeIndex] = exposedHorizonIndex;
        tile.evaluatedErodibilityPerYear[nodeIndex] =
            currentRock.streamPowerErodibilityPerYear * climateAndProcessFactor;
        tile.evaluatedCriticalSlopeGradient[nodeIndex] = currentRock.criticalHillslopeGradient;
        nodeDiffusivity[nodeIndex] = currentRock.hillslopeDiffusivitySquareMetersPerYear;
        nodeCriticalSlope[nodeIndex] = currentRock.criticalHillslopeGradient;
    }

    tile.cumulativeUpliftVolumeCubicMeters += detail::computeCompensatedExactSum(upliftVolumeIncrements);

    // Reverse pass (donors to receivers): conservative Yuan et al. (2019) alluvial deposition and exact outlet export.
    double stepExportedSedimentCubicMeters = 0.0;
    for (std::size_t reverseIndex = routingGraph.topologicalStack.size(); reverseIndex > 0U; --reverseIndex) {
        const std::uint32_t nodeIndex = routingGraph.topologicalStack[reverseIndex - 1U];
        sedimentFluxCubicMeters[nodeIndex] += incisedDepthMeters[nodeIndex] * cellAreaSquareMeters;
        const std::uint32_t receiverIndex = routingGraph.receiverNodeIndices[nodeIndex];
        if (receiverIndex == nodeIndex) {
            stepExportedSedimentCubicMeters += sedimentFluxCubicMeters[nodeIndex];
            continue;
        }
        const double nodeElevation = tile.surfaceElevationMeters[nodeIndex];
        const double slope = std::max(0.0, (nodeElevation - tile.surfaceElevationMeters[receiverIndex]) /
                                               std::max(routingGraph.receiverDistanceMeters[nodeIndex], 1.0));
        const double effectiveArea = routingGraph.accumulatedDischargeCubicMetersPerSecond[nodeIndex] /
                                     std::max(referenceRunoffDischargeRateMetersPerSecond, 1.0e-12);
        const double capacityCubicMeters =
            sedimentTransportCapacityFactor * effectiveArea * std::max(slope, 1.0e-4) * parameters.stepDurationYears;

        if (sedimentFluxCubicMeters[nodeIndex] > capacityCubicMeters &&
            !detail::isPinnedOrOutletTileNode(tile, nodeIndex / gridSide, nodeIndex % gridSide, nodeIndex)) {
            const double excessFlux = sedimentFluxCubicMeters[nodeIndex] - capacityCubicMeters;
            double minimumDonorElevation = std::numeric_limits<double>::infinity();
            for (std::uint32_t slot = routingGraph.donorOffsets[nodeIndex];
                 slot < routingGraph.donorOffsets[nodeIndex + 1U]; ++slot) {
                minimumDonorElevation =
                    std::min(minimumDonorElevation, tile.surfaceElevationMeters[routingGraph.donorNodeIndices[slot]]);
            }
            const double headroomMeters =
                std::isfinite(minimumDonorElevation) ? std::max(0.0, minimumDonorElevation - nodeElevation) : 0.0;
            const double rawDepositMeters = (alluvialDepositionRelaxationFraction * excessFlux) / cellAreaSquareMeters;
            const double depositMeters = std::min(rawDepositMeters, 0.25 * headroomMeters);
            if (depositMeters > 0.0) {
                tile.surfaceElevationMeters[nodeIndex] += depositMeters;
                tile.alluviumDepthMeters[nodeIndex] =
                    std::min(tile.alluviumDepthMeters[nodeIndex] + depositMeters, 150.0);
                sedimentFluxCubicMeters[nodeIndex] =
                    std::max(0.0, sedimentFluxCubicMeters[nodeIndex] - depositMeters * cellAreaSquareMeters);
            }
        }
        sedimentFluxCubicMeters[receiverIndex] += sedimentFluxCubicMeters[nodeIndex];
    }
    tile.cumulativeBoundarySedimentExportCubicMeters += stepExportedSedimentCubicMeters;

    applyMesoscaleHillslopeTransport(tile, parameters, nodeDiffusivity, nodeCriticalSlope);
}

} // namespace derivean::engine::mesoscaleIncision
