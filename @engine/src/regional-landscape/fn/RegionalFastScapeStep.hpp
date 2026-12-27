#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalDrainageGraph.hpp"
#include "regional-landscape/fn/RegionalHillslopeDiffusion.hpp"
#include "regional-landscape/fn/RegionalLithologyAndErodibility.hpp"
#include "regional-landscape/schema/RegionalSolverWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::regionalLandscape {

// Single coupled FastScape implicit n=1 stream-power dissection (driven by Freeman MFD drainage area over global 3D
// tectonic/structural/volcanic relief) + Yuan/Davy-Lague alluvial deposition + Harbor glacial U-trough widening +
// Roering nonlinear hillslope diffusion step in O(N) (Braun & Willett 2013; Freeman 1991; Yuan et al. 2019;
// Harbor 1992; Roering et al. 1999; docs/credits.md).
inline void executeRegionalFastScapeEvolutionStep(std::uint32_t gridSide, double nodeSpacingMeters,
                                                  double stepDurationYears, std::uint64_t planetSeed,
                                                  RegionalSolverWorkspace& workspace) noexcept {
    const std::uint32_t nodeCount = gridSide * gridSide;
    const float cellAreaSquareMeters = static_cast<float>(nodeSpacingMeters * nodeSpacingMeters);
    const float stepDurationFloat = static_cast<float>(stepDurationYears);
    const float glacialBoostSpan = static_cast<float>(glacialErodibilityMultiplier - 1.0);

    buildEightDirectionReceiverGraphAndTopologicalStack(gridSide, nodeSpacingMeters, workspace);
    accumulateRegionalDrainageDischarge(gridSide, nodeSpacingMeters, workspace);

    auto& elevation = workspace.elevationMeters;
    auto& routedElevation = workspace.routedElevationMeters;
    auto& erodedDepth = workspace.erodedDepthMeters;
    auto& sedimentFlux = workspace.sedimentFluxCubicMeters;
    auto& alluviumDepth = workspace.sedimentAlluviumDepthMeters;
    const auto& physicalInputs = workspace.physicalInputs;
    const auto& receivers = workspace.receiverNodeIndices;
    const auto& receiverDistances = workspace.receiverDistanceMeters;
    const auto& stack = workspace.topologicalStack;

    std::fill(erodedDepth.begin(), erodedDepth.begin() + nodeCount, 0.0f);
    std::fill(sedimentFlux.begin(), sedimentFlux.begin() + nodeCount, 0.0f);

    // Forward pass (receivers before donors): exact closed-form implicit n = 1 stream-power incision (U = 0 inside
    // tiles because constructive tectonic fold/fault/volcanic relief is global 3D world-space, preventing tile walls).
    for (const std::uint32_t nodeIndex : stack) {
        const RegionalNodePhysicalInputs& nodeInputs = physicalInputs[nodeIndex];
        const RegionalDynamicRockProperties rock = evaluateRegionalDynamicErodibilityAndResistance(
            nodeInputs, elevation[nodeIndex], alluviumDepth[nodeIndex], planetSeed);
        workspace.dynamicBedrockResistance[nodeIndex] = rock.bedrockResistance;

        const std::uint32_t receiverIndex = receivers[nodeIndex];
        if (receiverIndex == nodeIndex || !(nodeInputs.solidCrustMask > 0.0f)) {
            continue;
        }
        const float effectiveArea = workspace.effectiveDrainageAreaSquareMeters[nodeIndex];
        // Montgomery & Dietrich (1988) channel-head threshold + Sklar & Dietrich (2001) alluvial sediment-cover
        // saturation + causal celerity cap keeping the 6-step hyperbolic domain of dependence strictly inside the
        // 22-cell apron margin (zero tile-boundary cliff or comb artifacts).
        const float channelExcessArea = std::max(
            0.0f, effectiveArea - static_cast<float>(channelInitiationAreaCellThreshold) * cellAreaSquareMeters);
        const float saturationArea = static_cast<float>(saturatedIncisionDrainageAreaCells) * cellAreaSquareMeters;
        const float saturatedArea = channelExcessArea > 0.0f
                                        ? (channelExcessArea * saturationArea) / (channelExcessArea + saturationArea)
                                        : 0.0f;
        const float glacialBoost = 1.0f + glacialBoostSpan * nodeInputs.glacierWeight;
        const float rawImplicitCoefficient =
            saturatedArea > 0.0f
                ? (rock.erodibilityPerYear * glacialBoost * std::sqrt(saturatedArea) * stepDurationFloat) /
                      std::max(receiverDistances[nodeIndex], 1.0f)
                : 0.0f;
        const float implicitCoefficient =
            std::min(rawImplicitCoefficient, static_cast<float>(maximumCausalImplicitStepCoefficient));

        const float preIncisionElevation = elevation[nodeIndex];
        const float receiverElevation = elevation[receiverIndex];
        const float solvedElevation =
            (preIncisionElevation + implicitCoefficient * receiverElevation) / (1.0f + implicitCoefficient);
        const float minimumFloorElevation =
            std::min(elevation[nodeIndex], std::max(receiverElevation, nodeInputs.effectiveBaseLevelMeters));
        const float updatedElevation = std::max(solvedElevation, minimumFloorElevation);
        const float incisedDepthMeters = std::max(0.0f, preIncisionElevation - updatedElevation);

        elevation[nodeIndex] = updatedElevation;
        const float nextRoutedFloor =
            std::max(routedElevation[receiverIndex] + priorityFloodSpillSlopeIncrementMeters,
                     std::nextafter(routedElevation[receiverIndex], std::numeric_limits<float>::infinity()));
        routedElevation[nodeIndex] = std::max(updatedElevation, nextRoutedFloor);
        erodedDepth[nodeIndex] = incisedDepthMeters;

        if (incisedDepthMeters > 0.0f) {
            alluviumDepth[nodeIndex] = std::max(0.0f, alluviumDepth[nodeIndex] - incisedDepthMeters);
            const float glacialNumerator = nodeInputs.glacierWeight * static_cast<float>(glacialErodibilityMultiplier);
            const float glacialShare = glacialNumerator > 0.0f
                                           ? glacialNumerator / ((1.0f - nodeInputs.glacierWeight) + glacialNumerator)
                                           : 0.0f;
            workspace.fluvialIncisionDeltaMeters[nodeIndex] -= incisedDepthMeters * (1.0f - glacialShare);
            workspace.glacialReliefDeltaMeters[nodeIndex] -= incisedDepthMeters * glacialShare;
        }
    }

    // Reverse pass (donors to receivers): mass-consistent Yuan et al. (2019) / Davy & Lague (2009) alluvial deposition.
    for (std::size_t reverseIndex = stack.size(); reverseIndex > 0U; --reverseIndex) {
        const std::uint32_t nodeIndex = stack[reverseIndex - 1U];
        sedimentFlux[nodeIndex] += erodedDepth[nodeIndex] * cellAreaSquareMeters;
        const std::uint32_t receiverIndex = receivers[nodeIndex];
        const RegionalNodePhysicalInputs& nodeInputs = physicalInputs[nodeIndex];
        if (receiverIndex == nodeIndex || !(nodeInputs.solidCrustMask > 0.0f)) {
            continue;
        }
        const float effectiveArea = workspace.effectiveDrainageAreaSquareMeters[nodeIndex];
        if (effectiveArea > 0.0f && sedimentFlux[nodeIndex] > 0.0f) {
            const float slope = std::max(0.0f, (elevation[nodeIndex] - elevation[receiverIndex]) /
                                                   std::max(receiverDistances[nodeIndex], 1.0f));
            const float lakeDepth = workspace.lakeWaterDepthMeters[nodeIndex];
            const float transportCapacity =
                lakeDepth > 0.0f
                    ? 0.0f
                    : static_cast<float>(sedimentTransportCapacityCoefficient) * effectiveArea *
                          std::max(slope, static_cast<float>(minimumEffectiveSlopeGradient)) * stepDurationFloat;
            if (sedimentFlux[nodeIndex] > transportCapacity) {
                const float gentleSlopeGate =
                    lakeDepth > 0.0f ? 1.0f : static_cast<float>(1.0 - detail::regionalSmoothStep(0.02, 0.08, slope));
                const float fraction =
                    static_cast<float>(lakeDepth > 0.0f ? lakeDepositionFraction : alluvialDepositionFraction) *
                    gentleSlopeGate;
                const float rawDepositMeters =
                    (fraction * (sedimentFlux[nodeIndex] - transportCapacity)) / cellAreaSquareMeters;
                float maximumDepositMeters = 0.0f;
                if (lakeDepth > 0.0f) {
                    maximumDepositMeters = std::min(8.0f, 0.25f * lakeDepth);
                } else {
                    // Slope-monotone deposition cap: never build an alluvial dam above the lowest upstream donor
                    // (prevents explicit deposition-shock speed-bumps on low-slope plains).
                    const std::uint32_t donorBegin = workspace.donorOffsets[nodeIndex];
                    const std::uint32_t donorEnd = workspace.donorOffsets[nodeIndex + 1U];
                    if (donorBegin < donorEnd) {
                        float minimumDonorElevation = std::numeric_limits<float>::infinity();
                        for (std::uint32_t donorSlot = donorBegin; donorSlot < donorEnd; ++donorSlot) {
                            minimumDonorElevation =
                                std::min(minimumDonorElevation, elevation[workspace.donorNodeIndices[donorSlot]]);
                        }
                        const float safeHeadroom = std::max(0.0f, minimumDonorElevation - elevation[nodeIndex]);
                        maximumDepositMeters = std::min(4.0f, 0.25f * safeHeadroom);
                    }
                }
                const float depositMeters = std::min(rawDepositMeters, maximumDepositMeters);
                if (depositMeters > 0.0f) {
                    elevation[nodeIndex] += depositMeters;
                    alluviumDepth[nodeIndex] = std::min(alluviumDepth[nodeIndex] + depositMeters, 250.0f);
                    workspace.fluvialIncisionDeltaMeters[nodeIndex] += depositMeters;
                    sedimentFlux[nodeIndex] =
                        std::max(0.0f, sedimentFlux[nodeIndex] - depositMeters * cellAreaSquareMeters);
                }
            }
        }
        sedimentFlux[receiverIndex] += sedimentFlux[nodeIndex];
    }

    applyGlacialParabolicTroughWidening(gridSide, nodeSpacingMeters, workspace);
    applyNonlinearHillslopeDiffusionAndTalus(gridSide, nodeSpacingMeters, stepDurationYears, workspace);
}

} // namespace derivean::engine::regionalLandscape
