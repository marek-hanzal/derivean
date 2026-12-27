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

// Single coupled Braun & Willett (2013) / Whipple & Tucker (1999) topological downstream-to-upstream implicit
// stream-power step z_i^{n+1} = (z_i^n + U_i * dt + C * z_{r(i)}^{n+1}) / (1 + C) with Airy-compensated Willett &
// Brandon (2002) convergence-driven surface uplift U_i, Freeman (1991) MFD drainage area, Yuan et al. (2019) / Davy &
// Lague (2009) alluvial deposition, Harbor (1992) glacial U-trough abrasion, and Roering et al. (1999) nonlinear
// hillslope diffusion in strict O(N).
inline void executeRegionalFastScapeEvolutionStep(std::uint32_t gridSide, double nodeSpacingMeters,
                                                  double stepDurationYears, std::uint64_t planetSeed,
                                                  RegionalSolverWorkspace& workspace) {
    const std::uint32_t nodeCount = gridSide * gridSide;
    const float cellAreaSquareMeters = static_cast<float>(nodeSpacingMeters * nodeSpacingMeters);
    const float stepDurationFloat = static_cast<float>(stepDurationYears);
    const float glacialBoostSpan = static_cast<float>(glacialErodibilityMultiplier - 1.0);

    buildEightDirectionReceiverGraphAndTopologicalStack(gridSide, nodeSpacingMeters, workspace);
    accumulateRegionalDrainageDischarge(gridSide, nodeSpacingMeters, workspace);

    auto& elevation = workspace.elevationMeters;
    auto& preIncisionElevation = workspace.preIncisionElevationMeters;
    auto& routedElevation = workspace.routedElevationMeters;
    auto& erodedDepth = workspace.erodedDepthMeters;
    auto& sedimentFlux = workspace.sedimentFluxCubicMeters;
    auto& alluviumDepth = workspace.sedimentAlluviumDepthMeters;
    const auto& physicalInputs = workspace.physicalInputs;
    const auto& receivers = workspace.receiverNodeIndices;
    const auto& receiverDistances = workspace.receiverDistanceMeters;
    const auto& stack = workspace.topologicalStack;

    // Snapshot pre-step elevations so downward-only subaerial checks compare pre-step geometry consistently across
    // closed depressions while stream-power incision solves implicitly against already-updated z_{r(i)}^{n+1}.
    std::copy(elevation.begin(), elevation.begin() + nodeCount, preIncisionElevation.begin());
    std::fill(erodedDepth.begin(), erodedDepth.begin() + nodeCount, 0.0f);
    std::fill(sedimentFlux.begin(), sedimentFlux.begin() + nodeCount, 0.0f);

    // Forward pass (strict receivers-before-donors topological stack): downward-only Braun & Willett (2013) implicit
    // stream-power incision using already-solved receiver elevation z_{r(i)}^{n+1} + Airy tectonic surface uplift U_i.
    for (const std::uint32_t nodeIndex : stack) {
        const RegionalNodePhysicalInputs& nodeInputs = physicalInputs[nodeIndex];
        const float preElevation = preIncisionElevation[nodeIndex];
        const RegionalDynamicRockProperties rock = evaluateRegionalDynamicErodibilityAndResistance(
            nodeInputs, preElevation, alluviumDepth[nodeIndex], planetSeed);
        workspace.dynamicBedrockResistance[nodeIndex] = rock.bedrockResistance;

        if (!(nodeInputs.solidCrustMask > 0.0f)) {
            continue;
        }
        const float upliftMeters =
            std::max(0.0f, nodeInputs.tectonicUpliftRateMetersPerYear) * stepDurationFloat * nodeInputs.solidCrustMask;
        // Pin only genuine submerged ocean base-level outlets at sea level; advance subaerial tile-perimeter outlets
        // by their local tectonic surface uplift so arbitrary cube-tile boundaries never create artificial horst
        // cliffs.
        const bool isSubmergedOceanOutlet =
            nodeInputs.hasSubmergedOceanBaseLevel != 0U && preElevation <= nodeInputs.effectiveBaseLevelMeters;
        if (isSubmergedOceanOutlet) {
            routedElevation[nodeIndex] = preElevation;
            continue;
        }
        if (nodeInputs.isBoundaryOutlet != 0U) {
            const float liftedBoundaryElevation = preElevation + upliftMeters;
            elevation[nodeIndex] = liftedBoundaryElevation;
            routedElevation[nodeIndex] = liftedBoundaryElevation;
            continue;
        }

        const float liftedElevation = preElevation + upliftMeters;
        const std::uint32_t receiverIndex = receivers[nodeIndex];
        const float receiverPreElevation = preIncisionElevation[receiverIndex];
        const float receiverSolvedElevation = elevation[receiverIndex];

        // Strict downward-only & subaerial guard: closed depressions, submerged lake floors (lakeWaterDepth > 0), or
        // crater floors routed uphill over a spill rim (preElevation <= receiverPreElevation) receive only uniform rock
        // uplift with zero subaerial stream-power incision (preserving exact depression depth and zero phantom lift).
        if (receiverIndex == nodeIndex || !(preElevation > receiverPreElevation) ||
            !(liftedElevation > receiverSolvedElevation) || workspace.lakeWaterDepthMeters[nodeIndex] > 0.0f) {
            elevation[nodeIndex] = liftedElevation;
            if (receiverIndex != nodeIndex) {
                const float nextRoutedFloor =
                    std::max(routedElevation[receiverIndex] + priorityFloodSpillSlopeIncrementMeters,
                             std::nextafter(routedElevation[receiverIndex], std::numeric_limits<float>::infinity()));
                routedElevation[nodeIndex] = std::max(liftedElevation, nextRoutedFloor);
            } else {
                routedElevation[nodeIndex] = liftedElevation;
            }
            continue;
        }

        const float effectiveArea = workspace.effectiveDrainageAreaSquareMeters[nodeIndex];
        // Montgomery & Dietrich (1988) channel-head area threshold + exact Braun & Willett (2013) / Whipple & Tucker
        // (1999) m = 0.5, n = 1 downstream-to-upstream implicit stream power against solved z_{r(i)}^{n+1}.
        const float channelExcessArea = std::max(
            0.0f, effectiveArea - static_cast<float>(channelInitiationAreaCellThreshold) * cellAreaSquareMeters);
        const float glacialBoost = 1.0f + glacialBoostSpan * nodeInputs.glacierWeight;
        const float implicitCoefficient =
            channelExcessArea > 0.0f
                ? (rock.erodibilityPerYear * glacialBoost * std::sqrt(channelExcessArea) * stepDurationFloat) /
                      std::max(receiverDistances[nodeIndex], 1.0f)
                : 0.0f;

        const float solvedElevation =
            (liftedElevation + implicitCoefficient * receiverSolvedElevation) / (1.0f + implicitCoefficient);
        const float minimumFloorElevation =
            std::min(liftedElevation, std::max(receiverSolvedElevation, nodeInputs.effectiveBaseLevelMeters));
        const float updatedElevation = std::min(liftedElevation, std::max(solvedElevation, minimumFloorElevation));
        const float incisedDepthMeters = std::max(0.0f, liftedElevation - updatedElevation);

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
