#pragma once

#include "branchless-math/fn/BranchlessBitMath.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/schema/RegionalSolverWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::regionalLandscape {

namespace detail {

inline void accumulateNonlinearHillslopeEdgeFlux(std::uint32_t firstNodeIndex, std::uint32_t secondNodeIndex,
                                                 float inverseSpacingMeters, float substepOverSpacingSquared,
                                                 RegionalSolverWorkspace& workspace) noexcept {
    const RegionalNodePhysicalInputs& firstInputs = workspace.physicalInputs[firstNodeIndex];
    const RegionalNodePhysicalInputs& secondInputs = workspace.physicalInputs[secondNodeIndex];
    const float edgeSolidMask = std::min(firstInputs.solidCrustMask, secondInputs.solidCrustMask);
    if (!(edgeSolidMask > 0.0f) || firstInputs.isBoundaryOutlet != 0U || secondInputs.isBoundaryOutlet != 0U) {
        return;
    }
    const float firstElevation = workspace.elevationMeters[firstNodeIndex];
    const float secondElevation = workspace.elevationMeters[secondNodeIndex];
    if ((firstInputs.hasSubmergedOceanBaseLevel != 0U && firstElevation <= firstInputs.effectiveBaseLevelMeters) ||
        (secondInputs.hasSubmergedOceanBaseLevel != 0U && secondElevation <= secondInputs.effectiveBaseLevelMeters)) {
        return;
    }

    const float elevationDifference = secondElevation - firstElevation;
    const float slopeMagnitude = std::abs(elevationDifference) * inverseSpacingMeters;
    if (!(slopeMagnitude > 1.0e-6f)) {
        return;
    }

    const float criticalSlope = 0.5f * (firstInputs.criticalSlopeGradient + secondInputs.criticalSlopeGradient);
    const float baseDiffusivity = 0.5f * (firstInputs.hillslopeDiffusivitySquareMetersPerYear +
                                          secondInputs.hillslopeDiffusivitySquareMetersPerYear);
    const float slopeRatio = slopeMagnitude / std::max(criticalSlope, 0.25f);
    const float slopeRatioSquared =
        std::min(slopeRatio * slopeRatio, static_cast<float>(maximumNonlinearSlopeRatioSquared));
    float effectiveDiffusivity = baseDiffusivity / (1.0f - slopeRatioSquared);

    const float dryMassWastingWeight = 0.5f * (firstInputs.dryMassWastingWeight + secondInputs.dryMassWastingWeight);
    const bool triggersDryMassWasting =
        (dryMassWastingWeight > 0.01f) & (slopeMagnitude > static_cast<float>(dryMassWastingCriticalSlopeGradient));
    const float excessSlope = slopeMagnitude - static_cast<float>(dryMassWastingCriticalSlopeGradient);
    const float dryMassWastingAddition = dryMassWastingWeight *
                                         static_cast<float>(dryMassWastingDiffusivitySquareMetersPerYear) *
                                         (1.0f + 4.0f * excessSlope);
    effectiveDiffusivity += branchlessMath::selectBranchlessFloat(triggersDryMassWasting, dryMassWastingAddition, 0.0f);

    const float transferWeight =
        branchlessMath::minimumBranchlessFloat(effectiveDiffusivity * edgeSolidMask * substepOverSpacingSquared,
                                               static_cast<float>(maximumStableExplicitDiffusionNumber));
    const float fluxMeters = transferWeight * elevationDifference;
    workspace.diffusionDeltaBuffer[firstNodeIndex] += fluxMeters;
    workspace.diffusionDeltaBuffer[secondNodeIndex] -= fluxMeters;

    const bool producesTalus =
        triggersDryMassWasting |
        (slopeMagnitude > static_cast<float>(talusProductionCriticalSlopeFraction) * criticalSlope);
    const std::uint32_t downhillNodeIndex =
        branchlessMath::selectBranchlessUint32(elevationDifference > 0.0f, firstNodeIndex, secondNodeIndex);
    workspace.diffusionTalusBuffer[downhillNodeIndex] +=
        branchlessMath::selectBranchlessFloat(producesTalus, branchlessMath::clearSignBitFloat(fluxMeters), 0.0f);
}

} // namespace detail

// Conservative CFL-safe 4-neighbor nonlinear hillslope diffusion, biotic soil creep, dry gravitational mass wasting,
// and scree/talus production (Roering, Kirchner & Dietrich 1999; Gabet et al. 2003; docs/credits.md).
inline void applyNonlinearHillslopeDiffusionAndTalus(std::uint32_t gridSide, double nodeSpacingMeters,
                                                     double stepDurationYears,
                                                     RegionalSolverWorkspace& workspace) noexcept {
    const std::uint32_t nodeCount = gridSide * gridSide;
    const float inverseSpacingMeters = static_cast<float>(1.0 / std::max(nodeSpacingMeters, 1.0));
    const double substepYears = stepDurationYears / static_cast<double>(hillslopeDiffusionSubstepCount);
    const float substepOverSpacingSquared =
        static_cast<float>(substepYears / std::max(nodeSpacingMeters * nodeSpacingMeters, 1.0));

    for (std::uint32_t substepIndex = 0U; substepIndex < hillslopeDiffusionSubstepCount; ++substepIndex) {
        std::fill(workspace.diffusionDeltaBuffer.begin(), workspace.diffusionDeltaBuffer.begin() + nodeCount, 0.0f);
        std::fill(workspace.diffusionTalusBuffer.begin(), workspace.diffusionTalusBuffer.begin() + nodeCount, 0.0f);

        for (std::uint32_t rowIndex = 1U; rowIndex + 1U < gridSide; ++rowIndex) {
            const std::uint32_t rowBase = rowIndex * gridSide;
            for (std::uint32_t columnIndex = 1U; columnIndex + 1U < gridSide; ++columnIndex) {
                const std::uint32_t nodeIndex = rowBase + columnIndex;
                if (columnIndex + 2U < gridSide) {
                    detail::accumulateNonlinearHillslopeEdgeFlux(nodeIndex, nodeIndex + 1U, inverseSpacingMeters,
                                                                 substepOverSpacingSquared, workspace);
                }
                if (rowIndex + 2U < gridSide) {
                    detail::accumulateNonlinearHillslopeEdgeFlux(nodeIndex, nodeIndex + gridSide, inverseSpacingMeters,
                                                                 substepOverSpacingSquared, workspace);
                }
            }
        }

        for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
            const float currentElevation = workspace.elevationMeters[nodeIndex];
            const float deltaMeters = workspace.diffusionDeltaBuffer[nodeIndex];
            const float minimumAllowedElevation = branchlessMath::minimumBranchlessFloat(
                currentElevation, workspace.physicalInputs[nodeIndex].effectiveBaseLevelMeters);
            const float clampedElevation =
                branchlessMath::maximumBranchlessFloat(currentElevation + deltaMeters, minimumAllowedElevation);
            workspace.elevationMeters[nodeIndex] =
                branchlessMath::selectBranchlessFloat(deltaMeters != 0.0f, clampedElevation, currentElevation);

            const float talusAdditionMeters = workspace.diffusionTalusBuffer[nodeIndex];
            const float currentTalus = workspace.talusDepthMeters[nodeIndex];
            const float updatedTalus =
                branchlessMath::minimumBranchlessFloat(currentTalus + talusAdditionMeters, 120.0f);
            workspace.talusDepthMeters[nodeIndex] =
                branchlessMath::selectBranchlessFloat(talusAdditionMeters > 0.0f, updatedTalus, currentTalus);
        }
    }
}

// Parabolic glacial U-trough cross-valley abrasion along active glaciated trunk channels (Harbor 1992, GSA Bulletin
// 104:1364-1375; docs/credits.md). Simultaneous Jacobi accumulation preserves strict determinism.
inline void applyGlacialParabolicTroughWidening(std::uint32_t gridSide, double nodeSpacingMeters,
                                                RegionalSolverWorkspace& workspace) noexcept {
    const std::uint32_t nodeCount = gridSide * gridSide;
    const float cellAreaSquareMeters = static_cast<float>(nodeSpacingMeters * nodeSpacingMeters);
    const float minimumTroughAreaSquareMeters =
        static_cast<float>(glacialMinimumTroughCellCount) * cellAreaSquareMeters;
    const float parabolicShoulderRiseMeters = static_cast<float>(0.72 * nodeSpacingMeters);
    bool anyGlacialAbrasion = false;

    std::fill(workspace.diffusionDeltaBuffer.begin(), workspace.diffusionDeltaBuffer.begin() + nodeCount, 0.0f);
    for (std::uint32_t rowIndex = 1U; rowIndex + 1U < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 1U; columnIndex + 1U < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const RegionalNodePhysicalInputs& nodeInputs = workspace.physicalInputs[nodeIndex];
            if (!(nodeInputs.glacierWeight > 0.10f) || !(nodeInputs.solidCrustMask > 0.0f) ||
                workspace.effectiveDrainageAreaSquareMeters[nodeIndex] < minimumTroughAreaSquareMeters) {
                continue;
            }
            const float centerElevation = workspace.elevationMeters[nodeIndex];
            const float targetShoulderElevation = centerElevation + parabolicShoulderRiseMeters;
            const float troughStrength = std::clamp(
                nodeInputs.glacierWeight * std::min(1.0f, (workspace.effectiveDrainageAreaSquareMeters[nodeIndex] -
                                                           minimumTroughAreaSquareMeters) /
                                                              (3.0f * minimumTroughAreaSquareMeters)),
                0.0f, 1.0f);
            if (!(troughStrength > 1.0e-4f)) {
                continue;
            }
            const std::uint32_t cardinalNeighbors[4U]{nodeIndex - 1U, nodeIndex + 1U, nodeIndex - gridSide,
                                                      nodeIndex + gridSide};
            bool carvedAnyWall = false;
            for (const std::uint32_t neighborIndex : cardinalNeighbors) {
                const RegionalNodePhysicalInputs& neighborInputs = workspace.physicalInputs[neighborIndex];
                if (neighborInputs.isBoundaryOutlet != 0U || !(neighborInputs.solidCrustMask > 0.0f)) {
                    continue;
                }
                const float excessHeight = workspace.elevationMeters[neighborIndex] - targetShoulderElevation;
                if (!(excessHeight > 0.0f)) {
                    continue;
                }
                const float abrasionMeters = std::min(
                    excessHeight * static_cast<float>(glacialParabolicWideningFraction) * troughStrength, 10.0f);
                workspace.diffusionDeltaBuffer[neighborIndex] =
                    std::max(workspace.diffusionDeltaBuffer[neighborIndex], abrasionMeters);
                const float wallWeight = troughStrength * std::min(1.0f, excessHeight / 60.0f);
                workspace.glacialTroughWeight[neighborIndex] =
                    std::max(workspace.glacialTroughWeight[neighborIndex], 0.70f * wallWeight);
                carvedAnyWall = true;
                anyGlacialAbrasion = true;
            }
            if (carvedAnyWall) {
                workspace.glacialTroughWeight[nodeIndex] =
                    std::max(workspace.glacialTroughWeight[nodeIndex], troughStrength);
            }
        }
    }

    if (!anyGlacialAbrasion) {
        return;
    }
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const float abrasionMeters = workspace.diffusionDeltaBuffer[nodeIndex];
        if (!(abrasionMeters > 0.0f)) {
            continue;
        }
        const RegionalNodePhysicalInputs& nodeInputs = workspace.physicalInputs[nodeIndex];
        const float floorElevation =
            std::min(workspace.elevationMeters[nodeIndex], nodeInputs.effectiveBaseLevelMeters);
        const float updatedElevation = std::max(workspace.elevationMeters[nodeIndex] - abrasionMeters, floorElevation);
        const float actualAbrasion = std::max(0.0f, workspace.elevationMeters[nodeIndex] - updatedElevation);
        workspace.elevationMeters[nodeIndex] = updatedElevation;
        workspace.glacialReliefDeltaMeters[nodeIndex] -= actualAbrasion;
        workspace.sedimentAlluviumDepthMeters[nodeIndex] =
            std::max(0.0f, workspace.sedimentAlluviumDepthMeters[nodeIndex] - actualAbrasion);
    }
}

} // namespace derivean::engine::regionalLandscape
