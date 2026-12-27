#include "regional-landscape/fn/SolveRegionalLandscapeTile.hpp"

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/RegionalDrainageGraph.hpp"
#include "regional-landscape/fn/RegionalFastScapeStep.hpp"
#include "regional-landscape/fn/RegionalMassConservation.hpp"
#include "regional-landscape/fn/RegionalPriorityFlood.hpp"
#include "regional-landscape/fn/RegionalTileInitialization.hpp"
#include "regional-landscape/schema/RegionalSolverWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::regionalLandscape {
namespace {

struct ThreadLocalRegionalSolverState {
    RegionalSolverWorkspace workspace{};
    RegionalStructuralSiteCaches structuralCaches{};
};

[[nodiscard]] double evaluateApronBoundaryRelaxation(std::uint32_t rowIndex, std::uint32_t columnIndex) noexcept {
    const std::uint32_t edgeDistance = std::min(
        {rowIndex, columnIndex, regionalTileGridSide - 1U - rowIndex, regionalTileGridSide - 1U - columnIndex});
    if (edgeDistance >= regionalTileOuterRelaxationCells) {
        return 1.0;
    }
    return detail::regionalSmoothStep(0.0, static_cast<double>(regionalTileOuterRelaxationCells),
                                      static_cast<double>(edgeDistance));
}

[[nodiscard]] float computeNodeLocalSlope(const std::vector<float>& elevationMeters, std::uint32_t rowIndex,
                                          std::uint32_t columnIndex, float inverseDoubleSpacing) noexcept {
    const std::uint32_t leftColumn = columnIndex > 0U ? (columnIndex - 1U) : 0U;
    const std::uint32_t rightColumn =
        columnIndex + 1U < regionalTileGridSide ? (columnIndex + 1U) : (regionalTileGridSide - 1U);
    const std::uint32_t downRow = rowIndex > 0U ? (rowIndex - 1U) : 0U;
    const std::uint32_t upRow = rowIndex + 1U < regionalTileGridSide ? (rowIndex + 1U) : (regionalTileGridSide - 1U);

    const float gradientU = (elevationMeters[rowIndex * regionalTileGridSide + rightColumn] -
                             elevationMeters[rowIndex * regionalTileGridSide + leftColumn]) *
                            inverseDoubleSpacing;
    const float gradientV = (elevationMeters[upRow * regionalTileGridSide + columnIndex] -
                             elevationMeters[downRow * regionalTileGridSide + columnIndex]) *
                            inverseDoubleSpacing;
    return std::hypot(gradientU, gradientV);
}

} // namespace

RegionalLandscapeTileData solveRegionalLandscapeTile(const RegionalLandscapeTileKey& tileKey,
                                                     const RegionalTileSolveInputs& solveInputs) {
    RegionalLandscapeTileData result{};
    result.gridSide = regionalTileGridSide;
    result.coreOffset = regionalTileApronCells;
    result.coreCells = regionalTileCoreCells;
    if (solveInputs.grid == nullptr || solveInputs.sourceColumns == nullptr || solveInputs.queryContext == nullptr ||
        solveInputs.queryContext->processFields == nullptr || !solveInputs.queryContext->processFields->valid) {
        return result;
    }

    const double nodeSpacingMeters = computeRegionalTileCenterNodeSpacingMeters(tileKey, solveInputs.planetRadiusMeters,
                                                                                solveInputs.tilesPerCubeFace);
    result.nodeSpacingMeters = nodeSpacingMeters;

    thread_local ThreadLocalRegionalSolverState threadLocalState{};
    RegionalSolverWorkspace& workspace = threadLocalState.workspace;
    workspace.ensureAllocated(regionalTileNodeCount);

    if (!initializeRegionalLandscapeTile(tileKey, solveInputs, nodeSpacingMeters, workspace,
                                         threadLocalState.structuralCaches)) {
        result.uniformZero = true;
        return result;
    }

    // Coupled deterministic physical landscape evolution:
    // Every step runs Priority-Flood -> Freeman MFD -> topological downstream-to-upstream implicit FastScape
    // stream-power + Airy tectonic surface uplift -> alluvial deposition -> glacial U-trough abrasion -> Roering
    // nonlinear hillslope diffusion.
    for (std::uint32_t stepIndex = 0U; stepIndex < landscapeEvolutionStepCount; ++stepIndex) {
        computePriorityFloodRouting(regionalTileGridSide, workspace);
        executeRegionalFastScapeEvolutionStep(regionalTileGridSide, nodeSpacingMeters, evolutionStepDurationYears,
                                              solveInputs.planetSeed, workspace);
    }

    // Capture genuine pre-redistribution closed-basin lake depths so the local zero-mean box-filter shift cannot
    // falsely flood open-draining incised mountain valleys with spurious box-filter puddles.
    computePriorityFloodRouting(regionalTileGridSide, workspace);
    std::copy(workspace.lakeWaterDepthMeters.begin(), workspace.lakeWaterDepthMeters.begin() + regionalTileNodeCount,
              workspace.diffusionDeltaBuffer.begin());

    // Strictly causal local zero-mean mass-conserving redistribution (r = 10 cells) restores exact column-mean mass
    // around authoritative H_L6 while preserving interfluves above H_L6 and incised valleys below H_L6.
    applyCausalLocalMassConservingRedistribution(regionalTileGridSide, workspace);

    // Final Priority-Flood & Freeman MFD drainage pass synchronizes lakeWaterDepthMeters and drainageAreaLog with the
    // final redistributed elevation surface.
    computePriorityFloodRouting(regionalTileGridSide, workspace);
    buildEightDirectionReceiverGraphAndTopologicalStack(regionalTileGridSide, nodeSpacingMeters, workspace);
    accumulateRegionalDrainageDischarge(regionalTileGridSide, nodeSpacingMeters, workspace);

    result.uniformZero = false;
    result.nodes.resize(regionalTileNodeCount);
    const float inverseDoubleSpacing = static_cast<float>(0.5 / std::max(nodeSpacingMeters, 1.0));
    const double cellAreaSquareMeters = nodeSpacingMeters * nodeSpacingMeters;
    // Grid-discretization channel-rendering thresholds (14..180 cells for valley channels, 45..350 cells for trunks).
    const double channelAreaLogLower = std::log10(std::max(1.0, 14.0 * cellAreaSquareMeters));
    const double channelAreaLogUpper = std::log10(std::max(10.0, 180.0 * cellAreaSquareMeters));
    const double trunkAreaLogLower = std::log10(std::max(1.0, 45.0 * cellAreaSquareMeters));
    const double trunkAreaLogUpper = std::log10(std::max(10.0, 350.0 * cellAreaSquareMeters));

    for (std::uint32_t rowIndex = 0U; rowIndex < regionalTileGridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * regionalTileGridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < regionalTileGridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const RegionalNodePhysicalInputs& nodeInputs = workspace.physicalInputs[nodeIndex];
            const double apronRelaxation = evaluateApronBoundaryRelaxation(rowIndex, columnIndex);
            const double totalDeltaMeters = (static_cast<double>(workspace.elevationMeters[nodeIndex]) -
                                             static_cast<double>(nodeInputs.macroElevationMeters)) *
                                            apronRelaxation;
            const double localSlope = static_cast<double>(
                computeNodeLocalSlope(workspace.elevationMeters, rowIndex, columnIndex, inverseDoubleSpacing));

            const float effectiveArea = workspace.effectiveDrainageAreaSquareMeters[nodeIndex];
            const double drainageAreaLog =
                effectiveArea > 0.0f ? std::log10(std::max(1.0, static_cast<double>(effectiveArea))) : 0.0;
            const double incisionDepthMeters =
                std::max(0.0, -static_cast<double>(workspace.fluvialIncisionDeltaMeters[nodeIndex]));
            const double channelAreaWeight =
                effectiveArea > 0.0f
                    ? detail::regionalSmoothStep(channelAreaLogLower, channelAreaLogUpper, drainageAreaLog)
                    : 0.0;
            const double trunkWeight =
                effectiveArea > 0.0f ? detail::regionalSmoothStep(trunkAreaLogLower, trunkAreaLogUpper, drainageAreaLog)
                                     : 0.0;
            const double valleyChannelWeight =
                channelAreaWeight * detail::regionalSmoothStep(10.0, 75.0, incisionDepthMeters + 16.0 * trunkWeight);

            const double alluviumDepth = std::max<double>(0.0, workspace.sedimentAlluviumDepthMeters[nodeIndex]);
            const double talusDepth = std::max<double>(0.0, workspace.talusDepthMeters[nodeIndex]);
            const double slopeRockExposure = detail::regionalSmoothStep(0.16, 0.48, localSlope);
            const double incisionRockExposure = detail::regionalSmoothStep(35.0, 175.0, incisionDepthMeters) *
                                                detail::regionalSmoothStep(0.08, 0.25, localSlope);
            const double burialSuppression =
                (1.0 - 0.72 * detail::regionalSmoothStep(0.8, 8.0, alluviumDepth) * (1.0 - slopeRockExposure)) *
                (1.0 - 0.55 * detail::regionalSmoothStep(2.0, 18.0, talusDepth) * (1.0 - slopeRockExposure));
            const double glacialWallRockExposure = 0.75 *
                                                   static_cast<double>(workspace.glacialTroughWeight[nodeIndex]) *
                                                   detail::regionalSmoothStep(0.08, 0.28, localSlope);
            const double exposedBedrockWeight = std::clamp(
                std::max({slopeRockExposure * burialSuppression, incisionRockExposure,
                          0.55 * static_cast<double>(nodeInputs.faultFractureWeight), glacialWallRockExposure,
                          0.85 * static_cast<double>(nodeInputs.volcanicCalderaWeight),
                          0.45 * static_cast<double>(nodeInputs.volcanicConeWeight)}) *
                    static_cast<double>(nodeInputs.solidCrustMask),
                0.0, 1.0);

            const double genuineBasinLakeDepthMeters =
                std::min(std::max<double>(0.0, workspace.diffusionDeltaBuffer[nodeIndex]),
                         std::max<double>(0.0, workspace.lakeWaterDepthMeters[nodeIndex]));
            const double exportedLakeWaterDepthMeters =
                genuineBasinLakeDepthMeters * static_cast<double>(nodeInputs.solidCrustMask) *
                detail::regionalSmoothStep(0.02, 0.20, static_cast<double>(nodeInputs.localRunoffWeight)) *
                apronRelaxation;
            result.nodes[nodeIndex] = RegionalLandscapeNode{
                .elevationDeltaMeters = static_cast<float>(totalDeltaMeters),
                .constructiveVolcanicDeltaMeters = static_cast<float>(
                    static_cast<double>(nodeInputs.constructiveVolcanicDeltaMeters) * apronRelaxation),
                .fluvialIncisionDeltaMeters = static_cast<float>(
                    static_cast<double>(workspace.fluvialIncisionDeltaMeters[nodeIndex]) * apronRelaxation),
                .glacialReliefDeltaMeters = static_cast<float>(
                    static_cast<double>(workspace.glacialReliefDeltaMeters[nodeIndex]) * apronRelaxation),
                .drainageAreaLog = static_cast<float>(drainageAreaLog),
                .sedimentAlluviumDepthMeters = static_cast<float>(alluviumDepth),
                .talusDepthMeters = static_cast<float>(talusDepth),
                .lakeWaterDepthMeters = static_cast<float>(exportedLakeWaterDepthMeters),
                .exposedBedrockResistanceNormalized =
                    packRegionalUnitWeight(workspace.dynamicBedrockResistance[nodeIndex]),
                .exposedBedrockWeightNormalized = packRegionalUnitWeight(exposedBedrockWeight),
                .valleyChannelWeightNormalized = packRegionalUnitWeight(valleyChannelWeight),
                .faultFractureWeightNormalized = packRegionalUnitWeight(nodeInputs.faultFractureWeight),
                .glacialTroughWeightNormalized = packRegionalUnitWeight(workspace.glacialTroughWeight[nodeIndex]),
                .volcanicConeWeightNormalized = packRegionalUnitWeight(nodeInputs.volcanicConeWeight),
                .volcanicCalderaWeightNormalized = packRegionalUnitWeight(nodeInputs.volcanicCalderaWeight),
                .reservedPadding = 0U,
            };
        }
    }
    return result;
}

} // namespace derivean::engine::regionalLandscape
