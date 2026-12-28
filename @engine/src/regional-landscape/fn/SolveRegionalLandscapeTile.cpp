// Cohesive regional-tile landscape solver orchestrating coarse initialization, coupled FastScape/diffusion evolution,
// causal mass redistribution, connected-basin horizontal ponded lake resolution, and node packing (283 lines).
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
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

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

    // Resolve each connected ponded closed basin to a single strictly horizontal water-surface elevation (applying
    // climate runoff drawdown as a uniform horizontal level drop rather than fractional per-node depth scaling).
    auto& nodeLakeBasinIndices = workspace.nodeLakeBasinIndices;
    std::fill(nodeLakeBasinIndices.begin(), nodeLakeBasinIndices.begin() + regionalTileNodeCount, std::uint16_t{0U});
    auto& visitedBasinNodes = workspace.priorityFloodClosed;
    std::fill(visitedBasinNodes.begin(), visitedBasinNodes.begin() + regionalTileNodeCount, std::uint8_t{0U});
    auto& floodQueue = workspace.traversalStack;
    auto& componentNodes = workspace.componentNodes;
    constexpr std::array<std::int32_t, 8U> neighborColumnOffsets{-1, 0, 1, -1, 1, -1, 0, 1};
    constexpr std::array<std::int32_t, 8U> neighborRowOffsets{-1, -1, -1, 0, 0, 1, 1, 1};
    const auto gridSideSigned = static_cast<std::int32_t>(regionalTileGridSide);
    for (std::uint32_t seedNodeIndex = 0U; seedNodeIndex < regionalTileNodeCount; ++seedNodeIndex) {
        if (visitedBasinNodes[seedNodeIndex] != 0U || !(workspace.lakeWaterDepthMeters[seedNodeIndex] > 0.0f)) {
            continue;
        }
        visitedBasinNodes[seedNodeIndex] = 1U;
        floodQueue.clear();
        componentNodes.clear();
        floodQueue.push_back(seedNodeIndex);
        while (!floodQueue.empty()) {
            const std::uint32_t currentNodeIndex = floodQueue.back();
            floodQueue.pop_back();
            componentNodes.push_back(currentNodeIndex);
            const auto currentRow = static_cast<std::int32_t>(currentNodeIndex / regionalTileGridSide);
            const auto currentColumn = static_cast<std::int32_t>(
                currentNodeIndex - static_cast<std::uint32_t>(currentRow) * regionalTileGridSide);
            for (std::uint32_t directionIndex = 0U; directionIndex < 8U; ++directionIndex) {
                const std::int32_t neighborRow = currentRow + neighborRowOffsets[directionIndex];
                const std::int32_t neighborColumn = currentColumn + neighborColumnOffsets[directionIndex];
                if (neighborRow < 0 || neighborRow >= gridSideSigned || neighborColumn < 0 ||
                    neighborColumn >= gridSideSigned) {
                    continue;
                }
                const std::uint32_t neighborIndex = static_cast<std::uint32_t>(neighborRow) * regionalTileGridSide +
                                                    static_cast<std::uint32_t>(neighborColumn);
                if (visitedBasinNodes[neighborIndex] == 0U && workspace.lakeWaterDepthMeters[neighborIndex] > 0.0f) {
                    visitedBasinNodes[neighborIndex] = 1U;
                    floodQueue.push_back(neighborIndex);
                }
            }
        }
        double minimumSpillElevation = std::numeric_limits<double>::infinity();
        double minimumBedElevation = std::numeric_limits<double>::infinity();
        double maximumPreRedistributionDepth = 0.0;
        double fillFractionSum = 0.0;
        for (const std::uint32_t memberIndex : componentNodes) {
            const RegionalNodePhysicalInputs& memberInputs = workspace.physicalInputs[memberIndex];
            const double memberElevation = static_cast<double>(workspace.elevationMeters[memberIndex]);
            const double memberPostDepth = static_cast<double>(workspace.lakeWaterDepthMeters[memberIndex]);
            minimumSpillElevation = std::min(minimumSpillElevation, memberElevation + memberPostDepth);
            minimumBedElevation = std::min(minimumBedElevation, memberElevation);
            maximumPreRedistributionDepth = std::max(
                maximumPreRedistributionDepth, std::max<double>(0.0, workspace.diffusionDeltaBuffer[memberIndex]));
            fillFractionSum +=
                static_cast<double>(memberInputs.solidCrustMask) *
                detail::regionalSmoothStep(0.02, 0.20, static_cast<double>(memberInputs.localRunoffWeight));
        }
        const double fullBasinDepth = std::max(0.0, minimumSpillElevation - minimumBedElevation);
        const double meanFillFraction =
            fillFractionSum / static_cast<double>(std::max<std::size_t>(componentNodes.size(), 1U));
        const double horizontalDepthCap = std::min(fullBasinDepth, maximumPreRedistributionDepth) * meanFillFraction;
        if (!(horizontalDepthCap > 1.0e-3) || result.lakeBasinSurfaceElevationsMeters.size() >= 65'534U) {
            continue;
        }
        const double horizontalLakeSurfaceElevation = minimumBedElevation + horizontalDepthCap;
        bool assignedAnyInteriorNode = false;
        const auto candidateBasinIndexPlusOne =
            static_cast<std::uint16_t>(result.lakeBasinSurfaceElevationsMeters.size() + 1U);
        for (const std::uint32_t memberIndex : componentNodes) {
            const std::uint32_t memberRow = memberIndex / regionalTileGridSide;
            const std::uint32_t memberColumn = memberIndex - memberRow * regionalTileGridSide;
            const std::uint32_t edgeDistance = std::min({memberRow, memberColumn, regionalTileGridSide - 1U - memberRow,
                                                         regionalTileGridSide - 1U - memberColumn});
            if (edgeDistance >= regionalTileOuterRelaxationCells &&
                horizontalLakeSurfaceElevation > static_cast<double>(workspace.elevationMeters[memberIndex])) {
                nodeLakeBasinIndices[memberIndex] = candidateBasinIndexPlusOne;
                assignedAnyInteriorNode = true;
            }
        }
        if (assignedAnyInteriorNode) {
            result.lakeBasinSurfaceElevationsMeters.push_back(static_cast<float>(horizontalLakeSurfaceElevation));
        }
    }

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

            const std::uint16_t lakeBasinIndexPlusOne = nodeLakeBasinIndices[nodeIndex];
            const double exportedLakeWaterDepthMeters =
                lakeBasinIndexPlusOne != 0U
                    ? std::max(0.0, static_cast<double>(
                                        result.lakeBasinSurfaceElevationsMeters[lakeBasinIndexPlusOne - 1U]) -
                                        static_cast<double>(workspace.elevationMeters[nodeIndex]))
                    : 0.0;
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
                .lakeBasinIndexPlusOne = lakeBasinIndexPlusOne,
            };
        }
    }
    return result;
}

} // namespace derivean::engine::regionalLandscape
