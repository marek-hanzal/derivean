#pragma once

#include <cstdint>
#include <vector>

namespace derivean::engine::regionalLandscape {

struct PriorityFloodHeapEntry {
    float elevationMeters = 0.0f;
    std::uint32_t nodeIndex = 0U;
};

struct PriorityFloodPitEntry {
    std::uint32_t nodeIndex = 0U;
    float spillElevationMeters = 0.0f;
    float routedElevationMeters = 0.0f;
};

// Precomputed elevation-independent node physical inputs sampled once per tile solve from authoritative L6 columns.
struct RegionalNodePhysicalInputs {
    float macroElevationMeters = 0.0f;
    float smoothMacroDeltaMeters = 0.0f;
    float effectiveBaseLevelMeters = -1.0e6f;
    float solidCrustMask = 0.0f;
    float localRunoffWeight = 0.0f;
    float externalInflowAreaSquareMeters = 0.0f;
    float baseRockErodibilityPerYear = 0.0f;
    float baseBedrockResistance = 0.5f;
    float sedimentaryStratigraphyWeight = 0.0f;
    float stratigraphyCompositionBias = 0.0f;
    float stratigraphicTiltOffsetMeters = 0.0f;
    float faultErodibilityMultiplier = 1.0f;
    float faultFractureWeight = 0.0f;
    float igneousDikeMultiplier = 1.0f;
    float criticalSlopeGradient = 1.0f;
    float hillslopeDiffusivitySquareMetersPerYear = 0.005f;
    float dryMassWastingWeight = 0.0f;
    float glacierWeight = 0.0f;
    float soilMantleWeight = 0.0f;
    float initialSoilThicknessMeters = 0.0f;
    float constructiveVolcanicDeltaMeters = 0.0f;
    float volcanicConeWeight = 0.0f;
    float volcanicCalderaWeight = 0.0f;
    float tectonicUpliftRateMetersPerYear = 0.0f;
    float dryLandRedistributionMask = 0.0f;
    std::uint8_t isBoundaryOutlet = 0U;
    std::uint8_t hasSurfaceHydrosphere = 0U;
    std::uint8_t hasSubmergedOceanBaseLevel = 0U;
    std::uint8_t reservedPadding = 0U;
};

// Thread-local reusable solver scratch memory eliminating per-tile heap allocations after first solve.
struct RegionalSolverWorkspace {
    std::vector<RegionalNodePhysicalInputs> physicalInputs;
    std::vector<float> elevationMeters;
    std::vector<float> preIncisionElevationMeters;
    std::vector<float> routedElevationMeters;
    std::vector<float> lakeWaterDepthMeters;
    std::vector<float> effectiveDrainageAreaSquareMeters;
    std::vector<float> geometricDrainageAreaSquareMeters;
    std::vector<float> erodedDepthMeters;
    std::vector<float> sedimentFluxCubicMeters;
    std::vector<float> sedimentAlluviumDepthMeters;
    std::vector<float> talusDepthMeters;
    std::vector<float> fluvialIncisionDeltaMeters;
    std::vector<float> glacialReliefDeltaMeters;
    std::vector<float> glacialTroughWeight;
    std::vector<float> dynamicBedrockResistance;
    std::vector<float> diffusionDeltaBuffer;
    std::vector<float> diffusionTalusBuffer;
    std::vector<double> redistributionWeightedDeltaBuffer;
    std::vector<double> redistributionWeightBuffer;
    std::vector<std::uint32_t> receiverNodeIndices;
    std::vector<float> receiverDistanceMeters;
    std::vector<std::uint32_t> donorCounts;
    std::vector<std::uint32_t> donorOffsets;
    std::vector<std::uint32_t> donorWriteCursors;
    std::vector<std::uint32_t> donorNodeIndices;
    std::vector<std::uint32_t> topologicalStack;
    std::vector<std::uint32_t> traversalStack;
    std::vector<std::uint8_t> priorityFloodClosed;
    std::vector<std::uint32_t> priorityFloodOrder;
    std::vector<std::uint32_t> priorityFloodRank;
    std::vector<PriorityFloodHeapEntry> priorityFloodOpenHeap;
    std::vector<PriorityFloodPitEntry> priorityFloodPitQueue;
    std::vector<std::uint16_t> nodeLakeBasinIndices;
    std::vector<std::uint32_t> componentNodes;

    void ensureAllocated(std::uint32_t nodeCount) {
        if (physicalInputs.size() == nodeCount) {
            return;
        }
        physicalInputs.resize(nodeCount);
        elevationMeters.resize(nodeCount);
        preIncisionElevationMeters.resize(nodeCount);
        routedElevationMeters.resize(nodeCount);
        lakeWaterDepthMeters.resize(nodeCount);
        effectiveDrainageAreaSquareMeters.resize(nodeCount);
        geometricDrainageAreaSquareMeters.resize(nodeCount);
        erodedDepthMeters.resize(nodeCount);
        sedimentFluxCubicMeters.resize(nodeCount);
        sedimentAlluviumDepthMeters.resize(nodeCount);
        talusDepthMeters.resize(nodeCount);
        fluvialIncisionDeltaMeters.resize(nodeCount);
        glacialReliefDeltaMeters.resize(nodeCount);
        glacialTroughWeight.resize(nodeCount);
        dynamicBedrockResistance.resize(nodeCount);
        diffusionDeltaBuffer.resize(nodeCount);
        diffusionTalusBuffer.resize(nodeCount);
        redistributionWeightedDeltaBuffer.resize(nodeCount);
        redistributionWeightBuffer.resize(nodeCount);
        receiverNodeIndices.resize(nodeCount);
        receiverDistanceMeters.resize(nodeCount);
        donorCounts.resize(nodeCount);
        donorOffsets.resize(nodeCount + 1U);
        donorWriteCursors.resize(nodeCount);
        donorNodeIndices.resize(nodeCount);
        topologicalStack.reserve(nodeCount);
        traversalStack.reserve(nodeCount);
        priorityFloodClosed.resize(nodeCount);
        priorityFloodOrder.reserve(nodeCount);
        priorityFloodRank.resize(nodeCount);
        priorityFloodOpenHeap.reserve(nodeCount);
        priorityFloodPitQueue.reserve(nodeCount);
        nodeLakeBasinIndices.resize(nodeCount);
        componentNodes.reserve(nodeCount);
    }
};

} // namespace derivean::engine::regionalLandscape
