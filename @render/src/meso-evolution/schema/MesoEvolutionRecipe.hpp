#pragma once

#include <cstdint>

namespace derivean::render::meso_evolution {

// 100% data-driven physical operator parameters for the layered GPU meso-scale surface evolution pipeline.
// Any operator with weight <= 0.0F is skipped entirely on the CPU (zero compute passes, zero GPU work).

struct TectonicUpliftAndFaultParameters {
    float weight = 0.0F;
    float baseElevationMeters = 120.0F;
    float regionalSlopeEast = 0.0F;
    float regionalSlopeSouth = 0.0F;
    float upliftAmplitudeMeters = 0.0F;
    float basinTroughDepthMeters = 0.0F;
    float faultThrowMeters = 0.0F;
    float faultAzimuthRadians = 0.0F;
    float faultCurveAmplitudeMeters = 0.0F;
    float blockTiltDifferential = 0.0F;
    float axialTroughChannelWidthMeters = 0.0F;
    float axialTroughMeanderAmplitudeMeters = 0.0F;
    float shelfTransitionNorthSouthMeters = 0.0F;
    float shelfDropDepthMeters = 0.0F;
    float lateralPromontoryModulationMeters = 0.0F;
    float upwindEscarpmentHeightMeters = 0.0F;

    [[nodiscard]] bool operator==(const TectonicUpliftAndFaultParameters&) const = default;
};

struct BedrockStratigraphyHardnessParameters {
    float weight = 0.0F;
    float baseHardness = 0.50F;
    float strataContrast = 0.25F;
    float strataThicknessMeters = 45.0F;
    float dipEastTangent = 0.08F;
    float dipSouthTangent = 0.04F;
    float lateralVariationAmplitude = 0.25F;
    float caprockThresholdElevationMeters = 240.0F;
    float lateralBandWaveNumber = 0.0008F;
    float basinFloorSofteningWeight = 0.0F;

    [[nodiscard]] bool operator==(const BedrockStratigraphyHardnessParameters&) const = default;
};

struct HydraulicErosionAndAlluvialParameters {
    float weight = 0.0F;
    std::uint32_t coarseIterationCount = 64U;
    std::uint32_t fineIterationCount = 15U;
    float rainfallRate = 0.14F;
    float incisionCoefficient = 1.80F;
    float transportCapacityCoefficient = 3.00F;
    float alluvialDepositionRate = 0.34F;
    float valleyFlatteningFactor = 0.0F;
    float channelBaseLevelMeters = 0.0F;
    float maximumStepErosionMeters = 2.20F;
    float erosionSlopeGateLow = 0.10F;
    float erosionSlopeGateHigh = 0.32F;
    float fineHeightScale = 0.185F;
    // 0 = general 100% data-driven recipe; 1..4 = preserved relief sculpture regimes 0..3.
    std::uint32_t preserveExistingRegimeMode = 0U;

    [[nodiscard]] bool operator==(const HydraulicErosionAndAlluvialParameters&) const = default;
};

struct ThermalTalusParameters {
    float weight = 0.0F;
    std::uint32_t iterationCount = 0U;
    float reposeSlopeTangent = 0.65F;
    float diffusionRate = 0.025F;
    float competentRockSlopeThreshold = 1.80F;
    float screeDepositionGain = 0.35F;

    [[nodiscard]] bool operator==(const ThermalTalusParameters&) const = default;
};

struct GlacialTroughParameters {
    float weight = 0.0F;
    std::uint32_t iterationCount = 0U;
    float equilibriumElevationMeters = 1200.0F;
    float scourStrength = 0.0F;
    float troughWideningFactor = 0.0F;
    float cirqueHeadwallSteepening = 0.0F;

    [[nodiscard]] bool operator==(const GlacialTroughParameters&) const = default;
};

struct AeolianTransportParameters {
    float weight = 0.0F;
    std::uint32_t iterationCount = 0U;
    float windDirectionEast = 0.8660254F;
    float windDirectionSouth = 0.50F;
    float sandSupplyMeters = 0.0F;
    float saltationTransportRate = 0.0F;
    float duneWavelengthMeters = 520.0F;
    float slipFaceSlopeTangent = 0.63F;

    [[nodiscard]] bool operator==(const AeolianTransportParameters&) const = default;
};

struct CoastalAbrasionAndDriftParameters {
    float weight = 0.0F;
    std::uint32_t iterationCount = 0U;
    float waterSurfaceElevationMeters = 0.0F;
    float waveEnergy = 0.0F;
    float waveDirectionEast = -0.35F;
    float waveDirectionSouth = -0.9367F;
    float headlandAbrasionRate = 0.0F;
    float waveCutPlatformDepthMeters = 4.0F;
    float longshoreDriftRate = 0.0F;
    float embaymentBeachWidthMeters = 280.0F;

    [[nodiscard]] bool operator==(const CoastalAbrasionAndDriftParameters&) const = default;
};

struct MesoEvolutionRecipe {
    float domainSpanMeters = 10000.0F;
    std::uint32_t seedSalt = 68301U;
    float standingWaterDatumMeters = 0.0F;
    float channelWaterGradeSlope = 0.0F;

    TectonicUpliftAndFaultParameters tectonicUpliftAndFault{};
    BedrockStratigraphyHardnessParameters bedrockStratigraphyHardness{};
    HydraulicErosionAndAlluvialParameters hydraulicErosionAndAlluvial{};
    ThermalTalusParameters thermalTalus{};
    GlacialTroughParameters glacialTrough{};
    AeolianTransportParameters aeolianTransport{};
    CoastalAbrasionAndDriftParameters coastalAbrasionAndDrift{};

    // Extension point for Issue #684: future operator blocks (effusive/tephra deposition, soluble-rock dissolution,
    // coherent mass-wasting slumps, and freeze-thaw/exfoliation breakdown) append cleanly here without changing
    // existing operator layouts.

    [[nodiscard]] bool operator==(const MesoEvolutionRecipe&) const = default;
};

} // namespace derivean::render::meso_evolution
