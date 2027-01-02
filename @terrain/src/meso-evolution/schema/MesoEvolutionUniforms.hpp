#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::terrain::meso_evolution {

inline constexpr std::uint32_t mesoEvolutionFineDimension = 2048U;
inline constexpr std::uint32_t mesoEvolutionCoarseDimension = 512U;

inline constexpr std::uint32_t mesoHydraulicModeGeneralRecipe = 0U;
inline constexpr std::uint32_t mesoHydraulicModeDendriticCrest = 1U;
inline constexpr std::uint32_t mesoHydraulicModeDiffusiveUpland = 2U;
inline constexpr std::uint32_t mesoHydraulicModeSteppedBlock = 3U;
inline constexpr std::uint32_t mesoHydraulicModeConcentricRimCone = 4U;

// Matches Slang MesoTectonicStratigraphyUniforms (208 bytes, 13 x 16B std140).
struct alignas(16) MesoTectonicStratigraphyUniforms {
    glm::uvec4 passModeDimensionSeedAndFlags{0U, mesoEvolutionFineDimension, 68301U, 0U};
    glm::vec4 domainSpanHalfExtentAndWeights{10000.0F, 5000.0F, 1.0F, 1.0F};
    glm::vec4 tectonicBaseSlopeAndAmplitude{120.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 tectonicBasinAndFault{0.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 tectonicTiltAndTrough{0.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 coastalShelfAndPromontory{0.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 stratigraphyHardnessAndThickness{0.50F, 0.25F, 45.0F, 0.08F};
    glm::vec4 stratigraphyDipLateralAndCaprock{0.04F, 0.25F, 240.0F, 0.0008F};
    glm::vec4 basinFloorAndSandSupply{0.0F, 0.0F, 0.8660254F, 0.50F};
    glm::vec4 duneWavelengthAndWaterDatum{520.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 structuralDomeAndPoljeParameters{0.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 worldOriginAndPlanetaryFlags{0.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 planetaryImpactAndDipParameters{0.0F, 0.0F, 0.0F, 0.0F};
};

// Matches Slang MesoHydraulicThermalUniforms (144 bytes, 9 x 16B std140).
struct alignas(16) MesoHydraulicThermalUniforms {
    glm::uvec4 passModeDimensionRegimeAndIteration{0U, mesoEvolutionCoarseDimension, 0U, 0U};
    glm::vec4 cellSpacingAndOperatorWeights{19.56947F, 1.0F, 1.0F, 10000.0F};
    glm::vec4 hydraulicRatesAndDeposition{0.14F, 1.80F, 3.00F, 0.34F};
    glm::vec4 hydraulicChannelAndLimits{0.0F, 0.0F, 2.20F, 0.185F};
    glm::vec4 hydraulicSlopeGatesAndWaterGrade{0.10F, 0.32F, 0.0F, 0.0F};
    glm::vec4 thermalParameters{0.65F, 0.025F, 1.80F, 0.35F};
    glm::vec4 troughAxisAndSeed{0.0F, 0.0F, 0.0F, 68301.0F};
    glm::vec4 worldOriginAndPlanetaryFlags{0.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 planetaryModulationParameters{0.0F, 0.0F, 0.0F, 0.0F};
};

// Matches Slang MesoTransportOperatorUniforms (144 bytes, 9 x 16B std140).
struct alignas(16) MesoTransportOperatorUniforms {
    glm::uvec4 passModeDimensionIterationAndSeed{0U, mesoEvolutionCoarseDimension, 0U, 68301U};
    glm::vec4 cellSpacingDomainAndWeights{19.56947F, 10000.0F, 1.0F, 0.0F};
    glm::vec4 glacialParameters{1200.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 aeolianWindAndSupply{0.8660254F, 0.50F, 0.0F, 0.0F};
    glm::vec4 aeolianDuneAndSlipFace{520.0F, 0.63F, 0.65F, 0.0F};
    glm::vec4 coastalWaterAndWaves{0.0F, 0.0F, -0.35F, -0.9367F};
    glm::vec4 coastalAbrasionAndDrift{0.0F, 4.0F, 0.0F, 280.0F};
    glm::vec4 worldOriginAndPlanetaryFlags{0.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 planetaryTransportModulators{0.0F, 0.0F, 0.0F, 0.0F};
};

// Matches Slang MesoExtendedOperatorUniforms (208 bytes, 13 x 16B std140).
struct alignas(16) MesoExtendedOperatorUniforms {
    glm::uvec4 passModeDimensionIterationAndSeed{0U, mesoEvolutionCoarseDimension, 0U, 68401U};
    glm::vec4 cellSpacingDomainWeightAndFlags{19.56947F, 10000.0F, 1.0F, 0.0F};
    glm::vec4 effusiveSourceAndFissure{0.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 effusiveRheologyAndCooling{0.0F, 3.5F, 0.04F, 0.0F};
    glm::vec4 tephraDepthWindAndDispersion{0.0F, 0.8660254F, 0.50F, 2400.0F};
    glm::vec4 karstHardnessAndFractures{0.62F, 420.0F, 0.42F, 0.0F};
    glm::vec4 karstDolineTowerAndPolje{0.0F, 0.72F, 120.0F, 0.0F};
    glm::vec4 landslideThresholdsAndRunout{0.58F, 0.0F, 0.55F, 12.0F};
    glm::uvec4 landslideSeedAndCounts{0U, 0U, 0U, 0U};
    glm::vec4 cryogenicElevationAndStrengths{620.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 exfoliationStrengthSpacingAndHardness{0.0F, 42.0F, 0.66F, 0.0F};
    glm::vec4 worldOriginAndPlanetaryFlags{0.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 planetaryExtendedModulators{0.0F, 0.0F, 0.0F, 0.0F};
};

// Matches Slang MesoMaskFinalizeUniforms (96 bytes, 6 x 16B std140).
struct alignas(16) MesoMaskFinalizeUniforms {
    glm::uvec4 gridDimensionRegimeSeedAndFlags{mesoEvolutionFineDimension, 0U, 68301U, 0U};
    glm::vec4 domainAndWaterSurface{10000.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 troughAndShelfGeometry{0.0F, 0.0F, 0.0F, 120.0F};
    glm::vec4 materialNormalizationScales{36.0F, 18.0F, 16.0F, 0.0F};
    glm::vec4 extendedNormalizationScales{16.0F, 18.0F, 42.0F, 24.0F};
    glm::vec4 worldOriginAndPlanetaryFlags{0.0F, 0.0F, 0.0F, 0.0F};
};

static_assert(sizeof(MesoTectonicStratigraphyUniforms) == 208U && sizeof(MesoTectonicStratigraphyUniforms) % 16U == 0U);
static_assert(sizeof(MesoHydraulicThermalUniforms) == 144U && sizeof(MesoHydraulicThermalUniforms) % 16U == 0U);
static_assert(sizeof(MesoTransportOperatorUniforms) == 144U && sizeof(MesoTransportOperatorUniforms) % 16U == 0U);
static_assert(sizeof(MesoExtendedOperatorUniforms) == 208U && sizeof(MesoExtendedOperatorUniforms) % 16U == 0U);
static_assert(sizeof(MesoMaskFinalizeUniforms) == 96U && sizeof(MesoMaskFinalizeUniforms) % 16U == 0U);

} // namespace derivean::terrain::meso_evolution
