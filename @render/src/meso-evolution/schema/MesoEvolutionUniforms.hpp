#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::meso_evolution {

inline constexpr std::uint32_t mesoEvolutionFineDimension = 2048U;
inline constexpr std::uint32_t mesoEvolutionCoarseDimension = 512U;

inline constexpr std::uint32_t mesoHydraulicModeGeneralRecipe = 0U;
inline constexpr std::uint32_t mesoHydraulicModeDendriticCrest = 1U;
inline constexpr std::uint32_t mesoHydraulicModeDiffusiveUpland = 2U;
inline constexpr std::uint32_t mesoHydraulicModeSteppedBlock = 3U;
inline constexpr std::uint32_t mesoHydraulicModeConcentricRimCone = 4U;

// Matches Slang MesoTectonicStratigraphyUniforms (160 bytes, 10 x 16B std140).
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
};

// Matches Slang MesoHydraulicThermalUniforms (112 bytes, 7 x 16B std140).
struct alignas(16) MesoHydraulicThermalUniforms {
    glm::uvec4 passModeDimensionRegimeAndIteration{0U, mesoEvolutionCoarseDimension, 0U, 0U};
    glm::vec4 cellSpacingAndOperatorWeights{19.56947F, 1.0F, 1.0F, 10000.0F};
    glm::vec4 hydraulicRatesAndDeposition{0.14F, 1.80F, 3.00F, 0.34F};
    glm::vec4 hydraulicChannelAndLimits{0.0F, 0.0F, 2.20F, 0.185F};
    glm::vec4 hydraulicSlopeGatesAndWaterGrade{0.10F, 0.32F, 0.0F, 0.0F};
    glm::vec4 thermalParameters{0.65F, 0.025F, 1.80F, 0.35F};
    glm::vec4 troughAxisAndSeed{0.0F, 0.0F, 0.0F, 68301.0F};
};

// Matches Slang MesoTransportOperatorUniforms (112 bytes, 7 x 16B std140).
struct alignas(16) MesoTransportOperatorUniforms {
    glm::uvec4 passModeDimensionIterationAndSeed{0U, mesoEvolutionCoarseDimension, 0U, 68301U};
    glm::vec4 cellSpacingDomainAndWeights{19.56947F, 10000.0F, 1.0F, 0.0F};
    glm::vec4 glacialParameters{1200.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 aeolianWindAndSupply{0.8660254F, 0.50F, 0.0F, 0.0F};
    glm::vec4 aeolianDuneAndSlipFace{520.0F, 0.63F, 0.65F, 0.0F};
    glm::vec4 coastalWaterAndWaves{0.0F, 0.0F, -0.35F, -0.9367F};
    glm::vec4 coastalAbrasionAndDrift{0.0F, 4.0F, 0.0F, 280.0F};
};

// Matches Slang MesoMaskFinalizeUniforms (64 bytes, 4 x 16B std140).
struct alignas(16) MesoMaskFinalizeUniforms {
    glm::uvec4 gridDimensionRegimeSeedAndFlags{mesoEvolutionFineDimension, 0U, 68301U, 0U};
    glm::vec4 domainAndWaterSurface{10000.0F, 0.0F, 0.0F, 0.0F};
    glm::vec4 troughAndShelfGeometry{0.0F, 0.0F, 0.0F, 120.0F};
    glm::vec4 materialNormalizationScales{36.0F, 18.0F, 16.0F, 0.0F};
};

static_assert(sizeof(MesoTectonicStratigraphyUniforms) == 160U && sizeof(MesoTectonicStratigraphyUniforms) % 16U == 0U);
static_assert(sizeof(MesoHydraulicThermalUniforms) == 112U && sizeof(MesoHydraulicThermalUniforms) % 16U == 0U);
static_assert(sizeof(MesoTransportOperatorUniforms) == 112U && sizeof(MesoTransportOperatorUniforms) % 16U == 0U);
static_assert(sizeof(MesoMaskFinalizeUniforms) == 64U && sizeof(MesoMaskFinalizeUniforms) % 16U == 0U);

} // namespace derivean::render::meso_evolution
