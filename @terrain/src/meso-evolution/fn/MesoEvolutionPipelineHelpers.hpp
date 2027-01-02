#pragma once

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "meso-evolution/schema/MesoEvolutionUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::terrain::meso_evolution {

template <std::size_t SamplerCount, std::size_t OutputCount, typename UniformStruct>
[[nodiscard]] inline bool dispatchMesoEvolutionComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* pipeline,
    const std::array<SDL_GPUTextureSamplerBinding, SamplerCount>& samplers,
    const std::array<SDL_GPUStorageTextureReadWriteBinding, OutputCount>& outputs, const UniformStruct& uniforms,
    std::uint32_t workgroupSide) noexcept {
    SDL_GPUComputePass* computePass =
        SDL_BeginGPUComputePass(commandBuffer, outputs.data(), static_cast<Uint32>(outputs.size()), nullptr, 0U);
    if (computePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(computePass, pipeline);
    SDL_BindGPUComputeSamplers(computePass, 0U, samplers.data(), static_cast<Uint32>(samplers.size()));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_DispatchGPUCompute(computePass, workgroupSide, workgroupSide, 1U);
    SDL_EndGPUComputePass(computePass);
    return true;
}

[[nodiscard]] inline SDL_GPUTexture* createMesoEvolutionStorageTexture(SDL_GPUDevice* gpuDevice,
                                                                       SDL_GPUTextureFormat format,
                                                                       std::uint32_t dimension) noexcept {
    SDL_GPUTextureCreateInfo description{};
    description.type = SDL_GPU_TEXTURETYPE_2D;
    description.format = format;
    description.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    description.width = dimension;
    description.height = dimension;
    description.layer_count_or_depth = 1U;
    description.num_levels = 1U;
    description.sample_count = SDL_GPU_SAMPLECOUNT_1;
    return SDL_CreateGPUTexture(gpuDevice, &description);
}

[[nodiscard]] inline float computeMesoGridSpacingMeters(float domainSpanMeters, std::uint32_t gridDimension) noexcept {
    const float safeSpan = std::max(domainSpanMeters, 100.0F);
    const float safeIntervals = static_cast<float>(std::max(gridDimension, 2U) - 1U);
    return safeSpan / safeIntervals;
}

[[nodiscard]] inline glm::vec4 packMesoWorldOriginAndPlanetaryFlags(const MesoEvolutionRecipe& recipe) noexcept {
    return glm::vec4{
        recipe.worldOriginEastMeters,
        recipe.worldOriginSouthMeters,
        recipe.preserveSignedPlanetarySeed ? 1.0F : 0.0F,
        recipe.preserveSignedPlanetarySeed ? planetaryMesoElevationBiasMeters : 0.0F,
    };
}

[[nodiscard]] inline MesoTectonicStratigraphyUniforms packTectonicAndStratigraphyUniforms(
    const MesoEvolutionRecipe& recipe, std::uint32_t passMode, std::uint32_t gridDimension,
    bool hasExternalSeed) noexcept {
    std::uint32_t flags = 0U;
    if (hasExternalSeed) {
        flags |= 1U;
    }
    if (recipe.tectonicUpliftAndFault.axialTroughChannelWidthMeters > 1.0F) {
        flags |= 2U;
    }
    if (recipe.tectonicUpliftAndFault.shelfDropDepthMeters > 1.0F) {
        flags |= 4U;
    }
    if (recipe.tectonicUpliftAndFault.upwindEscarpmentHeightMeters > 1.0F) {
        flags |= 8U;
    }
    const bool hasNoExtendedSpecialtySeed = recipe.effusiveFlowAndTephra.weight <= 0.0F &&
                                            recipe.karstDissolution.weight <= 0.0F &&
                                            recipe.freezeThawAndExfoliation.weight <= 0.0F;
    if (!hasExternalSeed && hasNoExtendedSpecialtySeed && (flags & 14U) == 0U) {
        if (recipe.tectonicUpliftAndFault.basinTroughDepthMeters > 320.0F &&
            recipe.tectonicUpliftAndFault.upliftAmplitudeMeters > 900.0F) {
            flags |= 16U;
        } else if (recipe.tectonicUpliftAndFault.basinTroughDepthMeters <= 10.0F &&
                   recipe.tectonicUpliftAndFault.upliftAmplitudeMeters > 100.0F &&
                   recipe.tectonicUpliftAndFault.upliftAmplitudeMeters < 650.0F &&
                   recipe.tectonicUpliftAndFault.regionalSlopeSouth < -0.020F &&
                   recipe.standingWaterDatumMeters <= 0.0F && recipe.aeolianTransport.weight <= 0.0F) {
            flags |= 32U;
        }
    }
    const float domainSpanMeters = std::max(recipe.domainSpanMeters, 100.0F);
    return MesoTectonicStratigraphyUniforms{
        .passModeDimensionSeedAndFlags = {passMode, gridDimension, recipe.seedSalt, flags},
        .domainSpanHalfExtentAndWeights = {domainSpanMeters, domainSpanMeters * 0.5F,
                                           std::max(recipe.tectonicUpliftAndFault.weight, 0.0F),
                                           std::max(recipe.bedrockStratigraphyHardness.weight, 0.0F)},
        .tectonicBaseSlopeAndAmplitude = {recipe.tectonicUpliftAndFault.baseElevationMeters,
                                          recipe.tectonicUpliftAndFault.regionalSlopeEast,
                                          recipe.tectonicUpliftAndFault.regionalSlopeSouth,
                                          recipe.tectonicUpliftAndFault.upliftAmplitudeMeters},
        .tectonicBasinAndFault = {recipe.tectonicUpliftAndFault.basinTroughDepthMeters,
                                  recipe.tectonicUpliftAndFault.faultThrowMeters,
                                  recipe.tectonicUpliftAndFault.faultAzimuthRadians,
                                  recipe.tectonicUpliftAndFault.faultCurveAmplitudeMeters},
        .tectonicTiltAndTrough = {recipe.tectonicUpliftAndFault.blockTiltDifferential,
                                  recipe.tectonicUpliftAndFault.axialTroughChannelWidthMeters,
                                  recipe.tectonicUpliftAndFault.axialTroughMeanderAmplitudeMeters,
                                  recipe.tectonicUpliftAndFault.upwindEscarpmentHeightMeters},
        .coastalShelfAndPromontory = {recipe.tectonicUpliftAndFault.shelfTransitionNorthSouthMeters,
                                      recipe.tectonicUpliftAndFault.shelfDropDepthMeters,
                                      recipe.tectonicUpliftAndFault.lateralPromontoryModulationMeters,
                                      recipe.coastalAbrasionAndDrift.waterSurfaceElevationMeters},
        .stratigraphyHardnessAndThickness = {recipe.bedrockStratigraphyHardness.baseHardness,
                                             recipe.bedrockStratigraphyHardness.strataContrast,
                                             std::max(recipe.bedrockStratigraphyHardness.strataThicknessMeters, 4.0F),
                                             recipe.bedrockStratigraphyHardness.dipEastTangent},
        .stratigraphyDipLateralAndCaprock = {recipe.bedrockStratigraphyHardness.dipSouthTangent,
                                             recipe.bedrockStratigraphyHardness.lateralVariationAmplitude,
                                             recipe.bedrockStratigraphyHardness.caprockThresholdElevationMeters,
                                             recipe.bedrockStratigraphyHardness.lateralBandWaveNumber},
        .basinFloorAndSandSupply = {recipe.bedrockStratigraphyHardness.basinFloorSofteningWeight,
                                    recipe.aeolianTransport.weight > 0.0F ? recipe.aeolianTransport.sandSupplyMeters
                                                                          : 0.0F,
                                    recipe.aeolianTransport.windDirectionEast,
                                    recipe.aeolianTransport.windDirectionSouth},
        .duneWavelengthAndWaterDatum = {std::max(recipe.aeolianTransport.duneWavelengthMeters, 60.0F),
                                        recipe.standingWaterDatumMeters, recipe.channelWaterGradeSlope,
                                        recipe.effusiveFlowAndTephra.weight > 0.0F ? 1.0F : 0.0F},
        .structuralDomeAndPoljeParameters =
            {recipe.karstDissolution.weight > 0.0F ? recipe.karstDissolution.poljeBaseElevationMeters : 0.0F,
             recipe.freezeThawAndExfoliation.weight > 0.0F ? recipe.freezeThawAndExfoliation.exfoliationSheetingStrength
                                                           : 0.0F,
             recipe.effusiveFlowAndTephra.weight > 0.0F ? recipe.effusiveFlowAndTephra.primarySourceEastMeters : 0.0F,
             recipe.effusiveFlowAndTephra.weight > 0.0F ? recipe.effusiveFlowAndTephra.primarySourceSouthMeters : 0.0F},
        .worldOriginAndPlanetaryFlags = packMesoWorldOriginAndPlanetaryFlags(recipe),
        .planetaryImpactAndDipParameters = {recipe.impactBasinWeight, recipe.impactBasinRadiusMeters,
                                            recipe.dipScarpAsymmetry,
                                            recipe.usePerCellOperatorWeightMaps ? 1.0F : 0.0F},
    };
}

[[nodiscard]] inline MesoHydraulicThermalUniforms packHydraulicAndThermalUniforms(
    const MesoEvolutionRecipe& recipe, std::uint32_t passMode, std::uint32_t gridDimension,
    std::uint32_t iterationIndex) noexcept {
    const float cellSpacingMeters = computeMesoGridSpacingMeters(recipe.domainSpanMeters, gridDimension);
    return MesoHydraulicThermalUniforms{
        .passModeDimensionRegimeAndIteration = {passMode, gridDimension,
                                                recipe.hydraulicErosionAndAlluvial.preserveExistingRegimeMode,
                                                iterationIndex},
        .cellSpacingAndOperatorWeights = {cellSpacingMeters, std::max(recipe.hydraulicErosionAndAlluvial.weight, 0.0F),
                                          std::max(recipe.thermalTalus.weight, 0.0F),
                                          std::max(recipe.domainSpanMeters, 100.0F)},
        .hydraulicRatesAndDeposition = {recipe.hydraulicErosionAndAlluvial.rainfallRate,
                                        recipe.hydraulicErosionAndAlluvial.incisionCoefficient,
                                        recipe.hydraulicErosionAndAlluvial.transportCapacityCoefficient,
                                        recipe.hydraulicErosionAndAlluvial.alluvialDepositionRate},
        .hydraulicChannelAndLimits = {recipe.hydraulicErosionAndAlluvial.valleyFlatteningFactor,
                                      recipe.hydraulicErosionAndAlluvial.channelBaseLevelMeters,
                                      recipe.hydraulicErosionAndAlluvial.maximumStepErosionMeters,
                                      recipe.hydraulicErosionAndAlluvial.fineHeightScale},
        .hydraulicSlopeGatesAndWaterGrade = {recipe.hydraulicErosionAndAlluvial.erosionSlopeGateLow,
                                             recipe.hydraulicErosionAndAlluvial.erosionSlopeGateHigh,
                                             recipe.standingWaterDatumMeters, recipe.channelWaterGradeSlope},
        .thermalParameters = {recipe.thermalTalus.reposeSlopeTangent, recipe.thermalTalus.diffusionRate,
                              recipe.thermalTalus.competentRockSlopeThreshold, recipe.thermalTalus.screeDepositionGain},
        .troughAxisAndSeed = {recipe.tectonicUpliftAndFault.axialTroughMeanderAmplitudeMeters,
                              recipe.tectonicUpliftAndFault.axialTroughChannelWidthMeters,
                              recipe.tectonicUpliftAndFault.regionalSlopeSouth, static_cast<float>(recipe.seedSalt)},
        .worldOriginAndPlanetaryFlags = packMesoWorldOriginAndPlanetaryFlags(recipe),
        .planetaryModulationParameters = {recipe.usePerCellOperatorWeightMaps ? 1.0F : 0.0F, recipe.dipScarpAsymmetry,
                                          recipe.piedmontFanGain, recipe.fluvialTerraceGain},
    };
}

[[nodiscard]] inline MesoTransportOperatorUniforms packTransportOperatorUniforms(const MesoEvolutionRecipe& recipe,
                                                                                 std::uint32_t passMode,
                                                                                 std::uint32_t gridDimension,
                                                                                 std::uint32_t iterationIndex,
                                                                                 float activeOperatorWeight) noexcept {
    const float cellSpacingMeters = computeMesoGridSpacingMeters(recipe.domainSpanMeters, gridDimension);
    const float fineLevelFlag = (gridDimension >= mesoEvolutionFineDimension) ? 1.0F : 0.0F;
    return MesoTransportOperatorUniforms{
        .passModeDimensionIterationAndSeed = {passMode, gridDimension, iterationIndex, recipe.seedSalt},
        .cellSpacingDomainAndWeights = {cellSpacingMeters, std::max(recipe.domainSpanMeters, 100.0F),
                                        std::max(activeOperatorWeight, 0.0F), fineLevelFlag},
        .glacialParameters = {recipe.glacialTrough.equilibriumElevationMeters, recipe.glacialTrough.scourStrength,
                              recipe.glacialTrough.troughWideningFactor, recipe.glacialTrough.cirqueHeadwallSteepening},
        .aeolianWindAndSupply = {recipe.aeolianTransport.windDirectionEast, recipe.aeolianTransport.windDirectionSouth,
                                 recipe.aeolianTransport.sandSupplyMeters,
                                 recipe.aeolianTransport.saltationTransportRate},
        .aeolianDuneAndSlipFace = {std::max(recipe.aeolianTransport.duneWavelengthMeters, 60.0F),
                                   recipe.aeolianTransport.slipFaceSlopeTangent, recipe.thermalTalus.reposeSlopeTangent,
                                   recipe.standingWaterDatumMeters},
        .coastalWaterAndWaves = {recipe.coastalAbrasionAndDrift.waterSurfaceElevationMeters,
                                 recipe.coastalAbrasionAndDrift.waveEnergy,
                                 recipe.coastalAbrasionAndDrift.waveDirectionEast,
                                 recipe.coastalAbrasionAndDrift.waveDirectionSouth},
        .coastalAbrasionAndDrift = {recipe.coastalAbrasionAndDrift.headlandAbrasionRate,
                                    recipe.coastalAbrasionAndDrift.waveCutPlatformDepthMeters,
                                    recipe.coastalAbrasionAndDrift.longshoreDriftRate,
                                    std::max(recipe.coastalAbrasionAndDrift.embaymentBeachWidthMeters, 30.0F)},
        .worldOriginAndPlanetaryFlags = packMesoWorldOriginAndPlanetaryFlags(recipe),
        .planetaryTransportModulators = {recipe.usePerCellOperatorWeightMaps ? 1.0F : 0.0F,
                                         recipe.coastalCliffRatioHint, recipe.submergedGlacialTroughDepthMeters,
                                         recipe.megaduneReliefScale},
    };
}

[[nodiscard]] inline MesoMaskFinalizeUniforms packMaskFinalizeUniforms(const MesoEvolutionRecipe& recipe,
                                                                       bool hasExternalSeed) noexcept {
    std::uint32_t flags = 0U;
    if (hasExternalSeed) {
        flags |= 1U;
    }
    if (recipe.tectonicUpliftAndFault.axialTroughChannelWidthMeters > 1.0F) {
        flags |= 2U;
    }
    if (recipe.coastalAbrasionAndDrift.weight > 0.0F) {
        flags |= 4U;
    }
    return MesoMaskFinalizeUniforms{
        .gridDimensionRegimeSeedAndFlags = {mesoEvolutionFineDimension,
                                            recipe.hydraulicErosionAndAlluvial.preserveExistingRegimeMode,
                                            recipe.seedSalt, flags},
        .domainAndWaterSurface = {std::max(recipe.domainSpanMeters, 100.0F), recipe.standingWaterDatumMeters,
                                  recipe.channelWaterGradeSlope,
                                  recipe.tectonicUpliftAndFault.axialTroughMeanderAmplitudeMeters},
        .troughAndShelfGeometry = {recipe.tectonicUpliftAndFault.axialTroughChannelWidthMeters,
                                   recipe.tectonicUpliftAndFault.shelfTransitionNorthSouthMeters,
                                   recipe.tectonicUpliftAndFault.regionalSlopeSouth,
                                   recipe.tectonicUpliftAndFault.baseElevationMeters},
        .materialNormalizationScales = {std::max(recipe.aeolianTransport.sandSupplyMeters * 0.65F, 12.0F), 18.0F, 14.0F,
                                        0.0F},
        .extendedNormalizationScales = {std::max(recipe.effusiveFlowAndTephra.yieldStrengthMeters * 4.5F, 14.0F),
                                        std::max(recipe.effusiveFlowAndTephra.tephraFalloutDepthMeters, 12.0F),
                                        std::max(recipe.karstDissolution.dolineCollapseDepthMeters, 32.0F),
                                        std::max(recipe.massWastingLandslide.headscarpDropMeters, 24.0F)},
        .worldOriginAndPlanetaryFlags = packMesoWorldOriginAndPlanetaryFlags(recipe),
    };
}

} // namespace derivean::terrain::meso_evolution
