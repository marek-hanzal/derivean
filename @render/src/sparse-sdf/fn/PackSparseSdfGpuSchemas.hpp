#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/GpuColumnStratigraphyRecord.hpp"
#include "sparse-sdf/schema/GpuGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::render::sparseSdf {

[[nodiscard]] inline GpuGeologicalStackRecipe packGpuGeologicalStackRecipe(
    const engine::terrainArchetypes::GeologicalStackRecipe& recipe) noexcept {
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    const auto toFiniteFloat = [](double value) noexcept {
        return std::isfinite(value) ? static_cast<float>(value) : 0.0f;
    };
    const double reposeRadians = std::clamp(recipe.talusReposeAngleDegrees, 15.0, 65.0) * degreesToRadians;
    return GpuGeologicalStackRecipe{
        .pass1TiltAndFold = {toFiniteFloat(recipe.beddingTiltDegrees * degreesToRadians),
                             toFiniteFloat(recipe.macroDipLimbWavelengthMeters),
                             toFiniteFloat(recipe.foldAmplitudeMeters), toFiniteFloat(recipe.foldWavelengthMeters)},
        .pass1FaultAndStrain = {toFiniteFloat(recipe.foldAsymmetryFactor), toFiniteFloat(recipe.faultSpacingMeters),
                                toFiniteFloat(recipe.faultDipDegrees * degreesToRadians),
                                toFiniteFloat(recipe.faultThrowMeters)},
        .pass1UpliftAndMacroWarp = {toFiniteFloat(recipe.tectonicStrainAmplification),
                                    toFiniteFloat(recipe.radialUpliftStrataBendingGain),
                                    toFiniteFloat(recipe.radialUpliftReferenceOffsetMeters),
                                    toFiniteFloat(recipe.domainWarpMacroAmplitudeMeters)},
        .pass1WarpMesoMicro = {toFiniteFloat(recipe.domainWarpMacroWavelengthMeters),
                               toFiniteFloat(recipe.domainWarpMesoAmplitudeMeters),
                               toFiniteFloat(recipe.domainWarpMesoWavelengthMeters),
                               toFiniteFloat(recipe.domainWarpMicroAmplitudeMeters)},
        .pass1Anisotropy = {toFiniteFloat(recipe.domainWarpMicroWavelengthMeters),
                            toFiniteFloat(recipe.domainWarpVerticalCoupling),
                            toFiniteFloat(recipe.fabricAnisotropyStrengthScale),
                            toFiniteFloat(recipe.windAnisotropyErosionScale)},
        .pass2Horizons = {toFiniteFloat(recipe.fabricJointAlignmentStrength),
                          toFiniteFloat(recipe.stratigraphicReferenceTopOffsetMeters),
                          toFiniteFloat(recipe.hardnessContrastScale), toFiniteFloat(recipe.subStrataScaleMeters)},
        .pass2And3Carving = {toFiniteFloat(recipe.subStrataThicknessVariance),
                             toFiniteFloat(recipe.brittlenessContrastScale),
                             toFiniteFloat(recipe.softLayerRecessDepthMeters),
                             toFiniteFloat(recipe.hardLedgeProtrusionMeters)},
        .pass3OverhangAndArch = {toFiniteFloat(recipe.overhangEnvelopeVerticalMeters),
                                 toFiniteFloat(recipe.gullyIncisionScaleMeters),
                                 toFiniteFloat(recipe.basalArchApertureHeightMeters),
                                 toFiniteFloat(recipe.basalArchSpanWidthMeters)},
        .pass3ArchAndPrecipitate = {toFiniteFloat(recipe.basalArchCellSpacingMeters),
                                    toFiniteFloat(recipe.basalArchFloorClearanceMeters),
                                    toFiniteFloat(recipe.precipitateTerraceLipOverhangMeters),
                                    static_cast<float>(std::min(recipe.conjugateJointSetCount, 3U))},
        .pass4FracturePrimary = {toFiniteFloat(recipe.primaryJointSpacingMeters),
                                 toFiniteFloat(recipe.secondaryJointSpacingMeters),
                                 toFiniteFloat(recipe.jointDipAngleDegrees * degreesToRadians),
                                 toFiniteFloat(recipe.fractureApertureMeters)},
        .pass4And5Talus = {toFiniteFloat(recipe.brittleBreakupThreshold), toFiniteFloat(recipe.sharpEdgeBevelMeters),
                           static_cast<float>(std::tan(reposeRadians)),
                           toFiniteFloat(recipe.talusDepositThicknessMeters)},
        .pass5Soil = {toFiniteFloat(recipe.talusBenchPeriodMeters), toFiniteFloat(recipe.soilMantleCapThicknessMeters),
                      toFiniteFloat(recipe.soilMantleLipOverhangMeters),
                      toFiniteFloat(recipe.soilHorizonStratificationContrast)},
        .pass5Cryosphere = {toFiniteFloat(recipe.snowAccumulationThicknessMeters),
                            toFiniteFloat(recipe.cryosphereIceMantleThicknessMeters),
                            toFiniteFloat(recipe.cryosphereCrevasseApertureMeters), 0.0f},
        .pass4ColumnarCooling = {toFiniteFloat(recipe.columnarCoolingJointWeight),
                                 toFiniteFloat(recipe.columnarCoolingCellRadiusMeters),
                                 toFiniteFloat(recipe.columnarCoolingFanTiltStrength),
                                 toFiniteFloat(recipe.columnarStepFractureSpacingMeters)},
        .pass4FacetedAndMegablocks = {toFiniteFloat(recipe.facetedPolyhedralBlockWeight),
                                      toFiniteFloat(recipe.facetedPolyhedralBlockScaleMeters),
                                      toFiniteFloat(recipe.embeddedMegablockWeight),
                                      toFiniteFloat(recipe.embeddedMegablockMaximumRadiusMeters)},
    };
}

[[nodiscard]] inline GpuColumnStratigraphyRecord packGpuColumnStratigraphyRecord(
    const engine::terrainArchetypes::SharedColumnHorizonProfile& profile) noexcept {
    GpuColumnStratigraphyRecord record{};
    const std::uint32_t count = std::min<std::uint32_t>(profile.horizonCount, sparseSdfMaximumHorizons);
    record.header = glm::uvec4{count, 0U, 0U, 0U};
    for (std::uint32_t index = 0U; index < count; ++index) {
        const auto& horizon = profile.horizons[index];
        const auto roughnessByte =
            static_cast<std::uint32_t>(std::lround(std::clamp(horizon.roughness, 0.0f, 1.0f) * 255.0f)) & 0xFFU;
        const auto unconformityByte = static_cast<std::uint32_t>(std::lround(
                                          std::clamp(horizon.basalUnconformitySharpness, 0.0f, 1.0f) * 255.0f)) &
                                      0xFFU;
        const std::uint32_t packedMetadata = roughnessByte | (unconformityByte << 8U) |
                                             (static_cast<std::uint32_t>(horizon.matterClass) << 16U) |
                                             (static_cast<std::uint32_t>(horizon.sourceHorizonIndex) << 24U);
        record.horizons[index] = GpuGeologicalHorizon{
            .depthThicknessHardnessBrittleness = {static_cast<float>(horizon.horizonTopDepthMeters),
                                                  static_cast<float>(horizon.thicknessMeters),
                                                  std::clamp(horizon.hardness, 0.0f, 1.0f),
                                                  std::clamp(horizon.brittleness, 0.0f, 1.0f)},
            .linearAlbedoRed = horizon.linearAlbedoRgb.x,
            .linearAlbedoGreen = horizon.linearAlbedoRgb.y,
            .linearAlbedoBlue = horizon.linearAlbedoRgb.z,
            .packedMetadata = packedMetadata,
        };
    }
    return record;
}

} // namespace derivean::render::sparseSdf
