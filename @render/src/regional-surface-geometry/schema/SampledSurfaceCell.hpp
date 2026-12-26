#pragma once

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

[[nodiscard]] inline float computeOceanDecompositionLiquidWaterFraction(
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& decomposition,
    float breakingWaveFoamFraction = 0.0f) noexcept {
    return computeLiquidWaterSurfaceFraction(decomposition.hasWater, decomposition.effectiveWaterDepthMeters,
                                             decomposition.seaIceBlendWeight, breakingWaveFoamFraction);
}

[[nodiscard]] inline float computeSurfaceMaterialLiquidWaterFraction(
    const engine::surfaceExplorer::SurfaceMaterialSample& sample) noexcept {
    return computeOceanDecompositionLiquidWaterFraction(sample.oceanSurfaceDecomposition,
                                                        sample.breakingWaveFoamFraction);
}

[[nodiscard]] inline float computeUniformPlanetaryLiquidWaterFraction(
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary) noexcept {
    if (planetary == nullptr || !planetary->hasAuthoritativeSurfaceWater ||
        planetary->hydrosphere.cellWaterDepthMeters.empty()) {
        return 0.0f;
    }
    const double waterDepthMeters = static_cast<double>(planetary->hydrosphere.cellWaterDepthMeters.front());
    const float seaIceFraction =
        (planetary->hasAuthoritativeSeaIce && !planetary->hydrosphere.cellSurfaceIceFraction.empty())
            ? planetary->hydrosphere.cellSurfaceIceFraction.front()
            : 0.0f;
    return computeLiquidWaterSurfaceFraction(waterDepthMeters > 0.0, waterDepthMeters, seaIceFraction, 0.0f);
}

struct SampledSurfaceCell {
    engine::surfaceExplorer::SurfaceVoxelColumn column{};
    float surfaceTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
    float packedMatteAlbedo = 0.0f;
    float packedGapFloorAlbedo = 0.0f;
    engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
    bool authoritativeMoltenPlate = false;
};

[[nodiscard]] inline float resolveSampledCellPackedAlbedo(const SampledSurfaceCell& cell) noexcept {
    return cell.packedMatteAlbedo != 0.0f
               ? cell.packedMatteAlbedo
               : packSurfaceMatteAlbedoToSafeFloat(cell.matteAlbedoRgb, 0.0f, cell.opticalProperties.snowIceCover);
}

[[nodiscard]] inline float packSampledCellTemperatureWord(const SampledSurfaceCell& cell) noexcept {
    return packSurfaceTemperatureAndAttributesToSafeFloat(cell.surfaceTemperatureKelvin, cell.opticalProperties,
                                                          cell.authoritativeMoltenPlate);
}

[[nodiscard]] inline SampledSurfaceCell buildUniformPlanetarySurfaceCell(
    const engine::surfaceExplorer::SurfaceRelief* relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary) noexcept {
    const glm::vec3 uniformAlbedo = planetary != nullptr
                                        ? engine::surfaceExplorer::readPlanetaryCellMatteAlbedoRgb(*planetary, 0U)
                                        : engine::surfaceExplorer::defaultMatteSurfaceAlbedoRgb;
    const float uniformTemperatureKelvin =
        planetary != nullptr ? engine::surfaceExplorer::readPlanetaryCellTemperatureKelvin(*planetary, 0U) : 0.0f;
    const engine::surfaceExplorer::SurfaceOpticalProperties uniformOpticalProperties =
        (planetary != nullptr && !planetary->cellOpticalProperties.empty())
            ? engine::surfaceExplorer::sanitizeSurfaceOpticalProperties(planetary->cellOpticalProperties.front(),
                                                                        uniformTemperatureKelvin)
            : engine::surfaceExplorer::sanitizeSurfaceOpticalProperties(
                  engine::surfaceExplorer::SurfaceOpticalProperties{}, uniformTemperatureKelvin);
    return SampledSurfaceCell{
        .column = planetary != nullptr ? planetary->cellColumns.front()
                  : relief != nullptr  ? relief->reference
                                       : engine::surfaceExplorer::SurfaceVoxelColumn{},
        .surfaceTemperatureKelvin = uniformTemperatureKelvin,
        .matteAlbedoRgb = uniformAlbedo,
        .packedMatteAlbedo =
            packSurfaceMatteAlbedoToSafeFloat(uniformAlbedo, computeUniformPlanetaryLiquidWaterFraction(planetary),
                                              uniformOpticalProperties.snowIceCover),
        .opticalProperties = uniformOpticalProperties,
    };
}

} // namespace derivean::render::world
