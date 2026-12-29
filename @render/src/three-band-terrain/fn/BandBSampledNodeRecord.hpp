#pragma once

#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "three-band-terrain/fn/BilinearGridStencil.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::world::detail {

struct BandBSampledNodeRecord {
    double elevationMeters = 0.0;
    double mesoscaleElevationDeltaMeters = 0.0;
    glm::vec3 linearAlbedo{0.18f, 0.16f, 0.14f};
    glm::vec3 bedrockSubstrateAlbedo{0.20f, 0.18f, 0.16f};
    engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
    float surfaceTemperatureKelvin = 285.0f;
    float bareBedrockExposure = 0.0f;
    float overburdenCoverFraction = 0.0f;
    float snowIceCoverFraction = 0.0f;
    float brittleDamageFraction = 0.0f;
    float seepageWetnessFraction = 0.0f;
    bool mesoscaleApplied = false;
    bool authoritativeMoltenPlate = false;
};

// Measured authoritative sub-tile differential erosion and QEM simplification relief envelope for one Band B tile.
struct AuthoritativeBandBReliefResidual {
    double steepWallSimplificationResidualMeters = 0.0;
    double mesoscaleDifferentialErosionMeters = 0.0;
};

[[nodiscard]] inline BandBSampledNodeRecord interpolateBandBNodeAttributes(
    std::span<const BandBSampledNodeRecord> gridNodes, std::uint32_t gridSide, double originEastMeters,
    double originSouthMeters, double nodeSpacingMeters, double eastMeters, double southMeters) noexcept {
    const BilinearGridStencil stencil = computeBilinearGridStencil(gridSide, originEastMeters, originSouthMeters,
                                                                   nodeSpacingMeters, eastMeters, southMeters, 0.0);
    const auto& nodeZeroZero = gridNodes[stencil.indexZeroZero];
    const auto& nodeOneZero = gridNodes[stencil.indexOneZero];
    const auto& nodeZeroOne = gridNodes[stencil.indexZeroOne];
    const auto& nodeOneOne = gridNodes[stencil.indexOneOne];

    BandBSampledNodeRecord blended{};
    blended.linearAlbedo =
        stencil.weightZeroZero * nodeZeroZero.linearAlbedo + stencil.weightOneZero * nodeOneZero.linearAlbedo +
        stencil.weightZeroOne * nodeZeroOne.linearAlbedo + stencil.weightOneOne * nodeOneOne.linearAlbedo;
    blended.surfaceTemperatureKelvin =
        stencil.blendScalar(nodeZeroZero.surfaceTemperatureKelvin, nodeOneZero.surfaceTemperatureKelvin,
                            nodeZeroOne.surfaceTemperatureKelvin, nodeOneOne.surfaceTemperatureKelvin);
    blended.opticalProperties.roughness =
        stencil.blendScalar(nodeZeroZero.opticalProperties.roughness, nodeOneZero.opticalProperties.roughness,
                            nodeZeroOne.opticalProperties.roughness, nodeOneOne.opticalProperties.roughness);
    blended.opticalProperties.wetness =
        stencil.blendScalar(nodeZeroZero.opticalProperties.wetness, nodeOneZero.opticalProperties.wetness,
                            nodeZeroOne.opticalProperties.wetness, nodeOneOne.opticalProperties.wetness);
    blended.opticalProperties.exposedBedrockStrata = stencil.blendScalar(
        nodeZeroZero.opticalProperties.exposedBedrockStrata, nodeOneZero.opticalProperties.exposedBedrockStrata,
        nodeZeroOne.opticalProperties.exposedBedrockStrata, nodeOneOne.opticalProperties.exposedBedrockStrata);
    blended.opticalProperties.snowIceCover =
        stencil.blendScalar(nodeZeroZero.opticalProperties.snowIceCover, nodeOneZero.opticalProperties.snowIceCover,
                            nodeZeroOne.opticalProperties.snowIceCover, nodeOneOne.opticalProperties.snowIceCover);
    blended.opticalProperties.mineralGrainScale = stencil.blendScalar(
        nodeZeroZero.opticalProperties.mineralGrainScale, nodeOneZero.opticalProperties.mineralGrainScale,
        nodeZeroOne.opticalProperties.mineralGrainScale, nodeOneOne.opticalProperties.mineralGrainScale);
    blended.bareBedrockExposure = stencil.blendScalar(nodeZeroZero.bareBedrockExposure, nodeOneZero.bareBedrockExposure,
                                                      nodeZeroOne.bareBedrockExposure, nodeOneOne.bareBedrockExposure);
    blended.overburdenCoverFraction =
        stencil.blendScalar(nodeZeroZero.overburdenCoverFraction, nodeOneZero.overburdenCoverFraction,
                            nodeZeroOne.overburdenCoverFraction, nodeOneOne.overburdenCoverFraction);
    blended.snowIceCoverFraction =
        stencil.blendScalar(nodeZeroZero.snowIceCoverFraction, nodeOneZero.snowIceCoverFraction,
                            nodeZeroOne.snowIceCoverFraction, nodeOneOne.snowIceCoverFraction);
    blended.authoritativeMoltenPlate = nodeZeroZero.authoritativeMoltenPlate || nodeOneZero.authoritativeMoltenPlate ||
                                       nodeZeroOne.authoritativeMoltenPlate || nodeOneOne.authoritativeMoltenPlate;
    return blended;
}

} // namespace derivean::render::world::detail
