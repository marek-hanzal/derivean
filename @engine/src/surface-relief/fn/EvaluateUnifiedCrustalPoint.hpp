#pragma once

#include "surface-relief/schema/ImpactCraterOpticalState.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"

#include <array>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct UnifiedCrustalPointEvaluation {
    double elevationMeters = 0.0;
    float effectiveTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
    float mobileFluidDepthMeters = 0.0f;
    float overhangFloorElevationMeters = 0.0f;
    float overhangCeilingElevationMeters = 0.0f;
    float overhangRoofElevationMeters = 0.0f;
    bool hasOverhangGap = false;
    ImpactCraterOpticalState impactCraterOptical{};
    OceanAndSeaIceSurfaceDecomposition oceanSurfaceDecomposition{};
    SurfaceOpticalProperties opticalProperties{};
    SurfaceMaterialLayerStack layerStack{};
    MultiscaleLandformEvaluation landformEvaluation{};
};

// Direct linear barycentric evaluation of authoritative 2D column elevation, skin temperature, and matte rock albedo.
[[nodiscard]] inline UnifiedCrustalPointEvaluation evaluateLinearColumnSurfacePoint(
    const std::array<double, 3U>& vertexElevations, const std::array<double, 3U>& barycentricWeights,
    float surfaceTemperatureKelvin, const glm::vec3& fallbackAlbedo) noexcept {
    UnifiedCrustalPointEvaluation evaluation{};
    evaluation.elevationMeters = barycentricWeights[0] * vertexElevations[0] +
                                 barycentricWeights[1] * vertexElevations[1] +
                                 barycentricWeights[2] * vertexElevations[2];
    evaluation.effectiveTemperatureKelvin = surfaceTemperatureKelvin;
    evaluation.matteAlbedoRgb = fallbackAlbedo;
    evaluation.layerStack.mineralSubstrateAlbedoRgb = fallbackAlbedo;
    return evaluation;
}

} // namespace derivean::engine::surfaceExplorer
