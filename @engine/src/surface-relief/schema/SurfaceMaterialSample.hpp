#pragma once

#include "surface-relief/schema/ImpactCraterOpticalState.hpp"
#include "surface-relief/schema/MultiscaleLandformEvaluation.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceMaterialLayerStack.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceMaterialSample {
    SurfaceVoxelColumn column{};
    float surfaceTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
    float mobileFluidDepthMeters = 0.0f;
    float liquidMassFraction = 0.0f;
    float solidusTemperatureKelvin = 0.0f;
    float liquidusTemperatureKelvin = 0.0f;
    float meltPercolationThreshold = 0.40f;
    bool hasNearbyMoltenFluid = false;
    std::uint32_t nearestColumnIndex = 0U;
    std::uint32_t triangleIndex = 0U;
    ImpactCraterOpticalState impactCraterOptical{};
    OceanAndSeaIceSurfaceDecomposition oceanSurfaceDecomposition{};
    SurfaceOpticalProperties opticalProperties{};
    SurfaceMaterialLayerStack layerStack{};
    MultiscaleLandformEvaluation landformEvaluation{};
    float breakingWaveFoamFraction = 0.0f;
};

} // namespace derivean::engine::surfaceExplorer
