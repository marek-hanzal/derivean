#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Declarative parameters for Layer 4 stratified soil cut-bank horizon exposure (O -> A -> B -> C + seepage + outcrop).
struct StratifiedSoilCutBankSpecification {
    double cutBankWeight = 0.0;
    double depthBelowRimMeters = 0.0;
    double heightAboveChannelMeters = 0.0;
    double rillWave = 0.0;
    double mesoPatchNoise = 0.5;
    double finePatchNoise = 0.5;
    double microTuftNoise = 0.5;
    double outerBendMask = 0.0;
    glm::vec3 organicHorizonAlbedoLinear{0.06f, 0.045f, 0.03f};
    glm::vec3 mossCurtainAlbedoLinear{0.048f, 0.114f, 0.036f};
    glm::vec3 topsoilHorizonAlbedoLinear{0.10f, 0.075f, 0.05f};
    glm::vec3 subsoilDarkAlbedoLinear{0.165f, 0.096f, 0.052f};
    glm::vec3 subsoilOchreAlbedoLinear{0.235f, 0.142f, 0.078f};
    glm::vec3 parentBedrockAlbedoLinear{0.22f, 0.22f, 0.22f};
    std::uint8_t parentBedrockMatterClass = surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
    std::uint8_t soilMatterClass = surfaceVolumetricTerrain::volumetricMatterSoilClayLoam;
    std::uint8_t mossMatterClass = surfaceVolumetricTerrain::volumetricMatterOrganicTurfMoss;
};

} // namespace derivean::engine::terrainArchetypes::detail
