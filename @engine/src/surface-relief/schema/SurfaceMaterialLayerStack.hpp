#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Authoritative un-smeared physical surface layer decomposition evaluated on the CPU alongside composite
// matteAlbedoRgb. Keeps pure mineral bedrock/sediment/sand substrate albedo separated from pedogenic soil, terrestrial
// groundcover vegetation, angular talus/scree/moraine deposits, and cryosphere snow/glacial-blue-ice cover so
// downstream shading preserves crisp per-layer material transitions without vertex-RGB mud smearing.
struct SurfaceMaterialLayerStack {
    glm::vec3 mineralSubstrateAlbedoRgb{0.18f, 0.16f, 0.14f};
    float soilCoverFraction = 0.0f;
    float vegetationCoverFraction = 0.0f;
    float talusScreeCoverFraction = 0.0f;
    float snowBlanketFraction = 0.0f;
    // Share of the snow/cryosphere blanket that is exposed dense glacial blue ice in [0, 1].
    float glacialBlueIceFraction = 0.0f;
    std::uint8_t lithologyFamily = 0U;
    std::uint8_t soilRegime = 0U;
    std::uint8_t vegetationRegime = 0U;
};

} // namespace derivean::engine::surfaceExplorer
