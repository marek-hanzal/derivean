#pragma once

#include "surface-bolides/schema/BolideMeteoriteClass.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceBolides {

// Strictly matte optical and thermal properties for a classified extraterrestrial bolide meteorite species.
struct BolideMeteoriteProfile {
    BolideMeteoriteClass meteoriteClass = BolideMeteoriteClass::OrdinaryChondrite;
    const char* shortLabel = "Chondrite";
    const char* displayName = "Ordinary Chondrite";
    glm::vec3 matteAlbedoRgb{0.34f, 0.29f, 0.22f};
    float radiativeEmissivity = 0.90f;
    bool hasMetallicIronPhase = false;
};

} // namespace derivean::engine::surfaceBolides
