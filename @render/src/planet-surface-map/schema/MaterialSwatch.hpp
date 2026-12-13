#pragma once

#include "world-material/schema/MaterialIdentity.hpp"
#include "world-material/schema/MaterialState.hpp"

#include <glm/vec4.hpp>
#include <optional>

namespace derivean::render::world {

struct MaterialSwatch {
    ::derivean::world::MaterialState state;
    std::optional<::derivean::world::MaterialIdentity> identity;
    glm::vec4 color;
    bool hasEnergyReference = false;
};

} // namespace derivean::render::world
