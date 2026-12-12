#pragma once

#include "world-material/schema/MaterialIdentity.hpp"

namespace derivean::world {

struct MaterialDefinition {
    MaterialIdentity identity;
    std::string structure;
};

} // namespace derivean::world
