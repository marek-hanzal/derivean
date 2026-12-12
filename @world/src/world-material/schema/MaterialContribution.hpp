#pragma once

#include "world-material/schema/MaterialIdentity.hpp"
#include "world-material/schema/MaterialPortion.hpp"

namespace derivean::world {

struct MaterialContribution {
    MaterialIdentity identity;
    MaterialPortion portion;
};

} // namespace derivean::world
