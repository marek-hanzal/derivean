#pragma once

#include "world-material/schema/MaterialIdentity.hpp"

namespace derivean::simulation::magma {

[[nodiscard]] inline const world::MaterialIdentity& retainedSilicateIdentity() {
    static const world::MaterialIdentity identity{"silicate", 2};
    return identity;
}

} // namespace derivean::simulation::magma
