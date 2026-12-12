#pragma once

#include "interior/schema/MantleShell.hpp"

#include <vector>

namespace derivean::simulation::interior {

struct MantleProfile {
    std::vector<MantleShell> shells;
};

} // namespace derivean::simulation::interior
