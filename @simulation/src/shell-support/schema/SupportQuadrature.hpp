#pragma once

#include "shell-support/schema/SupportSection.hpp"

#include <cstddef>
#include <vector>

namespace derivean::simulation::planet {

// Reuse reference pressure panels across stocks. Extend inward only as far as
// the deepest connected stock so far, even when it crosses a reference cut.
struct SupportQuadrature {
    std::size_t nextLayer{};
    std::vector<SupportSection> sections{};
};

} // namespace derivean::simulation::planet
