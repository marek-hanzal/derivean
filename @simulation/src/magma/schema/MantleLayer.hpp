#pragma once

#include "interior/schema/MantleShell.hpp"
#include "magma/schema/MantleCell.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::magma {

struct MantleLayer {
    interior::MantleShell shell;
    std::vector<MantleCell> cells; // Indexed by the shared surface grid.
    std::uint32_t radialIndex{};
};

} // namespace derivean::simulation::magma
