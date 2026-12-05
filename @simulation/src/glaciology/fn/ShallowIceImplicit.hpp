#pragma once

#include "glaciology/fn/ShallowIceFlow.hpp"

#include <cstdint>
#include <span>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::glaciology {

// Solves the strictly SPD M-matrix Backward-Euler SIA linear system:
//   (A_i / dt + sum_e C_e) h_i - sum_{e,dry} C_e h_j = (A_i / dt) hPrev_i + sum_e C_e (b_j^* - b_i)
// with Dirichlet h = 0 on submerged ocean cells and fixed-block 1-vs-N bit-exact Jacobi-PCG.
int solveShallowIceImplicitStep(const grid::IcoGrid& grid,
                                std::span<const float> bedElevationM,
                                std::span<const uint8_t> oceanWet,
                                double seaLevelM,
                                double dtSub,
                                ShallowIceScratch& sc,
                                core::Workers* workers);

} // namespace derivean::glaciology
