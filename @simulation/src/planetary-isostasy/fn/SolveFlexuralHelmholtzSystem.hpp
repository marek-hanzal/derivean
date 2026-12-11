#pragma once

#include "planetary-isostasy/schema/CompressedFlexuralGraph.hpp"

#include <cstddef>

namespace derivean::simulation::planetaryIsostasy {

// Solves the symmetric positive-definite TPFA screened Helmholtz system (M + K_flex) * p = F_raw via scale-invariant
// Jacobi-preconditioned Conjugate Gradient using cancellation-free gather flux evaluation (branchless 6-tap gather on
// SCVT duals, general CSR gather on arbitrary meshes), exact true-residual verification, a binary64 backward-error
// stagnation guard, and post-rescale Pascal residual verification across the IEEE-754 normal binary64 operating range
// (Droniou 2014; Hestenes & Stiefel 1952; Higham 2002). Rejects non-finite, asymmetric, non-positive, or unconverged
// inputs atomically without modifying `solutionPascals`.
[[nodiscard]] bool solveFlexuralHelmholtzSystem(std::size_t cellCount, const double* cellAreasSquareMeters,
                                                const CompressedFlexuralGraph& graph,
                                                const double* rightHandSideNewtons, double* solutionPascals);

} // namespace derivean::simulation::planetaryIsostasy
