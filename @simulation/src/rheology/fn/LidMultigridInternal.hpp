#pragma once

#include "rheology/fn/LidMultigrid.hpp"

#include <array>
#include <span>

namespace derivean::rheology {

// Inside a persistent team (sub-microsecond barriers), L4 (2,562 cells) and authoritative L5 (10,242 cells)
// parallelize cleanly; L3..L0 (<= 642 cells) execute serially on tid=0 with zero barriers.
inline constexpr int MgTeamParallelCells = 2048;
inline constexpr int MgSetupParallelCells = 4096;
inline constexpr int MgSetupParallelEdges = 4096;

// Optimal 2-step Chebyshev polynomial smoother weights on [0.35, 3.05].
// Every P1 element stiffness K_T >= 0 couples 3 vertices, so Cauchy-Schwarz guarantees
// lambda_max(D^-1 A) <= 3.0 unconditionally on the fine grid and every Galerkin coarse grid.
// With omega1, omega2 in symmetric order pre/post, M_V^-1 is strictly SPD.
inline constexpr float ChebLambda2 = float(1.70 - 1.35 * 0.70710678118654752440);
inline constexpr float ChebOmega1 = LidChebOmega1;
inline constexpr float ChebOmega2 = 1.0f / ChebLambda2;

void factorL0Cholesky(const grid::IcoGrid& l0, std::span<const Block2x2> diag, std::span<const Block2x2> edges,
                      std::array<double, 24 * 24>& L, bool& factored);
void solveL0Cholesky(const std::array<double, 24 * 24>& L, std::span<const TangentVector> rhs,
                     std::span<TangentVector> out);
void solveL0Cholesky(const std::array<double, 24 * 24>& L, std::span<const TangentVectorF32> rhs,
                     std::span<TangentVectorF32> out);

void spmvSmoothStepF32Range(int first, int last, const LidRow4F32* __restrict rows4,
                            const ColBlock2x2F32* __restrict invPtr,
                            const LidNbr4* __restrict nbr4,
                            const TangentVectorF32* __restrict bPtr,
                            const TangentVectorF32* __restrict uPtr,
                            TangentVectorF32* __restrict outPtr, float omega);

double spmvSmoothStepToDoubleDotRange(int first, int last, const LidRow4F32* __restrict rows4,
                                      const ColBlock2x2F32* __restrict invPtr,
                                      const LidNbr4* __restrict nbr4,
                                      const TangentVectorF32* __restrict bPtr,
                                      const TangentVector* __restrict rhsPtr,
                                      const TangentVectorF32* __restrict uPtr,
                                      TangentVector* __restrict outPtr, float omega);

void spmvResidualF32Range(int first, int last, const LidRow4F32* __restrict rows4,
                          const LidNbr4* __restrict nbr4,
                          const TangentVectorF32* __restrict bPtr,
                          const TangentVectorF32* __restrict uPtr,
                          TangentVectorF32* __restrict resPtr);

void restrictLidMultigridLevel(const LidMultigridHierarchy& mg, LidMultigridWorkspace& ws,
                               int l, int first, int last);
void prolongLidMultigridLevel(const LidMultigridHierarchy& mg, LidMultigridWorkspace& ws,
                              int l, int first, int last);

} // namespace derivean::rheology
