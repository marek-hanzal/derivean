#pragma once

#include "grid/type/IcoGrid.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"
#include "rheology/fn/LidMomentum.hpp"
#include "rheology/fn/LidMultigrid.hpp"
#include "rheology/type/LidMomentumState.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::rheology {

inline constexpr int LidParallelCells = 2048;

inline double harmonicTriLengthFromInv(double invA, double invB, double invC) {
    if (!(invA > 0.0 && invB > 0.0 && invC > 0.0)) return 0.0;
    return 3.0 / (invA + invB + invC);
}

inline double harmonicTriLength(double a, double b, double c) {
    // Reuss serial (harmonic) triangle compliance allows a single 1-cell fault to
    // realize its full viscosity drop instead of hitting the Voigt 3:1 arithmetic floor,
    // while reducing identically to lambda_0 on uniform plates (Reuss 1929).
    if (!(a > 0.0 && b > 0.0 && c > 0.0)) return 0.0;
    return 3.0 / (1.0 / a + 1.0 / b + 1.0 / c);
}

inline PlanarStrain computeFaceStrain(const std::array<int32_t, 3>& verts, const TriBasis& basis,
                                      std::span<const TangentVector> velocity) {
    PlanarStrain result;
    for (int j = 0; j < 3; ++j) {
        const auto [x, y] = velocity[size_t(verts[j])];
        const auto [a, b] = basis.basis[j];
        result.xx += a.xx * x + b.xx * y;
        result.yy += a.yy * x + b.yy * y;
        result.xy += a.xy * x + b.xy * y;
    }
    return result;
}

void prepareLidMomentumTeamWorkspace(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                                     LidMomentumWorkspace& ws, bool computeShear);

void assembleLidMomentumTeam(const grid::IcoGrid& grid, const double* lenSqPtr,
                             std::span<const geometry::Vec3> velocity,
                             const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing,
                             LidMomentumWorkspace& ws, bool reuseTangentVelocity,
                             int tid, int teamSize, core::Workers::TeamBarrier& barrier);

double lidMomentumForceErrorDeltaTeam(const grid::IcoGrid& grid, const double* lenSqPtr,
                                      const LidMomentumGeometry& geometry, const LidMomentumForcing& forcing,
                                      LidMomentumWorkspace& ws,
                                      int tid, int teamSize, core::Workers::TeamBarrier& barrier,
                                      bool evalInvPrepared = false);

void recoverLidMomentumStrainTeam(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                                  std::span<const TriangleStress> triangles,
                                  std::span<const TangentVector> velocity, std::span<LidStrain> strain,
                                  std::vector<PlanarStrain>& triStrain, std::vector<LidStrain>& squared,
                                  std::vector<TangentVector>& squaredNoShear,
                                  std::span<const double> invLengthSquared, bool computeShear,
                                  int tid, int teamSize, core::Workers::TeamBarrier& barrier);

void recoverLidMomentumStrain(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                              std::span<const TriangleStress> triangles,
                              std::span<const TangentVector> velocity, std::span<LidStrain> strain,
                              std::vector<PlanarStrain>& triStrain, std::vector<LidStrain>& squared,
                              std::vector<TangentVector>& squaredNoShear,
                              core::Workers* workers, std::span<const double> invLengthSquared,
                              bool computeShear = true);

int solveLidMomentumPcgTeam(const LidMomentumGeometry& geometry, LidMomentumWorkspace& ws,
                            std::span<const TangentVector> rhs, std::span<const double> invArea,
                            double toleranceSquared, double tolScale, bool rebuildMg,
                            int tid, int teamSize, core::Workers::TeamBarrier& barrier,
                            const char*& outError);

int solveLidMomentumPcg(const LidMomentumGeometry& geometry, LidMomentumWorkspace& ws,
                        std::span<const TangentVector> rhs, std::span<const double> invArea,
                        double toleranceSquared, double tolScale, bool rebuildMg, core::Workers* workers);

} // namespace derivean::rheology
