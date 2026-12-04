#include "tectonics/fn/Subduction.hpp"
#include "tectonics/fn/SubductionInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabPath.hpp"

#include <algorithm>
#include <array>
#include <ranges>
#include <vector>

namespace derivean::tectonics {

geometry::Vec3 slabPullForceAt(const grid::IcoGrid& grid, const rheology::LidState& lid,
                               const TectonicsState& tectonics, double lithosphereM,
                               std::size_t cell, std::span<const uint8_t> openedCells) {
    const auto& mass = tectonics.slabPullMass;
    const auto& paths = tectonics.underthrust;
    if ((mass.empty() && paths.empty()) || lithosphereDepthAt(lid, lithosphereM, cell) <= 0.0 ||
        (!openedCells.empty() && openedCells[cell])) return {};
    const geometry::Vec3 up = grid.centre[cell];
    std::array<double, 6> attached{};
    if (!mass.empty()) attached = mass[cell];
    auto next = std::ranges::lower_bound(paths, int32_t(cell), {}, &SlabPathContact::donor);
    for (; next != paths.end() && next->donor == int32_t(cell); ++next) {
        const auto& edge = grid.edges[next->edge];
        const int other = edge.left == int32_t(cell) ? edge.right : edge.left;
        if (lithosphereDepthAt(lid, lithosphereM, std::size_t(other)) <= 0.0 || (!openedCells.empty() && openedCells[other])) continue;
        for (int k = 0; k < grid.degree[cell]; ++k)
            if (grid.cellEdges[cell][k] == next->edge) attached[k] += next->path.signedAttachedKg;
    }
    geometry::Vec3 pull{};
    // The stress guide transmits a net horizontal fraction of the weight
    // along the descending contact (Schellart 2004, credits/planet.md), capped
    // via shared MaxNetSlabPullNPerM from SlabGeometry.hpp.
    constexpr double forcePerMass = SlabStressGuideEfficiency * physics::Gravity;
    for (int k = 0; k < grid.degree[cell]; ++k) {
        if (attached[k] <= 0.0) continue;
        const int neighbor = grid.neighbors[cell][k];
        if (lithosphereDepthAt(lid, lithosphereM, std::size_t(neighbor)) <= 0.0
            || (!openedCells.empty() && openedCells[std::size_t(neighbor)])) continue;
        const double edgeLen = grid.edges[std::size_t(grid.cellEdges[cell][k])].length;
        const geometry::Vec3 across = grid.centre[std::size_t(neighbor)];
        const geometry::Vec3 toward = normalized(across - up * dot(up, across));
        pull = pull + toward * std::min(attached[k] * forcePerMass, MaxNetSlabPullNPerM * edgeLen);
    }
    return pull;
}

void computeSlabForcing(const SlabForcingContext& ctx, const SlabForcingView& view,
                        SlabForcingResult& out, core::Workers* workers) {
    applyMegathrustCompliance(ctx, view, out, workers);
    if (out.slabPull.empty()) return;

    const grid::IcoGrid& grid = ctx.grid;
    const int n = grid.cells;
    const auto& paths = ctx.tectonics.underthrust;
    const auto& mass = ctx.tectonics.slabPullMass;

    struct SlabPullWorkspace {
        std::vector<uint32_t> pathStart;
        std::vector<uint8_t> hasOutgoingSlab;
    };
    static thread_local SlabPullWorkspace tlsSp;
    auto& pathStart = tlsSp.pathStart;
    auto& hasOutgoingSlab = tlsSp.hasOutgoingSlab;
    pathStart.assign(std::size_t(n) + 1, 0);
    for (const auto& p : paths) ++pathStart[std::size_t(p.donor) + 1];
    for (int i = 0; i < n; ++i) pathStart[std::size_t(i + 1)] += pathStart[std::size_t(i)];
    hasOutgoingSlab.assign(std::size_t(n), 0);

    // Stokes boundary-layer terminal slab sinking velocity scaling v_term = v_ref / eta_ratio^(2/3)
    // (Goes et al. 2008 Fig. 2, v_ref = 15 cm/yr at modern Tp; Foley & Bercovici 2014 §3.1).
    constexpr double ReferenceTerminalSlabSpeedMYr = 0.15;
    const double bulkViscRatio = std::max(1.0e-12, mantle::mantleSolidViscosityRatio(ctx.mantlePotentialKelvin));
    const double invBulkViscTwoThirds = 1.0 / core::approx::cbrt(bulkViscRatio * bulkViscRatio);
    const double terminalSlabSpeed = ReferenceTerminalSlabSpeedMYr * invBulkViscTwoThirds;
    const double refRollbackFloorSpeed = mantle::ReferenceMantleSpeedMPerYear * invBulkViscTwoThirds;
    constexpr double forcePerMass = SlabStressGuideEfficiency * physics::Gravity;
    const bool hasMass = !mass.empty();

    const auto contactDisconnected = [&](int a, int b) {
        return view.cachedLid[std::size_t(a)] <= 0.0 || view.cachedLid[std::size_t(b)] <= 0.0
            || (!view.openedCells.empty() && (view.openedCells[std::size_t(a)] || view.openedCells[std::size_t(b)]));
    };
    const auto forCells = [&](const auto& fn) {
        if (workers && n >= 2048) workers->parallelFor(n, fn, 512);
        else fn(0, n);
    };

    // Pass 1: downgoing donor slab pull and passive sinking resistance (per-cell write only).
    forCells([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const uint32_t pBegin = pathStart[std::size_t(i)], pEnd = pathStart[std::size_t(i + 1)];
            if ((!hasMass && pBegin == pEnd) || view.cachedLid[std::size_t(i)] <= 0.0
                || (!view.openedCells.empty() && view.openedCells[std::size_t(i)])) continue;
            std::array<double, 6> attached{};
            bool anyAttached = false;
            if (hasMass) {
                for (int k = 0; k < grid.degree[std::size_t(i)]; ++k) {
                    const double m = mass[std::size_t(i)][k];
                    if (m != 0.0 && !contactDisconnected(i, grid.neighbors[std::size_t(i)][k])) {
                        attached[k] = m;
                        anyAttached |= m != 0.0;
                    }
                }
            }
            for (uint32_t pi = pBegin; pi < pEnd; ++pi) {
                const auto& c = paths[pi];
                const auto& edge = grid.edges[std::size_t(c.edge)];
                const int other = edge.left == i ? edge.right : edge.left;
                if (contactDisconnected(i, other)) continue;
                for (int k = 0; k < grid.degree[std::size_t(i)]; ++k) {
                    if (grid.neighbors[std::size_t(i)][k] == other) {
                        attached[k] += c.path.signedAttachedKg;
                        anyAttached = true;
                        break;
                    }
                }
            }
            if (!anyAttached) continue;
            const geometry::Vec3 centre = grid.centre[std::size_t(i)];
            geometry::Vec3 pull{};
            double totalPullMagN = 0.0;
            for (int k = 0; k < grid.degree[std::size_t(i)]; ++k) {
                if (attached[k] == 0.0) continue;
                const int neighbor = grid.neighbors[std::size_t(i)][k];
                if (contactDisconnected(i, neighbor)) continue;
                const double edgeLen = grid.edges[std::size_t(grid.cellEdges[std::size_t(i)][k])].length;
                const geometry::Vec3 toward = grid.centre[std::size_t(neighbor)] - centre * dot(grid.centre[std::size_t(neighbor)], centre);
                const double span = length(toward);
                if (span > 0.0) {
                    const double rawPullN = attached[k] * forcePerMass;
                    const double cappedPullN = std::clamp(rawPullN, -MaxNetSlabPullNPerM * edgeLen, MaxNetSlabPullNPerM * edgeLen);
                    pull = pull + toward * (cappedPullN / span);
                    if (cappedPullN > 0.0) totalPullMagN += cappedPullN;
                }
            }
            if (totalPullMagN > 0.0) {
                hasOutgoingSlab[std::size_t(i)] = 1;
                out.passiveDragScale[std::size_t(i)] =
                    (totalPullMagN * astronomy::JulianYear) / (terminalSlabSpeed * grid.area[std::size_t(i)] * petrology::BasalDrag);
            }
            out.slabPull[std::size_t(i)] = pull;
        }
    });

    // Pass 2: deterministic gather of seaward trench-suction traction onto overriding plate margin cells.
    forCells([&](int begin, int end) {
        for (int j = begin; j < end; ++j) {
            if (view.cachedLid[std::size_t(j)] <= 0.0 || (!view.openedCells.empty() && view.openedCells[std::size_t(j)])) continue;
            const uint8_t deg = grid.degree[std::size_t(j)];
            const geometry::Vec3 centreJ = grid.centre[std::size_t(j)];
            geometry::Vec3 suction{};
            double suctionDrag = 0.0;
            for (uint8_t k = 0; k < deg; ++k) {
                const int donor = grid.neighbors[std::size_t(j)][k];
                if (!hasOutgoingSlab[std::size_t(donor)] || contactDisconnected(donor, j)) continue;
                const int edgeIdx = grid.cellEdges[std::size_t(j)][k];
                const grid::IcoEdge& edge = grid.edges[std::size_t(edgeIdx)];
                if (!(edge.length > 0.0)) continue;
                double attKg = 0.0;
                if (hasMass) {
                    const uint8_t dDeg = grid.degree[std::size_t(donor)];
                    for (uint8_t dk = 0; dk < dDeg; ++dk) {
                        if (grid.neighbors[std::size_t(donor)][dk] == j) {
                            attKg += mass[std::size_t(donor)][dk];
                            break;
                        }
                    }
                }
                const uint32_t pBegin = pathStart[std::size_t(donor)], pEnd = pathStart[std::size_t(donor + 1)];
                for (uint32_t pi = pBegin; pi < pEnd; ++pi) {
                    if (paths[pi].edge == edgeIdx) attKg += paths[pi].path.signedAttachedKg;
                }
                const double cappedPullN = std::clamp(attKg * forcePerMass,
                                                      -MaxNetSlabPullNPerM * edge.length,
                                                      MaxNetSlabPullNPerM * edge.length);
                if (!(cappedPullN > 0.0)) continue;
                const SlabDynamics dyn = slabDynamicsForContact(ctx, view, donor, j, edge);
                const double suctionNPerM = slabTrenchSuctionNPerM(cappedPullN / edge.length, dyn.dipRad, dyn.rollbackPropensity);
                if (!(suctionNPerM > 0.0)) continue;
                const geometry::Vec3 towardDonor = grid.centre[std::size_t(donor)] - centreJ * dot(grid.centre[std::size_t(donor)], centreJ);
                const double span = length(towardDonor);
                if (span > 0.0) {
                    const double suctionN = suctionNPerM * edge.length;
                    suction = suction + towardDonor * (suctionN / span);
                    const double vCap = std::max(dyn.rollbackSpeedMPerYr, refRollbackFloorSpeed);
                    suctionDrag += (suctionN * astronomy::JulianYear) / (vCap * grid.area[std::size_t(j)] * petrology::BasalDrag);
                }
            }
            if (suctionDrag > 0.0) {
                out.slabPull[std::size_t(j)] = out.slabPull[std::size_t(j)] + suction;
                out.passiveDragScale[std::size_t(j)] += suctionDrag;
            }
        }
    });
}

} // namespace derivean::tectonics
