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
#include <cmath>
#include <numbers>
#include <ranges>
#include <vector>

namespace derivean::tectonics {

geometry::Vec3 slabPullForceAt(const grid::IcoGrid& grid, const rheology::LidState& lid,
                               const TectonicsState& tectonics, double lithosphereM,
                               std::size_t cell, std::span<const uint8_t> openedCells) {
    const auto& mass = tectonics.slabPullMass;
    const auto& paths = tectonics.underthrust;
    const double cellLid = lithosphereDepthAt(lid, lithosphereM, cell);
    if ((mass.empty() && paths.empty()) || cellLid <= 0.0 || (!openedCells.empty() && openedCells[cell])) return {};
    const geometry::Vec3 up = grid.centre[cell];
    std::array<double, 6> attached{};
    if (!mass.empty()) attached = mass[cell];
    auto next = std::ranges::lower_bound(paths, int32_t(cell), {}, &SlabPathContact::donor);
    for (; next != paths.end() && next->donor == int32_t(cell); ++next) {
        const auto& edge = grid.edges[next->edge];
        const int other = edge.left == int32_t(cell) ? edge.right : edge.left;
        if (lithosphereDepthAt(lid, lithosphereM, std::size_t(other)) <= 0.0
            || (!openedCells.empty() && openedCells[std::size_t(other)])) continue;
        for (int k = 0; k < grid.degree[cell]; ++k)
            if (grid.cellEdges[cell][k] == next->edge) attached[k] += next->path.signedAttachedKg;
    }
    geometry::Vec3 pull{};
    // Stress guide transmits a net horizontal fraction along the descending contact
    // (Schellart 2004; Elsasser 1969; Bott 1993, credits/planet.md), capped per metre and per cell.
    constexpr double forcePerMass = SlabStressGuideEfficiency * physics::Gravity;
    const double edgeCapNPerM = std::min(MaxNetSlabPullNPerM, plateTensileGuideNPerM(cellLid));
    for (int k = 0; k < grid.degree[cell]; ++k) {
        if (attached[k] <= 0.0) continue;
        const int neighbor = grid.neighbors[cell][k];
        if (lithosphereDepthAt(lid, lithosphereM, std::size_t(neighbor)) <= 0.0
            || (!openedCells.empty() && openedCells[std::size_t(neighbor)])) continue;
        const double edgeLen = grid.edges[std::size_t(grid.cellEdges[cell][k])].length;
        const geometry::Vec3 across = grid.centre[std::size_t(neighbor)];
        const geometry::Vec3 toward = normalized(across - up * dot(up, across));
        pull = pull + toward * std::min(attached[k] * forcePerMass, edgeCapNPerM * edgeLen);
    }
    const double pullMag = length(pull);
    const double cellCapN = edgeCapNPerM * (2.0 * std::sqrt(grid.area[cell] / std::numbers::pi));
    return pullMag > cellCapN ? pull * (cellCapN / pullMag) : pull;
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
        std::vector<geometry::Vec3> donorPull;
        std::vector<double> donorDrag;
        std::vector<double> donorOwnShare;
        std::vector<std::array<double, 6>> donorOuterShare;
        std::vector<double> donorGuide;
    };
    static thread_local SlabPullWorkspace tlsSp;
    auto& pathStart = tlsSp.pathStart;
    auto& hasOutgoingSlab = tlsSp.hasOutgoingSlab;
    auto& donorPull = tlsSp.donorPull;
    auto& donorDrag = tlsSp.donorDrag;
    auto& donorOwnShare = tlsSp.donorOwnShare;
    auto& donorOuterShare = tlsSp.donorOuterShare;
    auto& donorGuide = tlsSp.donorGuide;
    pathStart.assign(std::size_t(n) + 1, 0);
    for (const auto& p : paths) ++pathStart[std::size_t(p.donor) + 1];
    for (int i = 0; i < n; ++i) pathStart[std::size_t(i + 1)] += pathStart[std::size_t(i)];
    hasOutgoingSlab.assign(std::size_t(n), 0);
    donorPull.assign(std::size_t(n), geometry::Vec3{});
    donorDrag.assign(std::size_t(n), 0.0);
    donorOwnShare.assign(std::size_t(n), 1.0);
    donorOuterShare.assign(std::size_t(n), std::array<double, 6>{});
    donorGuide.assign(out.donorStressGuide.begin(), out.donorStressGuide.end());

    // Stokes boundary-layer terminal slab sinking velocity scaling v_term = v_ref / eta_ratio^(2/3)
    // (Goes et al. 2008 Fig. 2, v_ref = 15 cm/yr at modern Tp; Foley & Bercovici 2014 §3.1).
    constexpr double ReferenceTerminalSlabSpeedMYr = 0.15;
    const double bulkViscRatio = std::max(1.0e-12, mantle::mantleSolidViscosityRatio(ctx.mantlePotentialKelvin));
    const double invBulkViscTwoThirds = 1.0 / core::approx::cbrt(bulkViscRatio * bulkViscRatio);
    const double terminalSlabSpeed = ReferenceTerminalSlabSpeedMYr * invBulkViscTwoThirds;
    const double refRollbackFloorSpeed = mantle::ReferenceMantleSpeedMPerYear * invBulkViscTwoThirds;
    constexpr double forcePerMass = SlabStressGuideEfficiency * physics::Gravity;
    constexpr double OuterRiseShare = 0.50;
    const bool hasMass = !mass.empty();

    const auto contactDisconnected = [&](int a, int b) {
        return view.cachedLid[std::size_t(a)] <= 0.0 || view.cachedLid[std::size_t(b)] <= 0.0
            || (!view.openedCells.empty() && (view.openedCells[std::size_t(a)] || view.openedCells[std::size_t(b)]));
    };
    const auto forCells = [&](const auto& fn) {
        if (workers && n >= 2048) workers->parallelFor(n, fn, 512);
        else fn(0, n);
    };

    // Pass 1: downgoing donor slab pull bounded by plate tensile stress-guide strength
    // and effective trench diameter 2*sqrt(A/pi) (Elsasser 1969; Bott 1993; Schellart 2004).
    forCells([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const uint32_t pBegin = pathStart[std::size_t(i)], pEnd = pathStart[std::size_t(i + 1)];
            if ((!hasMass && pBegin == pEnd) || view.cachedLid[std::size_t(i)] <= 0.0
                || (!view.openedCells.empty() && view.openedCells[std::size_t(i)])) continue;
            const uint8_t deg = grid.degree[std::size_t(i)];
            std::array<double, 6> attached{};
            bool anyAttached = false;
            if (hasMass) {
                for (uint8_t k = 0; k < deg; ++k) {
                    const double m = mass[std::size_t(i)][k];
                    if (m != 0.0 && !contactDisconnected(i, grid.neighbors[std::size_t(i)][k])) {
                        attached[k] = m;
                        anyAttached = true;
                    }
                }
            }
            for (uint32_t pi = pBegin; pi < pEnd; ++pi) {
                const auto& c = paths[pi];
                const auto& edge = grid.edges[std::size_t(c.edge)];
                const int other = edge.left == i ? edge.right : edge.left;
                if (contactDisconnected(i, other)) continue;
                for (uint8_t k = 0; k < deg; ++k) {
                    if (grid.neighbors[std::size_t(i)][k] == other) {
                        attached[k] += c.path.signedAttachedKg;
                        anyAttached = true;
                        break;
                    }
                }
            }
            if (!anyAttached) continue;
            const double edgeCapNPerM = std::min(MaxNetSlabPullNPerM, plateTensileGuideNPerM(view.cachedLid[std::size_t(i)]));
            const geometry::Vec3 centre = grid.centre[std::size_t(i)];
            geometry::Vec3 pull{};
            double totalPullMagN = 0.0;
            for (uint8_t k = 0; k < deg; ++k) {
                // Skip buoyant (<= 0) contacts: buoyant slabs retract up-dip and flex vertically
                // (Gurnis et al. 2004), never injecting zero-drag backward kicks into the plate.
                if (attached[k] <= 0.0) continue;
                const int neighbor = grid.neighbors[std::size_t(i)][k];
                if (contactDisconnected(i, neighbor)) continue;
                const double edgeLen = grid.edges[std::size_t(grid.cellEdges[std::size_t(i)][k])].length;
                const geometry::Vec3 toward = grid.centre[std::size_t(neighbor)] - centre * dot(grid.centre[std::size_t(neighbor)], centre);
                const double span = length(toward);
                if (span > 0.0) {
                    const double cappedPullN = std::min(attached[k] * forcePerMass, edgeCapNPerM * edgeLen);
                    pull = pull + toward * (cappedPullN / span);
                    totalPullMagN += cappedPullN;
                }
            }
            const double pullMag = length(pull);
            if (!(pullMag > 0.0) || !(totalPullMagN > 0.0)) continue;
            const double cellCapN = edgeCapNPerM * (2.0 * std::sqrt(grid.area[std::size_t(i)] / std::numbers::pi));
            if (pullMag > cellCapN) {
                const double s = cellCapN / pullMag;
                pull = pull * s;
                totalPullMagN *= s;
            }
            hasOutgoingSlab[std::size_t(i)] = 1;
            donorPull[std::size_t(i)] = pull;
            donorDrag[std::size_t(i)] =
                (totalPullMagN * astronomy::JulianYear) / (terminalSlabSpeed * grid.area[std::size_t(i)] * petrology::BasalDrag);
            const geometry::Vec3 pullDir = pull * (1.0 / length(pull));
            std::array<double, 6> align{};
            double outerW = 0.0;
            for (uint8_t k = 0; k < deg; ++k) {
                if (attached[k] > 0.0) continue;
                const int nb = grid.neighbors[std::size_t(i)][k];
                if (contactDisconnected(i, nb)) continue;
                const geometry::Vec3 d = grid.centre[std::size_t(nb)] - centre * dot(grid.centre[std::size_t(nb)], centre);
                const double dLen = length(d);
                if (dLen > 0.0) {
                    const double a = -dot(d, pullDir) / dLen;
                    if (a > 0.0) { align[k] = a; outerW += a; }
                }
            }
            if (outerW > 0.0) {
                donorOwnShare[std::size_t(i)] = 1.0 - OuterRiseShare;
                for (uint8_t k = 0; k < deg; ++k)
                    if (align[k] > 0.0) donorOuterShare[std::size_t(i)][k] = OuterRiseShare * (align[k] / outerW);
            }
        }
    });

    // Pass 1b: deterministic gather distributing horizontal slab pull across the donor and its
    // trailing flexural outer-rise ring (Watts 2001; Elsasser 1969), conserving exact total force.
    forCells([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            if (view.cachedLid[std::size_t(i)] <= 0.0
                || (!view.openedCells.empty() && view.openedCells[std::size_t(i)])) continue;
            const double ownShare = donorOwnShare[std::size_t(i)];
            geometry::Vec3 force = donorPull[std::size_t(i)] * ownShare;
            double drag = donorDrag[std::size_t(i)] * ownShare;
            const geometry::Vec3 ci = grid.centre[std::size_t(i)];
            const double invAreaI = 1.0 / grid.area[std::size_t(i)];
            const uint8_t deg = grid.degree[std::size_t(i)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int nb = grid.neighbors[std::size_t(i)][k];
                if (!hasOutgoingSlab[std::size_t(nb)] || contactDisconnected(i, nb)) continue;
                const uint8_t nbDeg = grid.degree[std::size_t(nb)];
                double share = 0.0;
                for (uint8_t dk = 0; dk < nbDeg; ++dk) {
                    if (grid.neighbors[std::size_t(nb)][dk] == i) { share = donorOuterShare[std::size_t(nb)][dk]; break; }
                }
                if (!(share > 0.0)) continue;
                force = force + subductionParallelTransport(donorPull[std::size_t(nb)], grid.centre[std::size_t(nb)], ci) * share;
                drag += donorDrag[std::size_t(nb)] * share * (grid.area[std::size_t(nb)] * invAreaI);
                // Propagate stress-guide continuity across trailing outer-rise cells carrying
                // distributed horizontal slab tension (Elsasser 1969; Watts 2001).
                if (donorGuide.size() == std::size_t(n))
                    out.donorStressGuide[std::size_t(i)] = std::max(out.donorStressGuide[std::size_t(i)], donorGuide[std::size_t(nb)] * share);
            }
            out.slabPull[std::size_t(i)] = force;
            out.passiveDragScale[std::size_t(i)] = drag;
        }
    });

    // Pass 2: deterministic gather of seaward trench-suction traction onto overriding plate margin cells.
    applyTrenchSuction(ctx, view, pathStart, hasOutgoingSlab, refRollbackFloorSpeed, terminalSlabSpeed, out, workers);
}

} // namespace derivean::tectonics
