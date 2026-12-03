#include "tectonics/fn/SubductionInternal.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "planet/type/Planet.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "isostasy/fn/ElasticThickness.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabPath.hpp"

#include <algorithm>

namespace derivean::tectonics {

// Evaluates instantaneous dynamic slab dip and rollback kinematics for donor -> overriding
// across `edge` from serialized planet state (Lallemand, Heuret & Boutelier 2005; Heuret &
// Lallemand 2005; Schellart et al. 2007, 2008; Funiciello et al. 2008). Overriding-plate
// absolute motion v_up is sampled on the landward interior behind the forearc margin cell
// so trench-suction motion of the margin sliver itself does not cancel rollback.
SlabDynamics slabDynamicsForContact(const planet::Planet& planet, const rheology::SlabForcingView& view,
                                    int donor, int overriding, const grid::IcoEdge& edge) {
    const double donorLid = lithosphereDepthAt(planet, std::size_t(donor));
    if (!(donorLid > 0.0)) return {};
    const grid::IcoGrid& grid = *planet.grid;
    const double intactTe = isostasy::effectiveElasticThicknessM(planet, std::size_t(donor), false);
    const double excessKgM2 = view.columnLoads[std::size_t(donor)].sinking.excessKgM2;
    const geometry::Vec3 towardOver = edge.normal * (edge.left == donor ? 1.0 : -1.0);
    const geometry::Vec3 trenchMid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
    const bool hasVel = planet.lid.velocity.size() == std::size_t(grid.cells);
    double overTrenchwardSum = 0.0;
    int overInteriorCount = 0;
    if (hasVel) {
        const geometry::Vec3 overPos = grid.centre[std::size_t(overriding)];
        const uint8_t deg = grid.degree[std::size_t(overriding)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int nb = grid.neighbors[std::size_t(overriding)][k];
            if (nb == donor || lithosphereDepthAt(planet, std::size_t(nb)) <= 0.0) continue;
            if (dot(grid.centre[std::size_t(nb)] - overPos, towardOver) <= 0.0) continue;
            const geometry::Vec3 rel = subductionParallelTransport(
                planet.lid.velocity[std::size_t(nb)] - view.basalTarget[std::size_t(nb)],
                grid.centre[std::size_t(nb)], trenchMid);
            overTrenchwardSum += dot(rel, towardOver * -1.0);
            ++overInteriorCount;
        }
        if (overInteriorCount == 0 && lithosphereDepthAt(planet, std::size_t(overriding)) > 0.0) {
            const geometry::Vec3 rel = subductionParallelTransport(
                planet.lid.velocity[std::size_t(overriding)] - view.basalTarget[std::size_t(overriding)],
                overPos, trenchMid);
            overTrenchwardSum = dot(rel, towardOver * -1.0);
            overInteriorCount = 1;
        }
    }
    const double overTrenchwardMPerYr = overInteriorCount > 0 ? (overTrenchwardSum / double(overInteriorCount)) : 0.0;
    double convMPerYr = 0.0;
    if (hasVel) {
        const geometry::Vec3 vDonor = subductionParallelTransport(planet.lid.velocity[std::size_t(donor)], grid.centre[std::size_t(donor)], trenchMid);
        const geometry::Vec3 vOver = subductionParallelTransport(planet.lid.velocity[std::size_t(overriding)], grid.centre[std::size_t(overriding)], trenchMid);
        convMPerYr = std::max(0.0, dot(vDonor - vOver, towardOver));
    }
    const double viscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(view.localMantleK[std::size_t(donor)]));
    return computeSlabDynamics({donorLid, intactTe, excessKgM2, overTrenchwardMPerYr, convMPerYr, viscRatio});
}

void applyMegathrustCompliance(planet::Planet& planet, const rheology::SlabForcingView& view,
                               rheology::SlabForcingResult& out, core::Workers* workers) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const bool hasUnderthrust = !planet.tectonics.underthrust.empty();
    const bool hasDeepPull = !planet.tectonics.slabPullMass.empty();

    // Match Subduction's disconnection predicate 1:1 BEFORE megathrust compliance and
    // slab-pull force assembly so an open/refrozen donor OR overriding host never exerts
    // ghost slab pull, trench suction, or megathrust weakening across a detached edge.
    const auto contactDisconnected = [&](int a, int b) {
        return view.cachedLid[std::size_t(a)] <= 0.0 || view.cachedLid[std::size_t(b)] <= 0.0
            || (!view.openedCells.empty() && (view.openedCells[std::size_t(a)] || view.openedCells[std::size_t(b)]));
    };
    if (hasDeepPull) {
        const auto clearDisconnected = [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                auto& pullRow = planet.tectonics.slabPullMass[std::size_t(i)];
                const uint8_t deg = grid.degree[std::size_t(i)];
                for (uint8_t k = 0; k < deg; ++k) {
                    if (pullRow[k] != 0.0 && contactDisconnected(i, grid.neighbors[std::size_t(i)][k]))
                        pullRow[k] = 0.0;
                }
            }
        };
        if (workers && n >= 2048) workers->parallelFor(n, clearDisconnected, 512);
        else clearDisconnected(0, n);
    }

    // Smooth inter-plate megathrust interface compliance computed directly from Gao & Wang (2014)
    // megathrust shear stress (~15 MPa at 5e-15 s^-1 -> MegathrustViscosityPaS = 1.5e21 Pa s)
    // over MaximumLithosphereViscosity (Flesch et al. 2000; Rudi et al. 2020).
    constexpr double MegathrustCompliance = rheology::MegathrustViscosityPaS / rheology::MaximumLithosphereViscosity;
    const double logMegathrustCompliance = core::exact::log(MegathrustCompliance);
    const auto applyMegathrust = [&](int donor, const grid::IcoEdge& edge, double pullKg) {
        if (donor < 0 || !(edge.length > 0.0) || !(pullKg > 0.0)) return;
        const int overriding = edge.left == donor ? edge.right : edge.left;
        if (contactDisconnected(donor, overriding)) return;
        const double donorLid = view.cachedLid[std::size_t(donor)];
        const SlabDynamics dyn = slabDynamicsForContact(planet, view, donor, overriding, edge);
        const double hingeForceNPerM = slabHingeResistanceNPerM(
            isostasy::effectiveElasticThicknessM(planet, std::size_t(donor), false), donorLid, dyn.dipRad);
        if (!(hingeForceNPerM > 0.0)) return;
        const double pullForceNPerM = (pullKg / edge.length) * physics::Gravity * slabDescent(dyn.dipRad);
        const double onsetForceNPerM = petrology::MinFaultFriction * hingeForceNPerM;
        if (pullForceNPerM <= onsetForceNPerM) return;
        const double ramp = std::clamp((pullForceNPerM - onsetForceNPerM) / ((1.0 - petrology::MinFaultFriction) * hingeForceNPerM), 0.0, 1.0);
        const double c = core::exact::exp(ramp * logMegathrustCompliance);
        out.triCompliance[std::size_t(edge.triA)] = std::min(out.triCompliance[std::size_t(edge.triA)], c);
        out.triCompliance[std::size_t(edge.triB)] = std::min(out.triCompliance[std::size_t(edge.triB)], c);
        out.donorStressGuide[std::size_t(donor)] = std::max(out.donorStressGuide[std::size_t(donor)], 1.0 - c);
    };
    if (hasUnderthrust) {
        for (const auto& p : planet.tectonics.underthrust)
            applyMegathrust(p.donor, grid.edges[std::size_t(p.edge)], p.path.signedAttachedKg);
    }
    if (hasDeepPull) {
        for (int i = 0; i < n; ++i) {
            const uint8_t deg = grid.degree[std::size_t(i)];
            for (uint8_t k = 0; k < deg; ++k)
                applyMegathrust(i, grid.edges[std::size_t(grid.cellEdges[std::size_t(i)][k])],
                                planet.tectonics.slabPullMass[std::size_t(i)][k]);
        }
    }
}

} // namespace derivean::tectonics
