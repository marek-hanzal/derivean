#include "tectonics/fn/SubductionInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/ElasticThickness.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabPath.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::tectonics {

// Elsasser (1969); Bott (1993); Conrad & Lithgow-Bertelloni (2002), credits/planet.md:
// exact depth-integrated hydrostatic Mohr-Coulomb / Anderson-Byerlee normal-faulting
// tensile capacity F_ext(h_b) = [sin(phi)/(1+sin(phi))] * (rho_m - rho_w) * g * h_b^2
// across the oceanic brittle core (h_b ~= 0.59*H, ~650-700 C BDT), bounded by a 0.80
// stress-guide safety share so horizontal slab pull cannot neck thin oceanic plates.
double plateTensileGuideNPerM(double lidM) {
    if (!(lidM > 0.0)) return 0.0;
    const double mu = petrology::ByerleeHighFriction;
    const double sinPhi = mu / std::sqrt(1.0 + mu * mu);
    const double extFactor = sinPhi / (1.0 + sinPhi);
    constexpr double HydrostaticBuoyancy = 1.0 - physics::SeawaterDensity / petrology::MantleDensity;
    constexpr double BrittleDepthShare = 0.59;
    constexpr double GuideSafetyShare = 0.80;
    const double hb = BrittleDepthShare * lidM;
    return GuideSafetyShare * extFactor * HydrostaticBuoyancy * petrology::MantleDensity * physics::Gravity * hb * hb;
}

// Evaluates instantaneous dynamic slab dip and rollback kinematics for donor -> overriding
// across `edge` from serialized planet state (Lallemand, Heuret & Boutelier 2005; Heuret &
// Lallemand 2005; Schellart et al. 2007, 2008; Funiciello et al. 2008). Overriding-plate
// absolute motion v_up is sampled on the landward interior behind the forearc margin cell
// so trench-suction motion of the margin sliver itself does not cancel rollback.
SlabDynamics slabDynamicsForContact(const SlabForcingContext& ctx, const SlabForcingView& view,
                                    int donor, int overriding, const grid::IcoEdge& edge) {
    const double donorLid = lithosphereDepthAt(ctx.lid, ctx.lithosphereM, std::size_t(donor));
    if (!(donorLid > 0.0)) return {};
    const grid::IcoGrid& grid = ctx.grid;
    const ElasticThicknessInput teIn{grid, ctx.crust, ctx.lid, ctx.tectonics, ctx.mantleTemp,
                                     ctx.surfaceKelvin, ctx.surfaceThermalResponse,
                                     ctx.mantlePotentialKelvin, ctx.lithosphereM, ctx.ageYears};
    const double intactTe = effectiveElasticThicknessM(teIn, std::size_t(donor), false);
    const double excessKgM2 = view.columnLoads[std::size_t(donor)].sinking.excessKgM2;
    const geometry::Vec3 towardOver = edge.normal * (edge.left == donor ? 1.0 : -1.0);
    const geometry::Vec3 trenchMid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
    const bool hasVel = ctx.lid.velocity.size() == std::size_t(grid.cells);
    double overTrenchwardSum = 0.0;
    int overInteriorCount = 0;
    if (hasVel) {
        const geometry::Vec3 overPos = grid.centre[std::size_t(overriding)];
        const uint8_t deg = grid.degree[std::size_t(overriding)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int nb = grid.neighbors[std::size_t(overriding)][k];
            if (nb == donor || lithosphereDepthAt(ctx.lid, ctx.lithosphereM, std::size_t(nb)) <= 0.0) continue;
            if (dot(grid.centre[std::size_t(nb)] - overPos, towardOver) <= 0.0) continue;
            const geometry::Vec3 rel = subductionParallelTransport(
                ctx.lid.velocity[std::size_t(nb)] - view.basalTarget[std::size_t(nb)],
                grid.centre[std::size_t(nb)], trenchMid);
            overTrenchwardSum += dot(rel, towardOver * -1.0);
            ++overInteriorCount;
        }
        if (overInteriorCount == 0 && lithosphereDepthAt(ctx.lid, ctx.lithosphereM, std::size_t(overriding)) > 0.0) {
            const geometry::Vec3 rel = subductionParallelTransport(
                ctx.lid.velocity[std::size_t(overriding)] - view.basalTarget[std::size_t(overriding)],
                overPos, trenchMid);
            overTrenchwardSum = dot(rel, towardOver * -1.0);
            overInteriorCount = 1;
        }
    }
    const double overTrenchwardMPerYr = overInteriorCount > 0 ? (overTrenchwardSum / double(overInteriorCount)) : 0.0;
    double convMPerYr = 0.0;
    if (hasVel) {
        const geometry::Vec3 vDonor = subductionParallelTransport(ctx.lid.velocity[std::size_t(donor)], grid.centre[std::size_t(donor)], trenchMid);
        const geometry::Vec3 vOver = subductionParallelTransport(ctx.lid.velocity[std::size_t(overriding)], grid.centre[std::size_t(overriding)], trenchMid);
        convMPerYr = std::max(0.0, dot(vDonor - vOver, towardOver));
    }
    const double viscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(view.localMantleK[std::size_t(donor)]));
    return computeSlabDynamics({donorLid, intactTe, excessKgM2, overTrenchwardMPerYr, convMPerYr, viscRatio});
}

void applyMegathrustCompliance(const SlabForcingContext& ctx, const SlabForcingView& view,
                               SlabForcingResult& out, core::Workers* workers) {
    const grid::IcoGrid& grid = ctx.grid;
    const int n = grid.cells;
    const bool hasUnderthrust = !ctx.tectonics.underthrust.empty();
    const bool hasDeepPull = !ctx.tectonics.slabPullMass.empty();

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
                auto& pullRow = ctx.tectonics.slabPullMass[std::size_t(i)];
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
    const ElasticThicknessInput teIn{grid, ctx.crust, ctx.lid, ctx.tectonics, ctx.mantleTemp,
                                     ctx.surfaceKelvin, ctx.surfaceThermalResponse,
                                     ctx.mantlePotentialKelvin, ctx.lithosphereM, ctx.ageYears};
    const auto applyMegathrust = [&](int donor, const grid::IcoEdge& edge, double pullKg) {
        if (donor < 0 || !(edge.length > 0.0) || !(pullKg > 0.0)) return;
        const int overriding = edge.left == donor ? edge.right : edge.left;
        if (contactDisconnected(donor, overriding)) return;
        const double donorLid = view.cachedLid[std::size_t(donor)];
        const SlabDynamics dyn = slabDynamicsForContact(ctx, view, donor, overriding, edge);
        const double hingeForceNPerM = slabHingeResistanceNPerM(
            effectiveElasticThicknessM(teIn, std::size_t(donor), false), donorLid, dyn.dipRad);
        if (!(hingeForceNPerM > 0.0)) return;
        const double rawPullNPerM = (pullKg / edge.length) * physics::Gravity * slabDescent(dyn.dipRad);
        const double pullForceNPerM = std::min(rawPullNPerM, plateTensileGuideNPerM(donorLid));
        // Smooth megathrust decoupling once stress-guide-bounded slab pull exceeds 25% of the
        // 15 MPa megathrust / bending hinge resistance (Gao & Wang 2014; Elsasser 1969).
        const double onsetForceNPerM = 0.25 * hingeForceNPerM;
        if (pullForceNPerM <= onsetForceNPerM) return;
        const double ramp = std::clamp((pullForceNPerM - onsetForceNPerM) / (0.75 * hingeForceNPerM), 0.0, 1.0);
        const double c = core::exact::exp(ramp * logMegathrustCompliance);
        if (out.triCompliance.size() == grid.triangles.size()) {
            out.triCompliance[std::size_t(edge.triA)] = std::min(out.triCompliance[std::size_t(edge.triA)], c);
            out.triCompliance[std::size_t(edge.triB)] = std::min(out.triCompliance[std::size_t(edge.triB)], c);
        }
        if (out.donorStressGuide.size() == std::size_t(n))
            out.donorStressGuide[std::size_t(donor)] = std::max(out.donorStressGuide[std::size_t(donor)], 1.0 - c);
    };
    if (hasUnderthrust) {
        for (const auto& p : ctx.tectonics.underthrust)
            applyMegathrust(p.donor, grid.edges[std::size_t(p.edge)], p.path.signedAttachedKg);
    }
    if (hasDeepPull) {
        for (int i = 0; i < n; ++i) {
            const uint8_t deg = grid.degree[std::size_t(i)];
            for (uint8_t k = 0; k < deg; ++k)
                applyMegathrust(i, grid.edges[std::size_t(grid.cellEdges[std::size_t(i)][k])],
                                ctx.tectonics.slabPullMass[std::size_t(i)][k]);
        }
    }
}

void applyTrenchSuction(const SlabForcingContext& ctx, const SlabForcingView& view,
                        std::span<const uint32_t> pathStart, std::span<const uint8_t> hasOutgoingSlab,
                        double refRollbackFloorSpeed, double terminalSlabSpeed,
                        SlabForcingResult& out, core::Workers* workers) {
    const grid::IcoGrid& grid = ctx.grid;
    const int n = grid.cells;
    const auto& paths = ctx.tectonics.underthrust;
    const auto& mass = ctx.tectonics.slabPullMass;
    const bool hasMass = !mass.empty();
    constexpr double forcePerMass = SlabStressGuideEfficiency * physics::Gravity;
    const auto contactDisconnected = [&](int a, int b) {
        return view.cachedLid[std::size_t(a)] <= 0.0 || view.cachedLid[std::size_t(b)] <= 0.0
            || (!view.openedCells.empty() && (view.openedCells[std::size_t(a)] || view.openedCells[std::size_t(b)]));
    };
    const auto evalSuction = [&](int begin, int end) {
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
                        if (grid.neighbors[std::size_t(donor)][dk] == j) { attKg += mass[std::size_t(donor)][dk]; break; }
                    }
                }
                const uint32_t pBegin = pathStart[std::size_t(donor)], pEnd = pathStart[std::size_t(donor + 1)];
                for (uint32_t pi = pBegin; pi < pEnd; ++pi)
                    if (paths[pi].edge == edgeIdx) attKg += paths[pi].path.signedAttachedKg;
                const double donorCapNPerM = std::min(MaxNetSlabPullNPerM, plateTensileGuideNPerM(view.cachedLid[std::size_t(donor)]));
                const double cappedPullN = std::clamp(attKg * forcePerMass, 0.0, donorCapNPerM * edge.length);
                if (!(cappedPullN > 0.0)) continue;
                const SlabDynamics dyn = slabDynamicsForContact(ctx, view, donor, j, edge);
                const double suctionNPerM = slabTrenchSuctionNPerM(cappedPullN / edge.length, dyn.dipRad, dyn.rollbackPropensity);
                if (!(suctionNPerM > 0.0)) continue;
                const geometry::Vec3 towardDonor = grid.centre[std::size_t(donor)] - centreJ * dot(grid.centre[std::size_t(donor)], centreJ);
                const double span = length(towardDonor);
                if (span > 0.0) {
                    const double suctionN = suctionNPerM * edge.length;
                    suction = suction + towardDonor * (suctionN / span);
                    // Free rollback cannot outrun Stokes terminal slab sinking speed (Goes et al. 2008; Schellart et al. 2007).
                    const double vCap = std::clamp(dyn.rollbackSpeedMPerYr, refRollbackFloorSpeed,
                                                   std::max(refRollbackFloorSpeed, terminalSlabSpeed));
                    suctionDrag += (suctionN * astronomy::JulianYear) / (vCap * grid.area[std::size_t(j)] * petrology::BasalDrag);
                }
            }
            const double sucMag = length(suction);
            if (suctionDrag > 0.0 && sucMag > 0.0) {
                const double overCapNPerM = MaxTrenchSuctionShare * std::min(MaxNetSlabPullNPerM, plateTensileGuideNPerM(view.cachedLid[std::size_t(j)]));
                const double sucCapN = overCapNPerM * (2.0 * std::sqrt(grid.area[std::size_t(j)] / std::numbers::pi));
                if (sucMag > sucCapN) { const double s = sucCapN / sucMag; suction = suction * s; suctionDrag *= s; }
                out.slabPull[std::size_t(j)] = out.slabPull[std::size_t(j)] + suction;
                out.passiveDragScale[std::size_t(j)] += suctionDrag;
            }
        }
    };
    if (workers && n >= 2048) workers->parallelFor(n, evalSuction, 512);
    else evalSuction(0, n);
}

} // namespace derivean::tectonics
