#include "tectonics/fn/SubductionInternal.hpp"

#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <array>

namespace derivean::tectonics {

SlabDynamics slabDynamicsForEdge(const SubductionContext& scx, const SubductionIntakeContext& ctx,
                                 const SubductionScratch& sc, int donor, int overriding, const grid::IcoEdge& edge) {
    const grid::IcoGrid& grid = *scx.grid;
    const SubductionColumn& col = sc.columns[std::size_t(donor)];
    if (!(col.lidM > 0.0)) return {};
    const auto mantleVelAt = [&](int cell) -> geometry::Vec3 {
        if (!ctx.hasMantleSamples) return {};
        return mantle::sampleMantleAt(scx.mantle, grid.centre[std::size_t(cell)],
                                      scx.mantleCellSamples[std::size_t(cell)], ctx.mantleCache).velocity;
    };
    const geometry::Vec3 towardOver = edge.normal * (edge.left == donor ? 1.0 : -1.0);
    const geometry::Vec3 trenchMid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
    double overTrenchwardSum = 0.0;
    int overInteriorCount = 0;
    if (ctx.hasVel) {
        const geometry::Vec3 overPos = grid.centre[std::size_t(overriding)];
        const uint8_t deg = grid.degree[std::size_t(overriding)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int nb = grid.neighbors[std::size_t(overriding)][k];
            if (nb == donor || sc.columns[std::size_t(nb)].lidM <= 0.0) continue;
            if (dot(grid.centre[std::size_t(nb)] - overPos, towardOver) <= 0.0) continue;
            const geometry::Vec3 rel = subductionParallelTransport(
                scx.lid.velocity[std::size_t(nb)] - mantleVelAt(nb), grid.centre[std::size_t(nb)], trenchMid);
            overTrenchwardSum += dot(rel, towardOver * -1.0);
            ++overInteriorCount;
        }
        if (overInteriorCount == 0 && sc.columns[std::size_t(overriding)].lidM > 0.0) {
            const geometry::Vec3 rel = subductionParallelTransport(
                scx.lid.velocity[std::size_t(overriding)] - mantleVelAt(overriding), overPos, trenchMid);
            overTrenchwardSum = dot(rel, towardOver * -1.0);
            overInteriorCount = 1;
        }
    }
    const double overTrenchwardMPerYr = overInteriorCount > 0 ? (overTrenchwardSum / double(overInteriorCount)) : 0.0;
    double convMPerYr = 0.0;
    if (ctx.hasVel) {
        const geometry::Vec3 vDonor = subductionParallelTransport(scx.lid.velocity[std::size_t(donor)], grid.centre[std::size_t(donor)], trenchMid);
        const geometry::Vec3 vOver = subductionParallelTransport(scx.lid.velocity[std::size_t(overriding)], grid.centre[std::size_t(overriding)], trenchMid);
        convMPerYr = std::max(0.0, dot(vDonor - vOver, towardOver));
    }
    const double ambientK = scx.mantlePotentialKelvin
        + (ctx.hasMantleTemp ? double(scx.mantleTemp[std::size_t(donor)]) : 0.0);
    const double viscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(ambientK));
    return computeSlabDynamics({col.lidM, col.intactTeM, col.sinking.excessKgM2,
                                overTrenchwardMPerYr, convMPerYr, viscRatio});
}

double forcedSlideM(const grid::IcoEdge& edge, double compression, double donorLid, double intactElasticThicknessM,
                    double damage, double faultPlasticM, double massExcess, double attachedExcess, double wantedM,
                    double dipRad) {
    // Elastic-plastic bending resistance weakened by diffuse damage or inherited localized plastic
    // slip (Li & Gurnis 2024), bounded below by the mature pore-pressured 15 MPa megathrust
    // resistance (Gao & Wang 2014) without applying MinFaultFriction a second time.
    const double rawBendingForce = slabBendingForceNPerM(intactElasticThicknessM, donorLid, dipRad);
    const double faultSoftening = rheology::grainDamageSoftening(damage);
    const double damageFactor = 1.0 - (1.0 - petrology::MinFaultFriction) * faultSoftening;
    const double faultWeakening = std::min(damageFactor, rheology::inheritedFaultStrengthShare(faultPlasticM));
    const double bendingForce = faultWeakening * rawBendingForce;
    const double slope = slabDescent(dipRad);
    const double contactWidthM = std::min(0.5 * std::max(0.0, donorLid), 0.5 * petrology::ArcDecouplingDepthM) / slope;
    const double megathrustForce = rheology::MegathrustShearStressPa * contactWidthM;
    const double hinge = std::max(bendingForce, megathrustForce);
    const double attachedDrive = physics::Gravity * slope * attachedExcess / edge.length;
    const double spare = compression + attachedDrive - hinge;
    if (spare <= 0.0) return 0.0;
    const double addedResistancePerM = physics::Gravity * slope * std::max(0.0, -massExcess);
    return addedResistancePerM > 0.0 ? std::min(wantedM, spare / addedResistancePerM) : wantedM;
}

DonorEdgeSelection selectDonorEdges(const SubductionContext& scx, const SubductionIntakeContext& ctx,
                                    const SubductionScratch& sc, int i, SubductionBlockOut& out) {
    const grid::IcoGrid& grid = *scx.grid;
    const auto& paths = scx.tectonics.underthrust;
    const auto& slabPullMass = scx.tectonics.slabPullMass;
    const SubductionColumn& column = sc.columns[std::size_t(i)];
    const auto& rock = column.sinking;
    const double solid = 1.0 - scx.crust.magmaShare[std::size_t(i)];
    const double cellArea = grid.area[std::size_t(i)];
    const double cellBasaltSed = scx.crust.basaltSediment.empty() ? 0.0 : scx.crust.basaltSediment[std::size_t(i)];
    const double solidSedM = (scx.crust.sediment[std::size_t(i)] + cellBasaltSed) * rock.sedimentShare / cellArea;

    DonorEdgeSelection sel{};
    sel.entryScrapedShare = (ctx.hasEdgeFlux && solidSedM > petrology::TrenchSedimentCapacityM)
        ? (1.0 - petrology::TrenchSedimentCapacityM / solidSedM) : 0.0;
    // Subtract scraped sediment using the exact Athy-compacted excess mass from ColumnLoad.
    sel.scrapedSedExcessKgM2 = sel.entryScrapedShare * rock.sedimentExcessKgM2;
    sel.entryExcessKgM2 = rock.excessKgM2 - sel.scrapedSedExcessKgM2;
    const double entryEclogiteExcessKgM2 = rock.eclogiteExcessKgM2 - sel.scrapedSedExcessKgM2;
    const double buoyancy = (column.lidM > 0.0 && sel.entryExcessKgM2 > 0.0)
        ? std::clamp(solid * sel.entryExcessKgM2 / (petrology::MantleDensity * column.lidM), 0.0, 1.0)
        : 0.0;
    const bool coherentSlab = !rock.continental && rock.excessKgM2 > 0.0;
    const bool deepNegBuoyant = coherentSlab && solid > 0.0 && entryEclogiteExcessKgM2 > 0.0;
    const uint8_t deg = grid.degree[std::size_t(i)];
    if (!(column.lidM > 0.0) || (!ctx.openedCells.empty() && ctx.openedCells[std::size_t(i)])) return sel;

    int bestEdge = -1;
    double bestSlide = 0.0;
    std::array<double, 6> candidateSlide{};
    std::array<bool, 6> candidateStaged{};
    for (uint8_t k = 0; k < deg; ++k) {
        const int edgeIndex = grid.cellEdges[std::size_t(i)][k];
        const int slot = sc.pathSlot.empty() ? -1 : sc.pathSlot[std::size_t(edgeIndex)];
        const double preClosing = ctx.hasEdgeClosing ? ctx.precomputedEdgeClosing[std::size_t(edgeIndex)] : 1.0;
        if (slot < 0 && ctx.hasEdgeClosing && preClosing <= 0.0) continue;
        const int other = grid.neighbors[std::size_t(i)][k];
        if (sc.columns[std::size_t(other)].lidM <= 0.0 || (!ctx.openedCells.empty() && ctx.openedCells[std::size_t(other)])) continue;
        const bool established = (sc.establishedMask[std::size_t(i)] & uint8_t(1u << k)) != 0;
        bool canOpenNewSlot = false;
        if (slot >= 0) {
            if (paths[std::size_t(slot)].donor != i) continue;
            sel.staged[k] = true;
            sel.anyStaged = true;
            if (ctx.hasEdgeClosing && preClosing <= 0.0) continue;
            if (rock.continental) continue;
            const auto& existing = paths[std::size_t(slot)].path;
            const double ownFarM = existing.pending.empty() ? 0.0 : existing.pending.front().farM;
            const bool ownPulling = existing.signedAttachedKg > 0.0
                && existing.signedAttachedKg > column.activePullKgPerM * grid.edges[std::size_t(edgeIndex)].length;
            if (!established && !ownPulling
                && (sc.overridingStrength[std::size_t(i)] > ownFarM
                    || (!sc.columns[std::size_t(other)].sinking.continental
                        && sc.shadowStrength[std::size_t(i)] > ownFarM
                        && sc.overridingStrength[std::size_t(other)] <= ownFarM))) {
                continue;
            }
        } else {
            if (ctx.hasCompression && rock.continental) continue;
            if (!established) {
                if (rock.continental || sc.overridingCell[std::size_t(i)]) continue;
                if (!sc.columns[std::size_t(other)].sinking.continental) {
                    if (rock.wholeColumnExcessKgM2 <= sc.columns[std::size_t(other)].sinking.wholeColumnExcessKgM2) continue;
                    if (sc.shadowed[std::size_t(i)] && !sc.overridingCell[std::size_t(other)]) continue;
                }
            }
            bool otherEst = false;
            for (uint8_t ok = 0; ok < grid.degree[std::size_t(other)]; ++ok) {
                if (grid.cellEdges[std::size_t(other)][ok] == edgeIndex) {
                    otherEst = (sc.establishedMask[std::size_t(other)] & uint8_t(1u << ok)) != 0;
                    break;
                }
            }
            const bool otherCont = sc.columns[std::size_t(other)].sinking.continental;
            const double otherEx = sc.columns[std::size_t(other)].sinking.wholeColumnExcessKgM2;
            canOpenNewSlot = (established != otherEst) ? established
                : (rock.continental != otherCont) ? !rock.continental
                : (rock.wholeColumnExcessKgM2 != otherEx) ? (rock.wholeColumnExcessKgM2 > otherEx)
                : (i < other);
            if (ctx.hasCompression && !canOpenNewSlot) continue;
        }
        const auto& edge = grid.edges[std::size_t(edgeIndex)];
        const double closing = ctx.hasEdgeClosing
            ? preClosing
            : dot(scx.lid.velocity[std::size_t(edge.left)] - scx.lid.velocity[std::size_t(edge.right)], edge.normal);
        if (closing <= 0.0) continue;
        // Lallemand et al. (2005); Heuret & Lallemand (2005); Gurnis et al. (2004): new trenches
        // nucleate at obliquity < ~63 deg (closing > 0.5*|v_tan|), while already-staged oblique
        // margins remain active up to ~79 deg (closing > 0.2*|v_tan|, e.g. western Aleutians) and
        // stop feeding once rotated into near-pure strike-slip transforms (15 deg hysteresis).
        if (!established && ctx.hasVel && (ctx.hasCompression || !sel.staged[k])) {
            const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
            const geometry::Vec3 vL = subductionParallelTransport(scx.lid.velocity[std::size_t(edge.left)], grid.centre[std::size_t(edge.left)], mid);
            const geometry::Vec3 vR = subductionParallelTransport(scx.lid.velocity[std::size_t(edge.right)], grid.centre[std::size_t(edge.right)], mid);
            const geometry::Vec3 dv = vL - vR;
            const double vn = dot(dv, edge.normal);
            const double vTanSq = std::max(0.0, dot(dv, dv) - vn * vn);
            const double minRatioSq = sel.staged[k] ? 0.04 : 0.25;
            if (!(closing * closing > minRatioSq * vTanSq)) continue;
        }
        const bool hasLocalized = !ctx.localizedClosing.empty();
        const double localClosing = hasLocalized ? ctx.localizedClosing[std::size_t(edgeIndex)] : closing;
        const bool localizedFault = !hasLocalized || localClosing > 0.0;
        const double deepPull = ctx.hasSlabPull ? slabPullMass[std::size_t(i)][k] : 0.0;
        if (!ctx.hasCompression && !sel.staged[k] && established && buoyancy > 0.0) {
            sel.swept[k] = closing * edge.length * buoyancy;
        } else if (ctx.hasCompression && (sel.staged[k] || (column.sinkingLidM > 0.0 && (deepNegBuoyant || sel.entryExcessKgM2 > sc.columns[std::size_t(other)].sinking.excessKgM2)))) {
            const double damage = std::max(scx.tectonics.damage[std::size_t(i)], scx.tectonics.damage[std::size_t(other)]);
            const double faultSlip = ctx.hasFaultSlip
                ? std::max(double(scx.tectonics.faultPlasticSlipM[std::size_t(i)]),
                           double(scx.tectonics.faultPlasticSlipM[std::size_t(other)])) : 0.0;
            const double attached = deepPull + (slot >= 0 ? paths[std::size_t(slot)].path.signedAttachedKg : 0.0);
            double slide = 0.0;
            if ((sel.staged[k] || canOpenNewSlot) &&
                (sel.staged[k] || established || (localizedFault && (coherentSlab || rock.wholeColumnExcessKgM2 > sc.columns[std::size_t(other)].sinking.wholeColumnExcessKgM2)))) {
                const SlabDynamics dyn = slabDynamicsForEdge(scx, ctx, sc, i, other, edge);
                sel.candidateDyn[k] = dyn;
                slide = forcedSlideM(edge, ctx.compression[std::size_t(edgeIndex)], column.lidM, column.intactTeM,
                                     damage, faultSlip, sel.entryExcessKgM2, attached,
                                     closing * ctx.dtYears * solid, dyn.dipRad);
                candidateSlide[k] = slide;
                candidateStaged[k] = sel.staged[k] || (canOpenNewSlot && slide > 0.0);
            }
            if (slide > bestSlide) {
                bestSlide = slide;
                bestEdge = k;
            }
        }
    }
    for (uint8_t k = 0; k < deg; ++k) {
        if (candidateSlide[k] > 0.0 && (int(k) == bestEdge || sel.staged[k])) {
            const int edgeIndex = grid.cellEdges[std::size_t(i)][k];
            sel.swept[k] = candidateSlide[k] * grid.edges[std::size_t(edgeIndex)].length / ctx.dtYears;
            sel.staged[k] = candidateStaged[k];
            if (sel.staged[k]) sel.anyStaged = true;
        }
        if (sel.swept[k] > 0.0 && ctx.hasEdgeFlux)
            out.fluxDeducts.push_back({grid.cellEdges[std::size_t(i)][k], sel.swept[k]});
        sel.closingArea += sel.swept[k];
    }
    return sel;
}

} // namespace derivean::tectonics
