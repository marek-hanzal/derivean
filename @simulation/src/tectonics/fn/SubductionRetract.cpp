#include "tectonics/fn/SubductionInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/type/OceanState.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>

namespace derivean::tectonics {

double retractingSlideM(const grid::IcoEdge& edge, double compression, double deepExcessKg,
                        const SlabPath& path, double dtYears) {
    if (path.pending.empty() || !(dtYears > 0.0)) return 0.0;
    // A buoyant shallow slab rises back up the dipping interface at finite Stokes
    // speed when net buoyancy exceeds trench normal compression plus any connected deep
    // pull (Gurnis et al. 2004; Stern 2002; Lallemand et al. 2008, credits/planet.md).
    const double slope = slabDescent(path.dipRad);
    const double buoyLoad = physics::Gravity * slope * std::max(0.0, -path.signedAttachedKg) / edge.length;
    const double normalPush = std::max(0.0, compression);
    const double opposing = normalPush
        + physics::Gravity * slope * std::max(0.0, deepExcessKg) / edge.length;
    if (buoyLoad <= opposing) return 0.0;
    const double extent = path.pending.front().farM;
    if (!(extent > 0.0)) return 0.0;
    // Cap exhumation at the neutral burial depth where remaining buoyancy balances
    // opposing compression + deep pull so a long step never overshoots.
    const double stopDepth = slabPathBurialM(extent, path.dipRad) * std::max(0.0, opposing / buoyLoad);
    const double available = std::max(0.0, extent - slabPathDistanceM(stopDepth, path.dipRad));
    const double slide = std::min(available, dtYears * astronomy::JulianYear * (buoyLoad - opposing) / (petrology::BasalDrag * extent));
    constexpr double ClearStubM = 500.0;
    return (opposing <= 0.0 && (extent - slide) <= ClearStubM) ? extent : slide;
}

void runSubductionStalledPhase(const SubductionContext& scx, double dtYears, std::size_t initialPaths,
                               bool hasCompression, bool finalizePaths, std::span<const double> compression,
                               core::Workers* workers, SubductionScratch& sc) {
    const grid::IcoGrid& grid = *scx.grid;
    auto& paths = scx.tectonics.underthrust;
    constexpr std::size_t PathBlockSize = 64;
    const int pathBlocks = int((initialPaths + PathBlockSize - 1) / PathBlockSize);
    if (sc.stalledBlocks.size() != std::size_t(pathBlocks)) sc.stalledBlocks.resize(std::size_t(pathBlocks));
    for (auto& sb : sc.stalledBlocks) sb.reset();

    const auto phase2Stalled = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& bOut = sc.stalledBlocks[std::size_t(b)];
            const std::size_t first = std::size_t(b) * PathBlockSize;
            const std::size_t last = std::min(first + PathBlockSize, initialPaths);
            for (std::size_t slot = first; slot < last; ++slot) {
                auto& contact = paths[slot];
                auto& path = contact.path;
                if (path.pending.empty()) {
                    sc.slotDeferredSteps[slot] = 0;
                    sc.slotCachedWater[slot] = -1.0;
                    continue;
                }
                if (!sc.slotFed[slot]) {
                    bool canQuickDefer = false;
                    if (!finalizePaths && !sc.slotDipChanged[slot] && path.signedAttachedKg >= 0.0) {
                        double sumThermal = 0.0;
                        for (const auto& parcel : path.pending)
                            sumThermal += std::max(0.0, parcel.intake.thermalExcessKg);
                        canQuickDefer = (path.signedAttachedKg - sumThermal) >= 0.0;
                    }
                    if (canQuickDefer) {
                        if (sc.slotCachedWater[slot] < 0.0) {
                            double w = 0.0;
                            for (const auto& parcel : path.pending) {
                                const auto& pm = parcel.intake.material;
                                w += pm.shallowWater + pm.buriedWater + pm.shallowFluidWater + pm.buriedFluidWater;
                            }
                            sc.slotCachedWater[slot] = w;
                        }
                        ++sc.slotDeferredSteps[slot];
                        bOut.pathWater += sc.slotCachedWater[slot];
                        continue;
                    }
                    const int i = contact.donor;
                    const double ambientK = scx.mantlePotentialKelvin + scx.mantleTemp[std::size_t(i)];
                    if (sc.slotDeferredSteps[slot] > 0) {
                        advanceSlabPathStalled(path, dtYears * double(sc.slotDeferredSteps[slot]), ambientK);
                        sc.slotDeferredSteps[slot] = 0;
                    }
                    sc.slotCachedWater[slot] = -1.0;
                    double retractM = 0.0;
                    double edgeLen = 0.0;
                    if (hasCompression && path.signedAttachedKg < 0.0) {
                        const auto& edge = grid.edges[std::size_t(contact.edge)];
                        edgeLen = edge.length;
                        const double rawComp = compression[std::size_t(contact.edge)];
                        const double deepExcessKg = sc.stalledDeepPull[slot];
                        double effComp = 0.0;
                        if (rawComp > 0.0) {
                            const int other = edge.left == i ? edge.right : edge.left;
                            const double ownFarM = path.pending.front().farM;
                            const bool thermallySoftened = ownFarM < slabArcPathM(path.dipRad)
                                && path.pending.front().intake.basaltKelvin >= 1073.15;
                            const bool superseded = deepExcessKg <= 0.0
                                && (thermallySoftened
                                    || sc.overridingStrength[std::size_t(i)] > ownFarM
                                    || (!sc.columns[std::size_t(other)].sinking.continental
                                        && sc.shadowStrength[std::size_t(i)] > ownFarM
                                        && sc.overridingStrength[std::size_t(other)] <= ownFarM));
                            if (!superseded) effComp = rawComp;
                        }
                        retractM = retractingSlideM(edge, effComp, deepExcessKg, path, dtYears);
                    }
                    if (retractM > 0.0) {
                        auto ret = retreatSlabPath(path, retractM, edgeLen, dtYears, ambientK);
                        bOut.pathWater += ret.remainingWaterM3;
                        bOut.retracts.push_back({i, ret});
                    } else {
                        const double remWater = advanceSlabPathStalled(path, dtYears, ambientK);
                        // Thermal-equilibration slab breakoff for stalled slabs (Davies & von Blanckenburg 1995;
                        // van Hunen & Allen 2011, credits/planet.md): once a non-feeding stalled slab heats
                        // across its full length past the wet-silicate necking threshold, it detaches
                        // conservatively into the mantle instead of persisting forever as a zombie path.
                        const double breakoffK = std::min(ambientK - 80.0, 1273.15);
                        bool thermallyEquilibrated = finalizePaths && !path.pending.empty() && path.signedAttachedKg >= 0.0;
                        if (thermallyEquilibrated) {
                            for (const auto& parcel : path.pending) {
                                const bool hotEnough = parcel.intake.basaltKelvin >= breakoffK;
                                const bool spanDone = parcel.intake.basaltTemperatureSpanK <= 25.0
                                    || (ambientK - parcel.intake.basaltKelvin) <= 50.0;
                                if (!hotEnough || !spanDone) { thermallyEquilibrated = false; break; }
                            }
                        }
                        if (thermallyEquilibrated) {
                            const auto rock = slabPathInventory(path);
                            bOut.detached.basalt += rock.basalt;
                            bOut.detached.basaltSediment += rock.basaltSediment;
                            bOut.detached.felsicSediment += rock.felsicSediment;
                            bOut.detached.residue += rock.residue;
                            bOut.detached.shallowWater += rock.shallowWater;
                            bOut.detached.buriedWater += rock.buriedWater;
                            bOut.detached.shallowFluidWater += rock.shallowFluidWater;
                            bOut.detached.buriedFluidWater += rock.buriedFluidWater;
                            bOut.detached.carbonateMol += rock.carbonateMol;
                            path.pending.clear();
                            path.signedAttachedKg = 0.0;
                        } else {
                            bOut.pathWater += remWater;
                        }
                    }
                } else {
                    for (const auto& parcel : path.pending) {
                        const auto& pm = parcel.intake.material;
                        bOut.pathWater += pm.shallowWater + pm.buriedWater + pm.shallowFluidWater + pm.buriedFluidWater;
                    }
                }
            }
        }
    };
    if (workers && initialPaths >= 64 && pathBlocks > 1) workers->parallelFor(pathBlocks, phase2Stalled);
    else phase2Stalled(0, pathBlocks);
}

void applyStalledRetractions(const SubductionContext& scx, std::size_t initialPaths, bool hasLid,
                             SubductionScratch& sc, SubductionTotals& totals) {
    const grid::IcoGrid& grid = *scx.grid;
    const int n = grid.cells;
    const auto& paths = scx.tectonics.underthrust;
    for (const auto& sb : sc.stalledBlocks) {
        totals.remainingWater += sb.pathWater;
        totals.recycledBasalt += sb.detached.basalt + sb.detached.basaltSediment + sb.detached.residue;
        totals.sinkingFelsic += sb.detached.felsicSediment;
        totals.retainedWater += sb.detached.shallowWater + sb.detached.buriedWater
                              + sb.detached.shallowFluidWater + sb.detached.buriedFluidWater;
        totals.detachedCarbon += sb.detached.carbonateMol;
        for (const auto& item : sb.retracts) {
            const int i = item.cell;
            const auto& ret = item.ret;
            const auto& rm = ret.material;
            const double retBoundWater = rm.shallowWater + rm.buriedWater;
            const double retFluidWater = rm.shallowFluidWater + rm.buriedFluidWater;
            if (rm != SlabPathMaterial{} || ret.lidVolumeM3 > 0.0) {
                scx.crust.basalt[std::size_t(i)] += rm.basalt;
                scx.crust.basaltSediment[std::size_t(i)] += rm.basaltSediment;
                scx.crust.sediment[std::size_t(i)] += rm.felsicSediment;
                if (rm.residue > 0.0 || retBoundWater > 0.0) {
                    if (scx.crust.alteredCrust.empty()) scx.crust.alteredCrust.resize(std::size_t(n));
                    auto& altered = scx.crust.alteredCrust[std::size_t(i)];
                    altered.residue += rm.residue;
                    altered.shallowWater += rm.shallowWater;
                    altered.buriedWater += rm.buriedWater;
                }
                totals.reattachedWater += retBoundWater;
                if (retFluidWater > 0.0) {
                    totals.returnedWater += retFluidWater;
                    if (!scx.ocean.marineCellM3.empty())
                        ocean::placeSurfaceWater(scx.ocean, scx.freshwaterCellM3, scx.freshwaterVolume, std::size_t(i), retFluidWater);
                }
                totals.reattachedCarbon += rm.carbonateMol;
                if (hasLid && ret.lidVolumeM3 > 0.0) {
                    const double area = grid.area[std::size_t(i)];
                    const double prevLid = scx.lid.solidLid[std::size_t(i)];
                    scx.lid.solidLid[std::size_t(i)] = float(prevLid + ret.lidVolumeM3 / area);
                    totals.remainingLid += (double(scx.lid.solidLid[std::size_t(i)]) - prevLid) * area;
                }
            }
        }
    }
    for (std::size_t slot = initialPaths; slot < paths.size(); ++slot) {
        for (const auto& parcel : paths[slot].path.pending) {
            const auto& pm = parcel.intake.material;
            totals.remainingWater += pm.shallowWater + pm.buriedWater + pm.shallowFluidWater + pm.buriedFluidWater;
        }
    }
}

} // namespace derivean::tectonics
