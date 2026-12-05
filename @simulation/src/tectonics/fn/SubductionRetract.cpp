#include "tectonics/fn/SubductionInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "mantle/constant/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/type/OceanState.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/SlabPathInternal.hpp"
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

bool slabThermallyBrokenOff(const SlabPath& path, double ambientK, double fedSpeedMPerYr) {
    // Thermal-equilibration / low-Peclet slab breakoff (Davies & von Blanckenburg 1995;
    // van Hunen & Allen 2011; Duretz et al. 2011, credits/planet.md): stalled slabs (v = 0) or
    // creeping slabs below the slab-thickness thermal Peclet limit Pe_H = v * H / kappa <= 1
    // (0.45 mm/yr at H = 70 km, 1.58 mm/yr at H = 20 km) detach conservatively once >= 90% of
    // their down-dip extent has heated past breakoffK.
    if (path.pending.empty() || path.signedAttachedKg < 0.0) return false;
    const double totalLen = path.pending.front().farM;
    if (!(totalLen > 0.0)) return false;
    if (fedSpeedMPerYr > 0.0) {
        const double hLidM = std::max(10'000.0, path.pending.front().intake.thermalThicknessM);
        const double vCritMPerYr = (mantle::SilicateThermalDiffusivity * astronomy::JulianYear) / hLidM;
        if (fedSpeedMPerYr > vCritMPerYr) return false;
    }
    const double breakoffK = std::min(ambientK - 80.0, 1273.15);
    double hotLen = 0.0;
    for (const auto& parcel : path.pending) {
        const bool hotEnough = parcel.intake.basaltKelvin >= breakoffK;
        const bool spanDone = parcel.intake.basaltTemperatureSpanK <= 25.0
            || (ambientK - parcel.intake.basaltKelvin) <= 50.0;
        if (hotEnough && spanDone) hotLen += std::max(0.0, parcel.farM - parcel.nearM);
    }
    return hotLen >= 0.90 * totalLen;
}

void runSubductionStalledPhase(const SubductionContext& scx, double dtYears, std::size_t initialPaths,
                               bool hasCompression, bool finalizePaths, std::span<const double> compression,
                               core::Workers* workers, SubductionScratch& sc) {
    const grid::IcoGrid& grid = *scx.grid;
    auto& paths = scx.tectonics.underthrust;
    constexpr std::size_t PathBlockSize = 32;
    const int pathBlocks = int((initialPaths + PathBlockSize - 1) / PathBlockSize);
    if (sc.stalledBlocks.size() != std::size_t(pathBlocks)) sc.stalledBlocks.resize(std::size_t(pathBlocks));
    for (auto& sb : sc.stalledBlocks) sb.reset();

    const bool hasMantleTemp = scx.mantleTemp.size() == std::size_t(grid.cells);
    const auto ambientAt = [&](int cell) {
        return scx.mantlePotentialKelvin + (hasMantleTemp ? double(scx.mantleTemp[std::size_t(cell)]) : 0.0);
    };
    const auto detachPath = [](SlabPath& path, SlabPathMaterial& dst) {
        const auto rock = slabPathInventory(path);
        dst.basalt += rock.basalt; dst.basaltSediment += rock.basaltSediment;
        dst.felsicSediment += rock.felsicSediment; dst.residue += rock.residue;
        dst.shallowWater += rock.shallowWater; dst.buriedWater += rock.buriedWater;
        dst.shallowFluidWater += rock.shallowFluidWater; dst.buriedFluidWater += rock.buriedFluidWater;
        dst.carbonateMol += rock.carbonateMol;
        path.pending.clear(); path.signedAttachedKg = 0.0;
    };

    const auto phase2Stalled = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& bOut = sc.stalledBlocks[std::size_t(b)];
            const std::size_t first = std::size_t(b) * PathBlockSize;
            const std::size_t last = std::min(first + PathBlockSize, initialPaths);
            for (std::size_t slot = first; slot < last; ++slot) {
                auto& contact = paths[slot];
                auto& path = contact.path;
                if (path.pending.empty()) {
                    sc.slotDeferredSteps[slot] = 0; sc.slotCachedWater[slot] = -1.0; continue;
                }
                if (!(sc.slotFedDepth[slot] > 0.0)) {
                    const int i = contact.donor;
                    double effComp = 0.0, edgeLen = 0.0, deepExcessKg = 0.0;
                    const auto evalEffComp = [&]() {
                        const auto& edge = grid.edges[std::size_t(contact.edge)];
                        edgeLen = edge.length;
                        deepExcessKg = sc.stalledDeepPull[slot];
                        const double rawComp = compression[std::size_t(contact.edge)];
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
                    };
                    bool canQuickDefer = false;
                    if (!finalizePaths && !sc.slotDipChanged[slot]) {
                        double sumThermal = 0.0;
                        for (const auto& parcel : path.pending)
                            sumThermal += std::max(0.0, parcel.intake.thermalExcessKg);
                        const double minAttached = path.signedAttachedKg - sumThermal;
                        if (minAttached >= 0.0 || !hasCompression) {
                            canQuickDefer = true;
                        } else {
                            evalEffComp();
                            const double slope = slabDescent(path.dipRad);
                            const double maxBuoy = physics::Gravity * slope * (-minAttached) / edgeLen;
                            const double opposing = std::max(0.0, effComp)
                                + physics::Gravity * slope * std::max(0.0, deepExcessKg) / edgeLen;
                            const auto& front = path.pending.front();
                            const bool maySoften = effComp > 0.0 && deepExcessKg <= 0.0
                                && front.farM < slabArcPathM(path.dipRad)
                                && projectedStalledBasaltKelvin(front.intake, dtYears * double(sc.slotDeferredSteps[slot] + 1), ambientAt(i)) >= 1072.15;
                            canQuickDefer = (maxBuoy <= opposing) && !maySoften;
                        }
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
                    const double ambientK = ambientAt(i);
                    if (sc.slotDeferredSteps[slot] > 0) {
                        advanceSlabPathStalled(path, dtYears * double(sc.slotDeferredSteps[slot]), ambientK);
                        sc.slotDeferredSteps[slot] = 0;
                    }
                    sc.slotCachedWater[slot] = -1.0;
                    double retractM = 0.0;
                    if (hasCompression && path.signedAttachedKg < 0.0) {
                        if (edgeLen == 0.0) evalEffComp();
                        retractM = retractingSlideM(grid.edges[std::size_t(contact.edge)], effComp, deepExcessKg, path, dtYears);
                    }
                    if (retractM > 0.0) {
                        auto ret = retreatSlabPath(path, retractM, edgeLen, dtYears, ambientK);
                        bOut.pathWater += ret.remainingWaterM3;
                        bOut.retracts.push_back({i, ret});
                    } else {
                        const double remWater = advanceSlabPathStalled(path, dtYears, ambientK);
                        if (finalizePaths && slabThermallyBrokenOff(path, ambientK)) detachPath(path, bOut.detached);
                        else bOut.pathWater += remWater;
                    }
                } else {
                    const double fedSpeedMPerYr = (finalizePaths && dtYears > 0.0) ? (sc.slotFedDepth[slot] / dtYears) : 0.0;
                    if (finalizePaths && slabThermallyBrokenOff(path, ambientAt(contact.donor), fedSpeedMPerYr)) {
                        detachPath(path, bOut.detached);
                    } else {
                        for (const auto& parcel : path.pending) {
                            const auto& pm = parcel.intake.material;
                            bOut.pathWater += pm.shallowWater + pm.buriedWater + pm.shallowFluidWater + pm.buriedFluidWater;
                        }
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
