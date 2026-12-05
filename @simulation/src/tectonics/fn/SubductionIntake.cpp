#include "tectonics/fn/SubductionInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

void runSubductionIntakePhase(const SubductionContext& scx, const SubductionIntakeContext& ctx,
                              core::Workers* workers, SubductionScratch& sc) {
    const grid::IcoGrid& grid = *scx.grid;
    const int n = grid.cells;
    const int blockCount = (n + SubductionBlockSize - 1) / SubductionBlockSize;
    auto& slabWater = scx.tectonics.slabWater;
    auto& slabPullMass = scx.tectonics.slabPullMass;
    const auto& paths = scx.tectonics.underthrust;
    sc.donorSubductedBasalt.assign(std::size_t(n), 0.0);

    const auto phase1 = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& out = sc.blockOuts[std::size_t(b)];
            const int first = b * SubductionBlockSize;
            const int last = std::min(first + SubductionBlockSize, n);
            for (int i = first; i < last; ++i) {
                const auto sel = selectDonorEdges(scx, ctx, sc, i, out);
                const SubductionColumn& column = sc.columns[std::size_t(i)];
                const auto& rock = column.sinking;
                const uint8_t deg = grid.degree[std::size_t(i)];
                const double area = grid.area[std::size_t(i)];
                double sinking = 0.0, enteredMass = 0.0, fullBasaltM = 0.0, attachedBasalt = 0.0;
                double basalt = 0.0, basaltSediment = 0.0, felsicSediment = 0.0;
                double scrapedFelsic = 0.0, scrapedBasaltSed = 0.0, residue = 0.0;
                double preFelsicM = 0.0, preSedM = 0.0, preSedMassKgM2 = 0.0;
                SlabWater withdrawn;

                if (sel.closingArea > 0.0) {
                    sinking = -core::approx::expm1(-ctx.dtYears * sel.closingArea / area);
                    const double activeExcess = !ctx.hasCompression ? std::max(0.0, rock.excessKgM2)
                        : std::max(0.0, std::max(sel.entryExcessKgM2, rock.eclogiteExcessKgM2 - sel.scrapedSedExcessKgM2));
                    enteredMass = sinking * area * activeExcess;
                    if (ctx.hasLid) {
                        scx.lid.solidLid[std::size_t(i)] = float(column.lidM - column.sinkingLidM * sinking);
                        out.remainingLid += area * scx.lid.solidLid[std::size_t(i)];
                        out.surfaceArea += area;
                    }
                    preFelsicM = scx.crust.felsic[std::size_t(i)] / area;
                    const auto preSed = compactedSedimentAt(scx.crust, std::size_t(i), area);
                    preSedM = preSed.compactedThicknessM;
                    preSedMassKgM2 = preSed.solidMassKgM2 + preSed.poreWaterMassKgM2;
                    const double initialBasalt = scx.crust.basalt[std::size_t(i)];
                    const double initialBasaltSed = scx.crust.basaltSediment[std::size_t(i)];
                    fullBasaltM = initialBasalt / area;
                    attachedBasalt = initialBasalt * rock.basaltShare;
                    basalt = attachedBasalt * sinking;
                    const double sedimentShare = sinking * rock.sedimentShare;
                    const double totalBasaltSediment = initialBasaltSed * sedimentShare;
                    const double totalFelsicSediment = scx.crust.sediment[std::size_t(i)] * sedimentShare;
                    scrapedBasaltSed = ctx.hasEdgeFlux ? sel.entryScrapedShare * totalBasaltSediment : 0.0;
                    const double scrapedFelsicSediment = ctx.hasEdgeFlux ? sel.entryScrapedShare * totalFelsicSediment : 0.0;
                    basaltSediment = totalBasaltSediment - scrapedBasaltSed;
                    felsicSediment = totalFelsicSediment - scrapedFelsicSediment;
                    scrapedFelsic = ctx.hasEdgeFlux ? scx.crust.felsic[std::size_t(i)] * sinking + scrapedFelsicSediment : 0.0;
                    if (ctx.hasEdgeFlux) scx.crust.felsic[std::size_t(i)] -= scx.crust.felsic[std::size_t(i)] * sinking;
                    if (ctx.hasAltered && sinking > 0.0) {
                        auto& altered = scx.crust.alteredCrust[std::size_t(i)];
                        residue = altered.residue * (sinking * rock.residueShare);
                        altered.residue -= residue;
                        withdrawn = withdrawSlabHydration(altered, area, initialBasalt, attachedBasalt, sinking);
                        out.sinkingWater += withdrawn.shallow + withdrawn.buried;
                    }
                    scx.crust.basalt[std::size_t(i)] -= basalt;
                    scx.crust.basaltSediment[std::size_t(i)] -= totalBasaltSediment;
                    scx.crust.sediment[std::size_t(i)] -= totalFelsicSediment;
                    sc.donorSubductedBasalt[std::size_t(i)] = initialBasalt > 0.0
                        ? std::clamp(basalt / initialBasalt, 0.0, 1.0)
                        : (initialBasaltSed > 0.0 ? std::clamp(basaltSediment / initialBasaltSed, 0.0, 1.0) : 0.0);
                } else {
                    if (ctx.hasLid) {
                        out.remainingLid += area * scx.lid.solidLid[std::size_t(i)];
                        out.surfaceArea += area;
                    }
                    if (!sel.anyStaged && !sc.hasDeepSlab[std::size_t(i)]) continue;
                }

                for (uint8_t k = 0; k < deg; ++k) {
                    double& slab = scx.tectonics.slabBasalt[std::size_t(i)][k];
                    const double share = sel.closingArea > 0.0 ? sel.swept[k] / sel.closingArea : 0.0;
                    if (sel.staged[k]) {
                        const double recycled = slab * ctx.drained;
                        out.recycledBasalt += recycled;
                        if (scrapedFelsic > 0.0 && share > 0.0)
                            out.accreted.emplace_back(grid.neighbors[std::size_t(i)][k], scrapedFelsic * share);
                        if (scrapedBasaltSed > 0.0 && share > 0.0)
                            out.accretedBasaltSed.emplace_back(grid.neighbors[std::size_t(i)][k], scrapedBasaltSed * share);
                        const int edgeIndex = grid.cellEdges[std::size_t(i)][k];
                        const double depth = share > 0.0 ? sinking * area * share / grid.edges[std::size_t(edgeIndex)].length : 0.0;
                        if (depth > 0.0) {
                            const double localMantleK = scx.mantlePotentialKelvin + scx.mantleTemp[std::size_t(i)];
                            const double compVal = ctx.hasCompression ? ctx.compression[std::size_t(edgeIndex)] : 0.0;
                            const double deepPullVal = ctx.hasSlabPull ? slabPullMass[std::size_t(i)][k] : 0.0;
                            const double localSurface = scx.surfaceKelvin + scx.surfaceThermalResponse * scx.mantleTemp[std::size_t(i)];
                            const double lavaSolidM = scx.crust.magmaticCrust.empty() ? 0.0 : (scx.crust.magmaticCrust[std::size_t(i)].lava.volume / area);
                            const double lavaM = lavaSolidM / petrology::MoltenDensityFactor;
                            const double basaltTop = lavaM + preSedM + preFelsicM;
                            const double solidBasaltM = attachedBasalt / area;
                            const double overburdenMass = lavaSolidM * petrology::BasaltDensity + preSedMassKgM2 + preFelsicM * petrology::FelsicDensity;
                            const double topPressure = ocean::surfaceOverburden(scx.surfacePressurePa, scx.ocean, grid.area, scx.elevation, scx.freshwaterCellM3, scx.freshwaterLevel, std::size_t(i)) + physics::Gravity * overburdenMass;
                            const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max(localSurface, localMantleK));
                            const double topShare = column.lidM > 0.0 ? std::clamp(basaltTop / column.lidM, 0.0, 1.0) : 0.0;
                            const double baseShare = column.lidM > 0.0 ? std::clamp((basaltTop + solidBasaltM) / column.lidM, 0.0, 1.0) : 0.0;
                            const double basaltTopK = std::fma(topShare, lidBaseK - localSurface, localSurface);
                            const double basaltBaseK = std::fma(baseShare, lidBaseK - localSurface, localSurface);
                            const double basaltKelvin = 0.5 * (basaltTopK + basaltBaseK);
                            const double basaltSpanK = std::max(0.0, basaltBaseK - basaltTopK);
                            const double upperBasaltM = std::min(fullBasaltM, petrology::CrustHydrationDepthM);
                            const double shallowBasaltShare = solidBasaltM > 0.0 ? std::clamp(upperBasaltM / solidBasaltM, 0.0, 1.0) : -1.0;
                            const double carbonate = (basalt + basaltSediment) * share * ctx.carbonatePerMafic;
                            out.shallowCarbon += carbonate;
                            out.staged.push_back({
                                i, k, edgeIndex, sc.pathSlot[std::size_t(edgeIndex)], depth,
                                localMantleK, recycled, compVal, deepPullVal,
                                sel.candidateDyn[k].dipRad, sel.candidateDyn[k].rollbackPropensity,
                                sel.candidateDyn[k].rollbackSpeedMPerYr,
                                {{basalt * share, basaltSediment * share, felsicSediment * share, residue * share,
                                  withdrawn.shallow * share, withdrawn.buried * share, 0.0, 0.0, carbonate},
                                 topPressure, topPressure + physics::Gravity * petrology::BasaltDensity * solidBasaltM,
                                 basaltKelvin, basaltSpanK, shallowBasaltShare,
                                 sinking * area * share * rock.thermalExcessKgM2, column.sinkingLidM}
                            });
                        } else {
                            const int slot = sc.pathSlot[std::size_t(edgeIndex)];
                            if (recycled > 0.0) slab -= recycled;
                            if (slab > 0.0 && slab <= SlabBasaltFlushM3) {
                                out.recycledBasalt += slab;
                                slab = 0.0;
                            }
                            if (ctx.hasSlabPull) {
                                double& mass = slabPullMass[std::size_t(i)][k];
                                if (mass != 0.0) {
                                    const int other = grid.neighbors[std::size_t(i)][k];
                                    const bool connected = column.lidM > 0.0 && sc.columns[std::size_t(other)].lidM > 0.0
                                        && (ctx.openedCells.empty() || (!ctx.openedCells[std::size_t(i)] && !ctx.openedCells[std::size_t(other)]));
                                    mass = connected ? std::max(0.0, mass * (1.0 - ctx.drained)) : 0.0;
                                    if (mass < SlabPullFlushKg) mass = 0.0;
                                }
                                if (slot >= 0) sc.stalledDeepPull[std::size_t(slot)] = mass;
                            }
                            double released = 0.0;
                            if (ctx.hasSlabWater) {
                                auto& water = slabWater[std::size_t(i)][k];
                                if (water.shallow != 0.0 || water.buried != 0.0) {
                                    const double bShallow = water.shallow * ctx.drained;
                                    const double bBuried = water.buried * ctx.drained;
                                    water.shallow -= bShallow; water.buried -= bBuried;
                                    if (water.shallow + water.buried <= SlabWaterFlushM3) {
                                        out.retainedWater += water.shallow + water.buried;
                                        water = {};
                                    } else {
                                        out.remainingWater += water.shallow + water.buried;
                                    }
                                    const double legacyReturned = ctx.hasCompression
                                        ? 0.0 : (bShallow * ShallowSlabWaterReturn + bBuried * BuriedSlabWaterReturn);
                                    released = legacyReturned;
                                    out.returnedWater += released;
                                    out.retainedWater += (bShallow + bBuried) - legacyReturned;
                                }
                            }
                            if (recycled > SlabBasaltFlushM3 || released > 0.0) {
                                const int side = grid.edges[std::size_t(edgeIndex)].left == i ? 0 : 1;
                                const double evDip = slot >= 0 ? paths[std::size_t(slot)].path.dipRad : petrology::SlabDefaultDipRad;
                                out.arcEvents.push_back({edgeIndex, side, recycled, released, evDip});
                            }
                        }
                    } else {
                        if (share == 0.0 && slab == 0.0
                            && (!ctx.hasSlabPull || slabPullMass[std::size_t(i)][k] == 0.0)
                            && (!ctx.hasSlabWater || (slabWater[std::size_t(i)][k].shallow == 0.0 && slabWater[std::size_t(i)][k].buried == 0.0))) {
                            continue;
                        }
                        const double recycled = slab * ctx.drained;
                        out.recycledBasalt += recycled;
                        if (scrapedFelsic > 0.0 && share > 0.0)
                            out.accreted.emplace_back(grid.neighbors[std::size_t(i)][k], scrapedFelsic * share);
                        if (scrapedBasaltSed > 0.0 && share > 0.0)
                            out.accretedBasaltSed.emplace_back(grid.neighbors[std::size_t(i)][k], scrapedBasaltSed * share);
                        const SlabPathMaterial material{basalt * share, basaltSediment * share, felsicSediment * share,
                                                        residue * share, withdrawn.shallow * share, withdrawn.buried * share};
                        const double deliveredExcessKg = enteredMass * share;
                        out.sunkMaficHost += (basalt + basaltSediment) * share;
                        slab += material.basalt + material.basaltSediment + material.residue - recycled;
                        if (slab > 0.0 && slab <= SlabBasaltFlushM3) { out.recycledBasalt += slab; slab = 0.0; }
                        out.sinkingFelsic += material.felsicSediment;
                        if (ctx.hasSlabPull) {
                            double& mass = slabPullMass[std::size_t(i)][k];
                            const int other = grid.neighbors[std::size_t(i)][k];
                            const bool connected = column.lidM > 0.0 && sc.columns[std::size_t(other)].lidM > 0.0
                                && (ctx.openedCells.empty() || (!ctx.openedCells[std::size_t(i)] && !ctx.openedCells[std::size_t(other)]));
                            mass = connected ? std::max(0.0, mass * (1.0 - ctx.drained) + deliveredExcessKg) : 0.0;
                            if (mass < SlabPullFlushKg) mass = 0.0;
                        } else if (deliveredExcessKg != 0.0 && column.lidM > 0.0) {
                            out.pullInits.push_back({i, k, deliveredExcessKg});
                        }
                        double released = 0.0;
                        if (ctx.hasSlabWater) {
                            auto& water = slabWater[std::size_t(i)][k];
                            const double bShallow = water.shallow * ctx.drained;
                            const double bBuried = water.buried * ctx.drained;
                            water.shallow += material.shallowWater - bShallow;
                            water.buried += material.buriedWater - bBuried;
                            if (water.shallow + water.buried <= SlabWaterFlushM3) {
                                out.retainedWater += water.shallow + water.buried;
                                water = {};
                            } else {
                                out.remainingWater += water.shallow + water.buried;
                            }
                            const double legacyReturned = ctx.hasCompression
                                ? 0.0 : (bShallow * ShallowSlabWaterReturn + bBuried * BuriedSlabWaterReturn);
                            released = legacyReturned;
                            out.returnedWater += released;
                            out.retainedWater += (bShallow + bBuried) - legacyReturned;
                        }
                        if (recycled > SlabBasaltFlushM3 || released > 0.0) {
                            const int32_t edge = grid.cellEdges[std::size_t(i)][k];
                            const int side = grid.edges[std::size_t(edge)].left == i ? 0 : 1;
                            const double evDip = (ctx.hasCompression && column.lidM > 0.0)
                                ? slabDynamicsForEdge(scx, ctx, sc, i, grid.neighbors[std::size_t(i)][k], grid.edges[std::size_t(edge)]).dipRad
                                : petrology::SlabDefaultDipRad;
                            out.arcEvents.push_back({edge, side, recycled, released, evDip});
                        }
                    }
                }
            }
        }
    };
    if (workers && n >= 4096 && blockCount > 1) workers->parallelFor(blockCount, phase1);
    else phase1(0, blockCount);
}

} // namespace derivean::tectonics
