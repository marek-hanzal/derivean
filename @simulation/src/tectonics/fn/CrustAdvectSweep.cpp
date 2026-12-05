#include "tectonics/fn/CrustTransportInternal.hpp"

#include "grid/type/IcoGrid.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <type_traits>

namespace derivean::tectonics {
namespace {

template <bool WithExchange, bool FinalStep>
void gatherImpl(const CrustTransportContext& ctx, const grid::IcoGrid& mesh,
                const CrustTransportGeometry& geometry,
                const std::size_t* activeCoreHosts, std::size_t activeCoreCount,
                const TransportFeatures& feat, core::Workers* workers, CrustTransportWorkspace& ws) {
    const bool hasLid = feat.hasLid, hasAltered = feat.hasAltered, hasMelt = feat.hasMelt;
    const bool hasCraton = feat.hasCraton, hasFaultSlip = feat.hasFaultSlip, hasFabric = feat.hasFabric;
    forTransportCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const double invA = geometry.invArea[idx];
            const bool stationary = ws.outflow[idx] == 0.0;
            ColumnCore acc = stationary ? ws.stateCore[idx] : ws.remCore[idx];
            std::array<double, 4> accFelsicGrain{}, accBasaltGrain{};
            if (feat.hasFelsicGrainShares)
                accFelsicGrain = stationary ? ws.stateFelsicGrainVol[idx] : ws.remFelsicGrainVol[idx];
            if (feat.hasBasaltGrainShares)
                accBasaltGrain = stationary ? ws.stateBasaltGrainVol[idx] : ws.remBasaltGrainVol[idx];
            double accUnderplate = feat.hasUnderplate
                ? (stationary ? ws.stateUnderplateMoment[idx] : ws.remUnderplateMoment[idx]) : 0.0;
            ColumnMelt accMelt{};
            bool anyMelt = false;
            if (hasMelt && ws.cellHasMelt[idx]) {
                accMelt = stationary ? ws.stateMelt[idx] : ws.remMelt[idx];
                anyMelt = true;
            }
            SurfaceExchange ex{};
            if constexpr (WithExchange) {
                const ColumnCore& dState = ws.stateCore[idx];
                const auto& fromEx = ctx.landformExchange[idx];
                constexpr std::array<std::size_t, 4> exHosts{Felsic, Basalt, FelsicSediment, BasaltSediment};
                for (std::size_t layer = 0; layer < 4; ++layer) {
                    const std::size_t h = exHosts[layer];
                    const double p = acc.stock[h];
                    if (p <= 0.0) continue;
                    const double frac = p / dState.stock[h];
                    ex.removedM3[layer] += fromEx.removedM3[layer] * frac;
                    if (layer >= 2) ex.depositedM3[layer - 2] += fromEx.depositedM3[layer - 2] * frac;
                }
            }

            const uint8_t deg = mesh.degree[idx];
            const auto& cEdges = mesh.cellEdges[idx];
            for (int k = 0; k < deg; ++k) {
                const std::size_t e = std::size_t(cEdges[k]);
                const Sweep& sw = ws.sweeps[e];
                if (sw.area > 0.0 && sw.donor != i) {
                    const ColumnCore& se = ws.shippedCore[e];
                    for (std::size_t hi = 0; hi < activeCoreCount; ++hi) {
                        const std::size_t h = activeCoreHosts[hi];
                        acc.stock[h] += se.stock[h];
                    }
                    acc.tracers.ageMoment += se.tracers.ageMoment;
                    acc.tracers.damageMoment += se.tracers.damageMoment;
                    if (hasFaultSlip) acc.tracers.faultSlipMoment += se.tracers.faultSlipMoment;
                    if (hasCraton) acc.tracers.cratonMoment += se.tracers.cratonMoment;
                    if (hasAltered) {
                        acc.tracers.shallowWater += se.tracers.shallowWater;
                        acc.tracers.buriedWater += se.tracers.buriedWater;
                        acc.tracers.sedimentPoreWater += se.tracers.sedimentPoreWater;
                        acc.tracers.granulite += se.tracers.granulite;
                    }
                    if (feat.hasReactiveCa) acc.tracers.reactiveSeafloorCa += se.tracers.reactiveSeafloorCa;
                    if (feat.hasFelsicGrainShares) {
                        const auto& sg = ws.shippedFelsicGrainVol[e];
                        for (std::size_t c = 0; c < 4; ++c) accFelsicGrain[c] += sg[c];
                    }
                    if (feat.hasBasaltGrainShares) {
                        const auto& sg = ws.shippedBasaltGrainVol[e];
                        for (std::size_t c = 0; c < 4; ++c) accBasaltGrain[c] += sg[c];
                    }
                    if (feat.hasUnderplate) accUnderplate += ws.shippedUnderplateMoment[e];
                    if (hasMelt && ws.edgeHasMelt[e]) {
                        const ColumnMelt& sm = ws.shippedMelt[e];
                        for (std::size_t m = 0; m < 3; ++m) {
                            accMelt.volume[m] += sm.volume[m];
                            accMelt.enthalpy[m] += sm.enthalpy[m];
                            accMelt.water[m] += sm.water[m];
                            accMelt.carbonMol[m] += sm.carbonMol[m];
                        }
                        anyMelt = true;
                    }
                    if constexpr (WithExchange) {
                        const std::size_t donor = std::size_t(sw.donor);
                        const ColumnCore& dState = ws.stateCore[donor];
                        const auto& fromEx = ctx.landformExchange[donor];
                        constexpr std::array<std::size_t, 4> exHosts{Felsic, Basalt, FelsicSediment, BasaltSediment};
                        for (std::size_t layer = 0; layer < 4; ++layer) {
                            const std::size_t h = exHosts[layer];
                            const double p = se.stock[h];
                            if (p <= 0.0) continue;
                            const double frac = p / dState.stock[h];
                            ex.removedM3[layer] += fromEx.removedM3[layer] * frac;
                            if (layer >= 2) ex.depositedM3[layer - 2] += fromEx.depositedM3[layer - 2] * frac;
                        }
                    }
                }
            }

            if constexpr (FinalStep) {
                const double felsic = acc.stock[Felsic];
                const double basalt = acc.stock[Basalt];
                ctx.crust.felsic[idx] = felsic;
                ctx.crust.basalt[idx] = basalt;
                ctx.crust.sediment[idx] = acc.stock[FelsicSediment];
                ctx.crust.basaltSediment[idx] = acc.stock[BasaltSediment];
                const auto writeGrain = [](std::array<float, 4>& dst, const std::array<double, 4>& vol, double stock) {
                    const double gSum = vol[0] + vol[1] + vol[2] + vol[3];
                    if (gSum > 0.0 && stock > 0.0) {
                        const double invG = 1.0 / gSum;
                        dst = {float(vol[0] * invG), float(vol[1] * invG), float(vol[2] * invG), float(vol[3] * invG)};
                    } else {
                        dst = {};
                    }
                };
                if (feat.hasFelsicGrainShares)
                    writeGrain(ctx.crust.surfaceGrainShares[idx], accFelsicGrain, acc.stock[FelsicSediment]);
                if (feat.hasBasaltGrainShares)
                    writeGrain(ctx.crust.basaltSurfaceGrainShares[idx], accBasaltGrain, acc.stock[BasaltSediment]);
                if (feat.hasReactiveCa) (*ctx.reactiveSeafloorCaCellMol)[idx] = acc.tracers.reactiveSeafloorCa;
                if (hasLid) ctx.lid.solidLid[idx] = float(acc.stock[Lid] * invA);
                if (hasAltered) ctx.crust.alteredCrust[idx] = {acc.tracers.shallowWater, acc.tracers.buriedWater, acc.stock[Residue], acc.tracers.sedimentPoreWater, acc.tracers.granulite};
                ctx.crust.crustAge[idx] = basalt > 0.0 ? float(acc.tracers.ageMoment / basalt) : 0.0f;
                if (feat.hasUnderplate) ctx.crust.underplateAnomalyK[idx] = basalt > 0.0 ? float(accUnderplate / basalt) : 0.0f;
                const double support = hasLid ? acc.stock[Lid] : (felsic + basalt);
                ctx.tectonics.damage[idx] = support > 0.0
                    ? float(std::clamp(acc.tracers.damageMoment / support, 0.0, 1.0)) : 0.0f;
                if (hasFaultSlip) {
                    ctx.tectonics.faultPlasticSlipM[idx] = support > 0.0
                        ? float(std::clamp(acc.tracers.faultSlipMoment / support, 0.0, 1.0) * rheology::FaultWeakeningSlipM)
                        : 0.0f;
                }
                if (hasCraton) {
                    ctx.crust.cratonKeel[idx] = support > 0.0
                        ? float(std::clamp(acc.tracers.cratonMoment / support, 0.0, 1.0)) : 0.0f;
                }
                if (hasFabric)
                    gatherFabricColumn(mesh, i, stationary, support, true, ws, &ctx.tectonics.fabric.cells[idx]);
                if (hasMelt) {
                    auto& magma = ctx.crust.magmaticCrust[idx];
                    if (anyMelt) {
                        magma.intrusion = {accMelt.volume[0], accMelt.enthalpy[0], accMelt.water[0], accMelt.carbonMol[0]};
                        magma.lava = {accMelt.volume[1], accMelt.enthalpy[1], accMelt.water[1], accMelt.carbonMol[1]};
                        magma.felsic = {accMelt.volume[2], accMelt.enthalpy[2], accMelt.water[2], accMelt.carbonMol[2]};
                    } else {
                        magma = {};
                    }
                }
            } else {
                CellStencil nextSt{};
                for (std::size_t hi = 0; hi < activeCoreCount; ++hi) {
                    const std::size_t h = activeCoreHosts[hi];
                    nextSt.v[h] = acc.stock[h] * invA;
                }
                const double nextSup = hasLid ? acc.stock[Lid] : (acc.stock[Felsic] + acc.stock[Basalt]);
                nextSt.v[6] = nextSup > 0.0 ? std::clamp(acc.tracers.damageMoment / nextSup, 0.0, 1.0) : 0.0;
                nextSt.v[7] = (hasCraton && nextSup > 0.0)
                    ? std::clamp(acc.tracers.cratonMoment / nextSup, 0.0, 1.0) : 0.0;
                ws.nextStateCore[idx] = acc;
                ws.nextStencil[idx] = nextSt;
                if (hasFaultSlip) {
                    ws.nextFaultVal[idx] = nextSup > 0.0
                        ? std::clamp(acc.tracers.faultSlipMoment / nextSup, 0.0, 1.0) : 0.0;
                }
                if (hasFabric) gatherFabricColumn(mesh, i, stationary, nextSup, false, ws, nullptr);
                if (feat.hasFelsicGrainShares) ws.nextStateFelsicGrainVol[idx] = accFelsicGrain;
                if (feat.hasBasaltGrainShares) ws.nextStateBasaltGrainVol[idx] = accBasaltGrain;
                if (feat.hasUnderplate) ws.nextStateUnderplateMoment[idx] = accUnderplate;
                if (hasMelt) {
                    const bool meltAlive = anyMelt && (
                        accMelt.volume[0] > 0.0 || accMelt.volume[1] > 0.0 || accMelt.volume[2] > 0.0 ||
                        accMelt.enthalpy[0] != 0.0 || accMelt.enthalpy[1] != 0.0 || accMelt.enthalpy[2] != 0.0 ||
                        accMelt.water[0] > 0.0 || accMelt.water[1] > 0.0 || accMelt.water[2] > 0.0 ||
                        accMelt.carbonMol[0] > 0.0 || accMelt.carbonMol[1] > 0.0 || accMelt.carbonMol[2] > 0.0);
                    ws.nextCellHasMelt[idx] = meltAlive ? 1 : 0;
                    if (meltAlive) {
                        ws.nextStateMelt[idx] = accMelt;
                        ws.nextMeltDens[idx] = {accMelt.volume[0] * invA, accMelt.volume[1] * invA,
                                                accMelt.volume[2] * invA};
                    } else {
                        ws.nextMeltDens[idx] = {0.0, 0.0, 0.0};
                    }
                }
            }
            if constexpr (WithExchange) ws.nextExchange[idx] = ex;
        }
    });
    if constexpr (WithExchange)
        std::copy(ws.nextExchange.begin(), ws.nextExchange.end(), ctx.landformExchange.begin());
}

} // namespace

void gatherTransportStep(const CrustTransportContext& ctx, const grid::IcoGrid& mesh,
                         const CrustTransportGeometry& geometry,
                         const std::size_t* activeCoreHosts, std::size_t activeCoreCount,
                         const TransportFeatures& feat, bool withExchange, bool finalStep,
                         core::Workers* workers, CrustTransportWorkspace& ws) {
    if (finalStep) {
        if (withExchange) gatherImpl<true, true>(ctx, mesh, geometry, activeCoreHosts, activeCoreCount, feat, workers, ws);
        else gatherImpl<false, true>(ctx, mesh, geometry, activeCoreHosts, activeCoreCount, feat, workers, ws);
    } else {
        if (withExchange) gatherImpl<true, false>(ctx, mesh, geometry, activeCoreHosts, activeCoreCount, feat, workers, ws);
        else gatherImpl<false, false>(ctx, mesh, geometry, activeCoreHosts, activeCoreCount, feat, workers, ws);
    }
}

} // namespace derivean::tectonics
