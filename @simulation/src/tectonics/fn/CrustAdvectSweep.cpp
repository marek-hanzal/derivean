#include "tectonics/fn/CrustTransportInternal.hpp"

#include "planet/type/Planet.hpp"
#include "rheology/fn/LidStrength.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <type_traits>

namespace derivean::tectonics {
namespace {

template <bool WithExchange, bool FinalStep>
void gatherImpl(planet::Planet& planet, const grid::IcoGrid& mesh,
                const CrustTransportGeometry& geometry,
                const std::size_t* activeCoreHosts, std::size_t activeCoreCount,
                bool hasLid, bool hasAltered, bool hasMelt, bool hasCraton, bool hasFaultSlip,
                core::Workers* workers, CrustTransportWorkspace& ws) {
    forTransportCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const double invA = geometry.invArea[idx];
            const bool stationary = ws.outflow[idx] == 0.0;
            ColumnCore acc = stationary ? ws.stateCore[idx] : ws.remCore[idx];
            ColumnMelt accMelt{};
            bool anyMelt = false;
            if (hasMelt && ws.cellHasMelt[idx]) {
                accMelt = stationary ? ws.stateMelt[idx] : ws.remMelt[idx];
                anyMelt = true;
            }
            hydrology::RiverExchange ex{};
            if constexpr (WithExchange) {
                const ColumnCore& dState = ws.stateCore[idx];
                const auto& fromEx = planet.hydrology.landformExchange[idx];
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
                    }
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
                        const auto& fromEx = planet.hydrology.landformExchange[donor];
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
                planet.crust.felsic[idx] = felsic;
                planet.crust.basalt[idx] = basalt;
                planet.crust.sediment[idx] = acc.stock[FelsicSediment];
                planet.crust.basaltSediment[idx] = acc.stock[BasaltSediment];
                if (hasLid) planet.lid.solidLid[idx] = float(acc.stock[Lid] * invA);
                if (hasAltered) planet.crust.alteredCrust[idx] = {acc.tracers.shallowWater, acc.tracers.buriedWater, acc.stock[Residue]};
                planet.crust.crustAge[idx] = basalt > 0.0 ? float(acc.tracers.ageMoment / basalt) : 0.0f;
                const double support = hasLid ? acc.stock[Lid] : (felsic + basalt);
                planet.tectonics.damage[idx] = support > 0.0
                    ? float(std::clamp(acc.tracers.damageMoment / support, 0.0, 1.0)) : 0.0f;
                if (hasFaultSlip) {
                    planet.tectonics.faultPlasticSlipM[idx] = support > 0.0
                        ? float(std::clamp(acc.tracers.faultSlipMoment / support, 0.0, 1.0) * rheology::FaultWeakeningSlipM)
                        : 0.0f;
                }
                if (hasCraton) {
                    planet.crust.cratonKeel[idx] = support > 0.0
                        ? float(std::clamp(acc.tracers.cratonMoment / support, 0.0, 1.0)) : 0.0f;
                }
                if (hasMelt) {
                    auto& magma = planet.crust.magmaticCrust[idx];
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
    if constexpr (WithExchange) planet.hydrology.landformExchange.swap(ws.nextExchange);
}

} // namespace

void gatherTransportStep(planet::Planet& planet, const grid::IcoGrid& mesh,
                         const CrustTransportGeometry& geometry,
                         const std::size_t* activeCoreHosts, std::size_t activeCoreCount,
                         bool hasLid, bool hasAltered, bool hasMelt, bool hasCraton, bool hasFaultSlip,
                         bool withExchange, bool finalStep, core::Workers* workers, CrustTransportWorkspace& ws) {
    if (finalStep) {
        if (withExchange) gatherImpl<true, true>(planet, mesh, geometry, activeCoreHosts, activeCoreCount, hasLid, hasAltered, hasMelt, hasCraton, hasFaultSlip, workers, ws);
        else gatherImpl<false, true>(planet, mesh, geometry, activeCoreHosts, activeCoreCount, hasLid, hasAltered, hasMelt, hasCraton, hasFaultSlip, workers, ws);
    } else {
        if (withExchange) gatherImpl<true, false>(planet, mesh, geometry, activeCoreHosts, activeCoreCount, hasLid, hasAltered, hasMelt, hasCraton, hasFaultSlip, workers, ws);
        else gatherImpl<false, false>(planet, mesh, geometry, activeCoreHosts, activeCoreCount, hasLid, hasAltered, hasMelt, hasCraton, hasFaultSlip, workers, ws);
    }
}

} // namespace derivean::tectonics
