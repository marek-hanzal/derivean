#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/CrustTransportInternal.hpp"

#include "planet/type/Planet.hpp"
#include "profile/fn/StepProfile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <ranges>

namespace derivean::tectonics {
namespace {

CrustTransportWorkspace& transportWorkspace() {
    static thread_local CrustTransportWorkspace ws;
    return ws;
}

} // namespace

void moveCrust(planet::Planet& planet, std::span<const double> flux, double dtYears, core::Workers* workers,
               bool writeDivergence) {
    const grid::IcoGrid& mesh = *planet.grid;
    const std::size_t count = std::size_t(mesh.cells);
    const bool hasLid = !planet.lid.solidLid.empty();
    const bool hasExchange = std::ranges::any_of(planet.hydrology.landformExchange, [](const hydrology::RiverExchange& exchange) {
        return exchange.removedM3 != std::array<double, 4>{} || exchange.depositedM3 != std::array<double, 2>{};
    });

    if (!planet.crustTransport || planet.crustTransport->grid != planet.grid)
        planet.crustTransport = makeCrustTransportGeometry(planet.grid, workers);
    const auto& geometry = *planet.crustTransport;

    auto& ws = transportWorkspace();
    ws.outflow.resize(count);
    constexpr int OutflowBlock = 512;
    const int blocks = (mesh.cells + OutflowBlock - 1) / OutflowBlock;
    ws.blockFastest.assign(std::size_t(blocks), 0.0);
    const auto computeOutflow = [&](int bBegin, int bEnd) {
        const uint8_t* __restrict leftMaskPtr = geometry.leftMask.data();
        const double* __restrict invAPtr = geometry.invArea.data();
        const double* __restrict fluxPtr = flux.data();
        for (int b = bBegin; b < bEnd; ++b) {
            const int first = b * OutflowBlock;
            const int last = std::min(first + OutflowBlock, mesh.cells);
            double localFast = 0.0;
            for (int i = first; i < last; ++i) {
                double net = 0.0, out = 0.0;
                const uint8_t deg = mesh.degree[std::size_t(i)];
                const auto& cEdges = mesh.cellEdges[std::size_t(i)];
                const uint8_t lMask = leftMaskPtr[i];
                for (int k = 0; k < deg; ++k) {
                    const double f = fluxPtr[cEdges[k]];
                    const double outward = (lMask & (1u << k)) ? f : -f;
                    net += outward;
                    if (outward > 0.0) out += outward;
                }
                const double invA = invAPtr[i];
                const double outFrac = out * invA;
                ws.outflow[std::size_t(i)] = outFrac;
                if (writeDivergence) planet.lid.divergence[std::size_t(i)] = float(net * invA);
                if (outFrac > localFast) localFast = outFrac;
            }
            ws.blockFastest[std::size_t(b)] = localFast;
        }
    };
    if (workers && mesh.cells >= 2048 && blocks > 1) workers->parallelFor(blocks, computeOutflow);
    else computeOutflow(0, blocks);
    const double fastest = ws.blockFastest.empty() ? 0.0
        : *std::max_element(ws.blockFastest.begin(), ws.blockFastest.end());

    if (fastest == 0.0 || dtYears == 0.0) {
        const bool hasFault = planet.tectonics.faultPlasticSlipM.size() == count;
        for (std::size_t i = 0; i < count; ++i) {
            planet.crust.crustAge[i] = planet.crust.basalt[i] > 0.0 ? float(planet.crust.crustAge[i] + dtYears) : 0.0f;
            const bool hasSupport = hasLid ? planet.lid.solidLid[i] > 0.0f : planet.crust.felsic[i] + planet.crust.basalt[i] > 0.0;
            if (!hasSupport) {
                planet.tectonics.damage[i] = 0.0f;
                if (hasFault) planet.tectonics.faultPlasticSlipM[i] = 0.0f;
            }
        }
        if (hasExchange) forTransportCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const std::array<double, 4> local{planet.crust.felsic[std::size_t(i)], planet.crust.basalt[std::size_t(i)],
                                                  planet.crust.sediment.empty() ? 0.0 : planet.crust.sediment[std::size_t(i)],
                                                  planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[std::size_t(i)]};
                hydrology::RiverExchange attached{};
                const auto& from = planet.hydrology.landformExchange[std::size_t(i)];
                for (std::size_t layer = 0; layer < 4; ++layer) {
                    if (local[layer] <= 0.0) continue;
                    attached.removedM3[layer] += from.removedM3[layer];
                    if (layer >= 2) attached.depositedM3[layer - 2] += from.depositedM3[layer - 2];
                }
                planet.hydrology.landformExchange[std::size_t(i)] = attached;
            }
        });
        return;
    }

    const bool hasAltered = !planet.crust.alteredCrust.empty();
    const bool hasMelt = !planet.crust.magmaticCrust.empty();
    const bool hasCraton = !planet.crust.cratonKeel.empty();
    const bool hasFaultSlip = planet.tectonics.faultPlasticSlipM.size() == count;
    std::array<std::size_t, CoreHostCount> activeCoreHosts{};
    std::size_t activeCoreCount = 0;
    activeCoreHosts[activeCoreCount++] = Felsic;
    activeCoreHosts[activeCoreCount++] = Basalt;
    activeCoreHosts[activeCoreCount++] = FelsicSediment;
    activeCoreHosts[activeCoreCount++] = BasaltSediment;
    if (hasAltered) activeCoreHosts[activeCoreCount++] = Residue;
    if (hasLid) activeCoreHosts[activeCoreCount++] = Lid;

    constexpr int MaxTransportSubsteps = 64;
    const double neededSteps = std::isfinite(fastest) ? std::ceil(dtYears * fastest / MaxTransportOutflow) : double(MaxTransportSubsteps);
    const int steps = int(std::clamp(neededSteps, 1.0, double(MaxTransportSubsteps)));
    const bool limitOutflow = !std::isfinite(fastest) || (dtYears * fastest > double(steps) * MaxTransportOutflow);
    profile::StepProfile* prof = profile::activeProfile();
    if (prof) prof->crustSubsteps.fetch_add(uint64_t(steps), std::memory_order_relaxed);
    const double step = dtYears / steps;
    {
        profile::ScopedTimer packTimer(prof ? &prof->ctPackUs : nullptr);
        packAndBuildTransportSweeps(planet, mesh, geometry, flux, dtYears, step, steps, limitOutflow,
                                    hasLid, hasAltered, hasMelt, hasCraton, hasFaultSlip, workers, ws);
    }
    if (hasExchange) ws.nextExchange.resize(count);

    for (int s = 0; s < steps; ++s) {
        {
            profile::ScopedTimer shipTimer(prof ? &prof->ctShipUs : nullptr);
            forTransportCells(mesh, workers, [&](int begin, int end) {
                for (int i = begin; i < end; ++i)
                    shipColumn(mesh, geometry, i, ws, activeCoreHosts.data(), activeCoreCount,
                               hasLid, hasAltered, hasMelt, hasCraton, hasFaultSlip);
            });
        }
        const bool isFinal = (s + 1 == steps);
        {
            profile::ScopedTimer gatherTimer(prof ? &prof->ctGatherUs : nullptr);
            gatherTransportStep(planet, mesh, geometry, activeCoreHosts.data(), activeCoreCount,
                                hasLid, hasAltered, hasMelt, hasCraton, hasFaultSlip,
                                hasExchange, isFinal, workers, ws);
            if (!isFinal) {
                ws.stateCore.swap(ws.nextStateCore);
                ws.stencil.swap(ws.nextStencil);
                if (hasFaultSlip) ws.faultVal.swap(ws.nextFaultVal);
                if (hasMelt) {
                    ws.stateMelt.swap(ws.nextStateMelt);
                    ws.cellHasMelt.swap(ws.nextCellHasMelt);
                    ws.meltDens.swap(ws.nextMeltDens);
                }
            }
        }
    }
}

} // namespace derivean::tectonics
