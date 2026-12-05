#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/CrustTransportInternal.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"

#include "grid/type/IcoGrid.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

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

bool moveCrust(const CrustTransportContext& ctx, std::span<const double> flux, double dtYears, core::Workers* workers,
               bool writeDivergence, bool advectFaultsFlag) {
    const grid::IcoGrid& mesh = *ctx.grid;
    const std::size_t count = std::size_t(mesh.cells);
    const bool hasLid = !ctx.lid.solidLid.empty();
    const bool hasExchange = std::ranges::any_of(ctx.landformExchange, [](const SurfaceExchange& exchange) {
        return exchange.removedM3 != std::array<double, 4>{} || exchange.depositedM3 != std::array<double, 2>{};
    });

    if (!ctx.crustTransport || ctx.crustTransport->grid != ctx.grid)
        ctx.crustTransport = makeCrustTransportGeometry(ctx.grid, workers);
    const auto& geometry = *ctx.crustTransport;

    auto& ws = transportWorkspace();
    ws.outflow.resize(count);
    ws.cellFabricActive.resize(count);
    constexpr int OutflowBlock = 256;
    const int blocks = (mesh.cells + OutflowBlock - 1) / OutflowBlock;
    ws.blockFastest.assign(std::size_t(blocks), 0.0);
    const auto computeOutflow = [&](int bBegin, int bEnd) {
        const uint8_t* __restrict leftMaskPtr = geometry.leftMask.data();
        const double* __restrict invAPtr = geometry.invArea.data();
        const double* __restrict fluxPtr = flux.data();
        uint8_t* __restrict activePtr = ws.cellFabricActive.data();
        for (int b = bBegin; b < bEnd; ++b) {
            const int first = b * OutflowBlock;
            const int last = std::min(first + OutflowBlock, mesh.cells);
            double localFast = 0.0;
            for (int i = first; i < last; ++i) {
                double net = 0.0, out = 0.0;
                bool hasIn = false;
                const uint8_t deg = mesh.degree[std::size_t(i)];
                const auto& cEdges = mesh.cellEdges[std::size_t(i)];
                const uint8_t lMask = leftMaskPtr[i];
                for (int k = 0; k < deg; ++k) {
                    const double f = fluxPtr[cEdges[k]];
                    const double outward = (lMask & (1u << k)) ? f : -f;
                    net += outward;
                    if (outward > 0.0) out += outward;
                    else if (outward < 0.0 && std::isfinite(f)) hasIn = true;
                }
                const double invA = invAPtr[i];
                const double outFrac = out * invA;
                ws.outflow[std::size_t(i)] = outFrac;
                activePtr[i] = (out > 0.0 || hasIn) ? 1 : 0;
                if (writeDivergence) ctx.lid.divergence[std::size_t(i)] = float(net * invA);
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
        const bool hasFault = ctx.tectonics.faultPlasticSlipM.size() == count;
        const bool hasFabric = ctx.tectonics.fabric.cells.size() == count;
        const bool hasUnderplate = ctx.crust.underplateAnomalyK.size() == count;
        for (std::size_t i = 0; i < count; ++i) {
            ctx.crust.crustAge[i] = ctx.crust.basalt[i] > 0.0 ? float(ctx.crust.crustAge[i] + dtYears) : 0.0f;
            if (hasUnderplate && !(ctx.crust.basalt[i] > 0.0)) ctx.crust.underplateAnomalyK[i] = 0.0f;
            const bool hasSupport = hasLid ? ctx.lid.solidLid[i] > 0.0f : ctx.crust.felsic[i] + ctx.crust.basalt[i] > 0.0;
            if (!hasSupport) {
                ctx.tectonics.damage[i] = 0.0f;
                if (hasFault) ctx.tectonics.faultPlasticSlipM[i] = 0.0f;
                if (hasFabric) ctx.tectonics.fabric.cells[i] = {};
            }
        }
        if (hasExchange) forTransportCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const std::array<double, 4> local{ctx.crust.felsic[std::size_t(i)], ctx.crust.basalt[std::size_t(i)],
                                                  ctx.crust.sediment.empty() ? 0.0 : ctx.crust.sediment[std::size_t(i)],
                                                  ctx.crust.basaltSediment.empty() ? 0.0 : ctx.crust.basaltSediment[std::size_t(i)]};
                SurfaceExchange attached{};
                const auto& from = ctx.landformExchange[std::size_t(i)];
                for (std::size_t layer = 0; layer < 4; ++layer) {
                    if (local[layer] <= 0.0) continue;
                    attached.removedM3[layer] += from.removedM3[layer];
                    if (layer >= 2) attached.depositedM3[layer - 2] += from.depositedM3[layer - 2];
                }
                ctx.landformExchange[std::size_t(i)] = attached;
            }
        });
        return false;
    }

    const TransportFeatures feat{
        .hasLid = hasLid,
        .hasAltered = !ctx.crust.alteredCrust.empty(),
        .hasMelt = !ctx.crust.magmaticCrust.empty(),
        .hasCraton = !ctx.crust.cratonKeel.empty(),
        .hasFaultSlip = ctx.tectonics.faultPlasticSlipM.size() == count,
        .hasFabric = ctx.tectonics.fabric.cells.size() == count,
        .hasFelsicGrainShares = ctx.crust.surfaceGrainShares.size() == count,
        .hasBasaltGrainShares = ctx.crust.basaltSurfaceGrainShares.size() == count,
        .hasReactiveCa = ctx.reactiveSeafloorCaCellMol != nullptr && ctx.reactiveSeafloorCaCellMol->size() == count,
        .hasUnderplate = ctx.crust.underplateAnomalyK.size() == count
            && std::ranges::any_of(ctx.crust.underplateAnomalyK, [](float v) { return v > 0.0f; }),
    };
    std::array<std::size_t, CoreHostCount> activeCoreHosts{};
    std::size_t activeCoreCount = 0;
    activeCoreHosts[activeCoreCount++] = Felsic;
    activeCoreHosts[activeCoreCount++] = Basalt;
    activeCoreHosts[activeCoreCount++] = FelsicSediment;
    activeCoreHosts[activeCoreCount++] = BasaltSediment;
    if (feat.hasAltered) activeCoreHosts[activeCoreCount++] = Residue;
    if (feat.hasLid) activeCoreHosts[activeCoreCount++] = Lid;

    constexpr int MaxTransportSubsteps = 64;
    const double neededSteps = std::isfinite(fastest) ? std::ceil(dtYears * fastest / MaxTransportOutflow) : double(MaxTransportSubsteps);
    const int steps = int(std::clamp(neededSteps, 1.0, double(MaxTransportSubsteps)));
    const bool limitOutflow = !std::isfinite(fastest) || (dtYears * fastest > double(steps) * MaxTransportOutflow);
    profile::StepProfile* prof = profile::activeProfile();
    if (prof) prof->crustSubsteps.fetch_add(uint64_t(steps), std::memory_order_relaxed);
    const double step = dtYears / steps;
    {
        profile::ScopedTimer packTimer(prof ? &prof->ctPackUs : nullptr);
        packAndBuildTransportSweeps(ctx, mesh, geometry, flux, dtYears, step, steps, limitOutflow, feat, workers, ws);
    }
    if (hasExchange) ws.nextExchange.resize(count);

    for (int s = 0; s < steps; ++s) {
        {
            profile::ScopedTimer shipTimer(prof ? &prof->ctShipUs : nullptr);
            forTransportCells(mesh, workers, [&](int begin, int end) {
                for (int i = begin; i < end; ++i)
                    shipColumn(mesh, geometry, i, ws, activeCoreHosts.data(), activeCoreCount, feat);
            });
        }
        const bool isFinal = (s + 1 == steps);
        {
            profile::ScopedTimer gatherTimer(prof ? &prof->ctGatherUs : nullptr);
            gatherTransportStep(ctx, mesh, geometry, activeCoreHosts.data(), activeCoreCount,
                                feat, hasExchange, isFinal, workers, ws);
            if (!isFinal) {
                ws.stateCore.swap(ws.nextStateCore);
                ws.stencil.swap(ws.nextStencil);
                if (feat.hasFaultSlip) ws.faultVal.swap(ws.nextFaultVal);
                if (feat.hasFabric) {
                    ws.stateFabricCore.swap(ws.nextStateFabricCore);
                    ws.stateFabricMem.swap(ws.nextStateFabricMem);
                }
                if (feat.hasFelsicGrainShares) ws.stateFelsicGrainVol.swap(ws.nextStateFelsicGrainVol);
                if (feat.hasBasaltGrainShares) ws.stateBasaltGrainVol.swap(ws.nextStateBasaltGrainVol);
                if (feat.hasUnderplate) ws.stateUnderplateMoment.swap(ws.nextStateUnderplateMoment);
                if (feat.hasMelt) {
                    ws.stateMelt.swap(ws.nextStateMelt);
                    ws.cellHasMelt.swap(ws.nextCellHasMelt);
                    ws.meltDens.swap(ws.nextMeltDens);
                }
            }
        }
    }
    if (advectFaultsFlag && !ctx.tectonics.fabric.faults.empty()) advectFaults(ctx, dtYears, workers);
    return true;
}

} // namespace derivean::tectonics
