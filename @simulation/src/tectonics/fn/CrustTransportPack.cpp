#include "tectonics/fn/CrustTransportInternal.hpp"

#include "grid/type/IcoGrid.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

namespace {

std::array<double, 4> packSpeciesGrainVol(double speciesSed, const std::array<float, 4>& sh,
                                          const std::array<double, 4>& defaultShare) {
    if (!(speciesSed > 0.0)) return {};
    const double s0 = std::max(0.0, double(sh[0])), s1 = std::max(0.0, double(sh[1]));
    const double s2 = std::max(0.0, double(sh[2])), s3 = std::max(0.0, double(sh[3]));
    const double sSum = s0 + s1 + s2 + s3;
    if (sSum > 0.0) {
        const double scale = speciesSed / sSum;
        return {s0 * scale, s1 * scale, s2 * scale, s3 * scale};
    }
    return {speciesSed * defaultShare[0], speciesSed * defaultShare[1],
            speciesSed * defaultShare[2], speciesSed * defaultShare[3]};
}

} // namespace

void packAndBuildTransportSweeps(const CrustTransportContext& ctx, const grid::IcoGrid& mesh,
                                 const CrustTransportGeometry& geometry, std::span<const double> flux,
                                 double dtYears, double step, int steps, bool limitOutflow,
                                 const TransportFeatures& feat, core::Workers* workers, CrustTransportWorkspace& ws) {
    const std::size_t count = std::size_t(mesh.cells);
    const std::size_t edgeCount = flux.size();
    ws.stateCore.resize(count);
    ws.stencil.resize(count);
    if (feat.hasFaultSlip) ws.faultVal.resize(count);
    if (feat.hasFabric) {
        ws.stateFabricCore.resize(count);
        ws.remFabricCore.resize(count);
        ws.shippedFabricCore.resize(edgeCount);
        ws.stateFabricMem.resize(count);
        ws.remFabricMem.resize(count);
        ws.shippedFabricMem.resize(edgeCount);
    }
    if (feat.hasFelsicGrainShares) {
        ws.stateFelsicGrainVol.resize(count);
        ws.remFelsicGrainVol.resize(count);
        ws.shippedFelsicGrainVol.resize(edgeCount);
    }
    if (feat.hasBasaltGrainShares) {
        ws.stateBasaltGrainVol.resize(count);
        ws.remBasaltGrainVol.resize(count);
        ws.shippedBasaltGrainVol.resize(edgeCount);
    }
    if (feat.hasUnderplate) {
        ws.stateUnderplateMoment.resize(count);
        ws.remUnderplateMoment.resize(count);
        ws.shippedUnderplateMoment.resize(edgeCount);
    }
    if (feat.hasMelt) {
        ws.stateMelt.resize(count); ws.cellHasMelt.resize(count); ws.meltDens.resize(count);
        ws.remMelt.resize(count); ws.shippedMelt.resize(edgeCount); ws.edgeHasMelt.resize(edgeCount);
    }
    if (steps > 1) {
        ws.nextStateCore.resize(count); ws.nextStencil.resize(count);
        if (feat.hasFaultSlip) ws.nextFaultVal.resize(count);
        if (feat.hasFabric) {
            ws.nextStateFabricCore.resize(count);
            ws.nextStateFabricMem.resize(count);
        }
        if (feat.hasFelsicGrainShares) ws.nextStateFelsicGrainVol.resize(count);
        if (feat.hasBasaltGrainShares) ws.nextStateBasaltGrainVol.resize(count);
        if (feat.hasUnderplate) ws.nextStateUnderplateMoment.resize(count);
        if (feat.hasMelt) {
            ws.nextStateMelt.resize(count); ws.nextCellHasMelt.resize(count); ws.nextMeltDens.resize(count);
        }
    }
    ws.remCore.resize(count);
    ws.shippedCore.resize(edgeCount);

    forTransportCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const double invA = geometry.invArea[idx];
            ColumnCore col{};
            CellStencil st{};
            const double felsic = ctx.crust.felsic[idx];
            const double basalt = ctx.crust.basalt[idx];
            const double sed = ctx.crust.sediment[idx];
            const double bSed = ctx.crust.basaltSediment[idx];
            col.stock[Felsic] = felsic; st.v[Felsic] = felsic * invA;
            col.stock[Basalt] = basalt; st.v[Basalt] = basalt * invA;
            col.stock[FelsicSediment] = sed; st.v[FelsicSediment] = sed * invA;
            col.stock[BasaltSediment] = bSed; st.v[BasaltSediment] = bSed * invA;
            if (feat.hasAltered) {
                const auto& alt = ctx.crust.alteredCrust[idx];
                col.stock[Residue] = alt.residue; st.v[Residue] = alt.residue * invA;
                col.tracers.shallowWater = alt.shallowWater;
                col.tracers.buriedWater = alt.buriedWater;
                col.tracers.sedimentPoreWater = alt.sedimentPoreWater;
                col.tracers.granulite = alt.granulite;
            }
            if (feat.hasReactiveCa)
                col.tracers.reactiveSeafloorCa = std::max(0.0, (*ctx.reactiveSeafloorCaCellMol)[idx]);
            const double lidVol = feat.hasLid ? mesh.area[idx] * ctx.lid.solidLid[idx] : 0.0;
            if (feat.hasLid) { col.stock[Lid] = lidVol; st.v[Lid] = lidVol * invA; }
            col.tracers.ageMoment = basalt * (ctx.crust.crustAge[idx] + dtYears);
            const double support = feat.hasLid ? lidVol : (felsic + basalt);
            const double dmg = std::clamp(double(ctx.tectonics.damage[idx]), 0.0, 1.0);
            col.tracers.damageMoment = support * dmg;
            st.v[6] = support > 0.0 ? dmg : 0.0;
            if (feat.hasCraton) {
                const double crat = std::clamp(double(ctx.crust.cratonKeel[idx]), 0.0, 1.0);
                col.tracers.cratonMoment = support * crat;
                st.v[7] = support > 0.0 ? crat : 0.0;
            }
            if (feat.hasFaultSlip) {
                const double slipNorm = std::clamp(
                    double(ctx.tectonics.faultPlasticSlipM[idx]) / rheology::FaultWeakeningSlipM, 0.0, 1.0);
                col.tracers.faultSlipMoment = support * slipNorm;
                ws.faultVal[idx] = support > 0.0 ? slipNorm : 0.0;
            }
            if (feat.hasFabric && ws.cellFabricActive[idx])
                packFabricCell(ctx.tectonics.fabric.cells[idx], mesh.centre[idx], support, mesh.area[idx],
                               ws.stateFabricCore[idx], ws.stateFabricMem[idx]);
            if (feat.hasFelsicGrainShares)
                ws.stateFelsicGrainVol[idx] = packSpeciesGrainVol(sed, ctx.crust.surfaceGrainShares[idx], DefaultFelsicCoverGrainShare);
            if (feat.hasBasaltGrainShares)
                ws.stateBasaltGrainVol[idx] = packSpeciesGrainVol(bSed, ctx.crust.basaltSurfaceGrainShares[idx], DefaultBasaltCoverGrainShare);
            if (feat.hasUnderplate)
                ws.stateUnderplateMoment[idx] = basalt > 0.0 ? basalt * std::max(0.0, double(ctx.crust.underplateAnomalyK[idx])) : 0.0;
            if (feat.hasMelt) {
                const auto& magma = ctx.crust.magmaticCrust[idx];
                const double v0 = magma.intrusion.volume, v1 = magma.lava.volume, v2 = magma.felsic.volume;
                const bool present = v0 > 0.0 || v1 > 0.0 || v2 > 0.0
                    || magma.intrusion.enthalpy != 0.0 || magma.lava.enthalpy != 0.0 || magma.felsic.enthalpy != 0.0
                    || magma.intrusion.water > 0.0 || magma.lava.water > 0.0 || magma.felsic.water > 0.0
                    || magma.intrusion.carbonMol > 0.0 || magma.lava.carbonMol > 0.0 || magma.felsic.carbonMol > 0.0;
                ws.cellHasMelt[idx] = present ? 1 : 0;
                if (present) {
                    ws.stateMelt[idx] = {
                        {v0, v1, v2},
                        {magma.intrusion.enthalpy, magma.lava.enthalpy, magma.felsic.enthalpy},
                        {magma.intrusion.water, magma.lava.water, magma.felsic.water},
                        {magma.intrusion.carbonMol, magma.lava.carbonMol, magma.felsic.carbonMol}
                    };
                    ws.meltDens[idx] = {v0 * invA, v1 * invA, v2 * invA};
                } else {
                    ws.meltDens[idx] = {0.0, 0.0, 0.0};
                }
            }
            ws.stateCore[idx] = col;
            ws.stencil[idx] = st;
            ws.outflow[idx] *= step;
        }
    });

    ws.sweeps.resize(edgeCount);
    const auto buildSweeps = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const auto& edge = mesh.edges[std::size_t(e)];
            const double f = flux[std::size_t(e)];
            const int32_t donor = f >= 0.0 ? edge.left : edge.right;
            const double rawOut = ws.outflow[std::size_t(donor)];
            const double limitScale = (limitOutflow && rawOut > MaxTransportOutflow) ? (MaxTransportOutflow / rawOut) : 1.0;
            const double area = (rawOut > 0.0 && std::isfinite(f)) ? std::abs(f) * step * limitScale : 0.0;
            ws.sweeps[std::size_t(e)] = {donor, area, area * geometry.invArea[std::size_t(donor)], area / (2.0 * edge.length)};
        }
    };
    if (workers && edgeCount >= 4096) workers->parallelFor(int(edgeCount), buildSweeps, 2048);
    else buildSweeps(0, int(edgeCount));
    if (limitOutflow) {
        forTransportCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                if (ws.outflow[std::size_t(i)] > MaxTransportOutflow) ws.outflow[std::size_t(i)] = MaxTransportOutflow;
            }
        });
    }
}

} // namespace derivean::tectonics
