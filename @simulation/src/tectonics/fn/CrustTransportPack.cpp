#include "tectonics/fn/CrustTransportInternal.hpp"

#include "planet/type/Planet.hpp"
#include "rheology/fn/LidStrength.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

void packAndBuildTransportSweeps(const planet::Planet& planet, const grid::IcoGrid& mesh,
                                 const CrustTransportGeometry& geometry, std::span<const double> flux,
                                 double dtYears, double step, int steps, bool limitOutflow,
                                 bool hasLid, bool hasAltered, bool hasMelt, bool hasCraton, bool hasFaultSlip,
                                 core::Workers* workers, CrustTransportWorkspace& ws) {
    const std::size_t count = std::size_t(mesh.cells);
    const std::size_t edgeCount = flux.size();
    ws.stateCore.resize(count);
    ws.stencil.resize(count);
    if (hasFaultSlip) ws.faultVal.resize(count);
    if (hasMelt) {
        ws.stateMelt.resize(count); ws.cellHasMelt.resize(count); ws.meltDens.resize(count);
        ws.remMelt.resize(count); ws.shippedMelt.resize(edgeCount); ws.edgeHasMelt.resize(edgeCount);
    }
    if (steps > 1) {
        ws.nextStateCore.resize(count); ws.nextStencil.resize(count);
        if (hasFaultSlip) ws.nextFaultVal.resize(count);
        if (hasMelt) {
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
            const double felsic = planet.crust.felsic[idx];
            const double basalt = planet.crust.basalt[idx];
            const double sed = planet.crust.sediment[idx];
            const double bSed = planet.crust.basaltSediment[idx];
            col.stock[Felsic] = felsic; st.v[Felsic] = felsic * invA;
            col.stock[Basalt] = basalt; st.v[Basalt] = basalt * invA;
            col.stock[FelsicSediment] = sed; st.v[FelsicSediment] = sed * invA;
            col.stock[BasaltSediment] = bSed; st.v[BasaltSediment] = bSed * invA;
            if (hasAltered) {
                const auto& alt = planet.crust.alteredCrust[idx];
                col.stock[Residue] = alt.residue; st.v[Residue] = alt.residue * invA;
                col.tracers.shallowWater = alt.shallowWater;
                col.tracers.buriedWater = alt.buriedWater;
            }
            const double lidVol = hasLid ? mesh.area[idx] * planet.lid.solidLid[idx] : 0.0;
            if (hasLid) { col.stock[Lid] = lidVol; st.v[Lid] = lidVol * invA; }
            col.tracers.ageMoment = basalt * (planet.crust.crustAge[idx] + dtYears);
            const double support = hasLid ? lidVol : (felsic + basalt);
            const double dmg = std::clamp(double(planet.tectonics.damage[idx]), 0.0, 1.0);
            col.tracers.damageMoment = support * dmg;
            st.v[6] = support > 0.0 ? dmg : 0.0;
            if (hasCraton) {
                const double crat = std::clamp(double(planet.crust.cratonKeel[idx]), 0.0, 1.0);
                col.tracers.cratonMoment = support * crat;
                st.v[7] = support > 0.0 ? crat : 0.0;
            }
            if (hasFaultSlip) {
                const double slipNorm = std::clamp(
                    double(planet.tectonics.faultPlasticSlipM[idx]) / rheology::FaultWeakeningSlipM, 0.0, 1.0);
                col.tracers.faultSlipMoment = support * slipNorm;
                ws.faultVal[idx] = support > 0.0 ? slipNorm : 0.0;
            }
            if (hasMelt) {
                const auto& magma = planet.crust.magmaticCrust[idx];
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
