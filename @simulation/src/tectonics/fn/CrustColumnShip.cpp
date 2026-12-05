#include "tectonics/fn/CrustTransportInternal.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

namespace {

void shipSpeciesGrainVol(std::size_t idx, const OutgoingFaces& out, const ColumnCore* outBuf,
                         std::size_t hostIdx, double donorHost, double remHost,
                         const std::vector<std::array<double, 4>>& stateVol,
                         std::vector<std::array<double, 4>>& remVol,
                         std::vector<std::array<double, 4>>& shippedVol) {
    std::array<double, 4> remG = stateVol[idx];
    if (donorHost > 0.0) {
        double hostLeft = donorHost;
        for (int o = 0; o < out.count; ++o) {
            const double partHost = outBuf[o].stock[hostIdx];
            const bool drain = (o + 1 == out.count && remHost <= 0.0);
            const double frac = drain ? 1.0 : (hostLeft > 0.0 ? std::clamp(partHost / hostLeft, 0.0, 1.0) : 0.0);
            hostLeft = std::max(0.0, hostLeft - partHost);
            std::array<double, 4> shipG{};
            for (std::size_t c = 0; c < 4; ++c) {
                const double part = drain ? remG[c] : std::min(remG[c], remG[c] * frac);
                shipG[c] = part;
                remG[c] -= part;
            }
            shippedVol[std::size_t(out.edge[o])] = shipG;
        }
    } else {
        remG = {};
        for (int o = 0; o < out.count; ++o) shippedVol[std::size_t(out.edge[o])] = {};
    }
    remVol[idx] = remG;
}

} // namespace

// Barth-Jespersen / CICSAM column shipping with fused 8-lane SIMD neighbor stencil,
// split 120 B core + sparse 72 B melt edges, and exact double remainder conservation.
void shipColumn(const grid::IcoGrid& mesh, const CrustTransportGeometry& geometry, int cell,
                CrustTransportWorkspace& ws, const std::size_t* activeCoreHosts, std::size_t activeCoreCount,
                const TransportFeatures& feat) {
    const bool hasLid = feat.hasLid, hasAltered = feat.hasAltered, hasMelt = feat.hasMelt;
    const bool hasCraton = feat.hasCraton, hasFaultSlip = feat.hasFaultSlip, hasFabric = feat.hasFabric;
    const std::size_t idx = std::size_t(cell);
    const double sweptFraction = ws.outflow[idx];
    if (sweptFraction == 0.0) return;

    const ColumnCore& col = ws.stateCore[idx];
    const CoreStocks& stock = col.stock;
    const uint8_t deg = mesh.degree[idx];
    const auto& nbrs = mesh.neighbors[idx];
    const auto& cEdges = mesh.cellEdges[idx];
    const auto& faces = geometry.cells[idx];

    OutgoingFaces out{};
    out.sweptFraction = sweptFraction;
    out.unsweptArea = mesh.area[idx] * (1.0 - sweptFraction);
    for (int k = 0; k < deg; ++k) {
        const int eIdx = cEdges[k];
        const Sweep& sw = ws.sweeps[std::size_t(eIdx)];
        if (sw.donor != cell || sw.area <= 0.0) continue;
        const auto& face = faces[k];
        out.face[out.count] = k;
        out.edge[out.count] = eIdx;
        out.area[out.count] = sw.area;
        out.frac[out.count] = sw.fraction;
        out.x[out.count] = face.centre.x - face.outwardPerM.x * sw.halfWidth;
        out.y[out.count] = face.centre.y - face.outwardPerM.y * sw.halfWidth;
        ++out.count;
    }

    ColumnCore rem = col;
    rem.stock = {};
    ColumnCore outBuf[6]{};

    const CellStencil& meanS = ws.stencil[idx];
    alignas(64) double sxArr[8], syArr[8], loArr[8], hiArr[8];
    computeStencilGradients8(meanS, ws.stencil.data(), nbrs.data(), faces.data(), deg,
                             sxArr, syArr, loArr, hiArr);

    for (std::size_t hi = 0; hi < activeCoreCount; ++hi) {
        const std::size_t h = activeCoreHosts[hi];
        const double st = stock[h];
        if (st <= 0.0) continue;
        double paidBuf[6]{};
        rem.stock[h] = shipExtensiveFaces(out, faces.data(), nbrs.data(), ws.stencil.data(), deg,
                                          st, meanS.v[h], sxArr[h], syArr[h], loArr[h], hiArr[h], h == Felsic, paidBuf);
        for (int o = 0; o < out.count; ++o) outBuf[o].stock[h] = paidBuf[o];
    }

    const double donorSupport = hasLid ? stock[Lid] : (stock[Felsic] + stock[Basalt]);
    const double remSupport = hasLid ? rem.stock[Lid] : (rem.stock[Felsic] + rem.stock[Basalt]);
    const auto shipIntensiveGrad = [&](double m, double sx, double sy, double low, double high,
                                       double totalMoment, double& remMoment, auto setEdgeMoment) {
        if (!(donorSupport > 0.0) || !(totalMoment > 0.0)) return;
        if (low == high) {
            for (int o = 0; o < out.count; ++o) {
                const double pSup = hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]);
                const double paid = std::clamp(pSup * m, 0.0, std::min(remMoment, pSup));
                setEdgeMoment(o, paid);
                remMoment -= paid;
            }
            return;
        }
        double lim = 1.0;
        const double hiDiff = high - m, loDiff = low - m;
        for (int k = 0; k < deg; ++k) {
            const double delta = sx * faces[k].centre.x + sy * faces[k].centre.y;
            if (delta * lim > hiDiff) { lim = hiDiff / delta; if (lim == 0.0) break; }
            else if (delta * lim < loDiff) { lim = loDiff / delta; if (lim == 0.0) break; }
        }
        double proposed[6], uniformSum = 0.0, propSum = 0.0;
        for (int o = 0; o < out.count; ++o) {
            const double pSup = hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]);
            const double fVal = std::clamp(m + std::clamp(lim * (sx * out.x[o] + sy * out.y[o]), loDiff, hiDiff), 0.0, 1.0);
            proposed[o] = pSup * fVal;
            propSum += proposed[o];
            uniformSum += pSup * m;
        }
        const double maxShip = std::max(uniformSum, totalMoment - low * remSupport);
        const double minShip = std::min(uniformSum, totalMoment - high * remSupport);
        double corr = 1.0;
        if (propSum > maxShip && propSum > uniformSum) corr = (maxShip - uniformSum) / (propSum - uniformSum);
        else if (propSum < minShip && uniformSum > propSum) corr = (uniformSum - minShip) / (uniformSum - propSum);
        for (int o = 0; o < out.count; ++o) {
            const double pSup = hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]);
            const double amount = corr == 1.0 ? proposed[o] : ctFlerp(pSup * m, proposed[o], corr);
            const double paid = std::clamp(amount, 0.0, std::min(remMoment, pSup));
            setEdgeMoment(o, paid);
            remMoment -= paid;
        }
    };

    if (col.tracers.damageMoment > 0.0)
        shipIntensiveGrad(meanS.v[6], sxArr[6], syArr[6], loArr[6], hiArr[6], col.tracers.damageMoment,
                          rem.tracers.damageMoment, [&](int o, double v) { outBuf[o].tracers.damageMoment = v; });
    if (hasCraton && col.tracers.cratonMoment > 0.0)
        shipIntensiveGrad(meanS.v[7], sxArr[7], syArr[7], loArr[7], hiArr[7], col.tracers.cratonMoment,
                          rem.tracers.cratonMoment, [&](int o, double v) { outBuf[o].tracers.cratonMoment = v; });
    if (hasFaultSlip && col.tracers.faultSlipMoment > 0.0) {
        const double mf = ws.faultVal[idx];
        double loF = mf, hiF = mf, sxF = 0.0, syF = 0.0;
        for (int k = 0; k < deg; ++k) {
            const double a = ws.faultVal[std::size_t(nbrs[k])];
            const double d = a - mf;
            sxF = std::fma(d, faces[k].weight.x, sxF);
            syF = std::fma(d, faces[k].weight.y, syF);
            loF = std::min(loF, a); hiF = std::max(hiF, a);
        }
        shipIntensiveGrad(mf, sxF, syF, loF, hiF, col.tracers.faultSlipMoment,
                          rem.tracers.faultSlipMoment, [&](int o, double v) { outBuf[o].tracers.faultSlipMoment = v; });
    }
    if (const double donorBasalt = stock[Basalt]; donorBasalt > 0.0) {
        const double invBasalt = 1.0 / donorBasalt;
        for (int o = 0; o < out.count; ++o) {
            const double partBasalt = outBuf[o].stock[Basalt];
            if (partBasalt <= 0.0) continue;
            const double frac = std::min(1.0, partBasalt * invBasalt);
            auto& stTr = outBuf[o].tracers;
            const double agePart = std::min(rem.tracers.ageMoment, col.tracers.ageMoment * frac);
            stTr.ageMoment = agePart; rem.tracers.ageMoment -= agePart;
            if (hasAltered) {
                const double shPart = std::min(rem.tracers.shallowWater, col.tracers.shallowWater * frac);
                const double buPart = std::min(rem.tracers.buriedWater, col.tracers.buriedWater * frac);
                stTr.shallowWater = shPart; stTr.buriedWater = buPart;
                rem.tracers.shallowWater -= shPart; rem.tracers.buriedWater -= buPart;
            }
            if (feat.hasReactiveCa) {
                const bool drainBasalt = (o + 1 == out.count && rem.stock[Basalt] <= 0.0);
                const double caPart = drainBasalt ? rem.tracers.reactiveSeafloorCa
                    : std::min(rem.tracers.reactiveSeafloorCa, col.tracers.reactiveSeafloorCa * frac);
                stTr.reactiveSeafloorCa = caPart;
                rem.tracers.reactiveSeafloorCa -= caPart;
            }
        }
    }
    if (hasAltered && col.tracers.sedimentPoreWater > 0.0) {
        const double donorSed = stock[FelsicSediment] + stock[BasaltSediment];
        if (donorSed > 0.0) {
            const double invSed = 1.0 / donorSed;
            for (int o = 0; o < out.count; ++o) {
                const double partSed = outBuf[o].stock[FelsicSediment] + outBuf[o].stock[BasaltSediment];
                if (partSed <= 0.0) continue;
                const double frac = std::min(1.0, partSed * invSed);
                const double sedW = std::min(rem.tracers.sedimentPoreWater, col.tracers.sedimentPoreWater * frac);
                outBuf[o].tracers.sedimentPoreWater = sedW;
                rem.tracers.sedimentPoreWater -= sedW;
            }
        }
    }
    if (hasAltered && col.tracers.granulite > 0.0) {
        const double donorHost = stock[Basalt] > 0.0 ? stock[Basalt] : donorSupport;
        if (donorHost > 0.0) {
            const double invHost = 1.0 / donorHost;
            for (int o = 0; o < out.count; ++o) {
                const double partHost = stock[Basalt] > 0.0
                    ? outBuf[o].stock[Basalt]
                    : (hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]));
                if (partHost <= 0.0) continue;
                const double frac = std::min(1.0, partHost * invHost);
                const double gPart = std::min(rem.tracers.granulite, col.tracers.granulite * frac);
                outBuf[o].tracers.granulite = gPart;
                rem.tracers.granulite -= gPart;
            }
        }
    }
    if (feat.hasFelsicGrainShares)
        shipSpeciesGrainVol(idx, out, outBuf, FelsicSediment, stock[FelsicSediment], rem.stock[FelsicSediment],
                            ws.stateFelsicGrainVol, ws.remFelsicGrainVol, ws.shippedFelsicGrainVol);
    if (feat.hasBasaltGrainShares)
        shipSpeciesGrainVol(idx, out, outBuf, BasaltSediment, stock[BasaltSediment], rem.stock[BasaltSediment],
                            ws.stateBasaltGrainVol, ws.remBasaltGrainVol, ws.shippedBasaltGrainVol);
    if (feat.hasUnderplate) {
        double remUp = ws.stateUnderplateMoment[idx];
        const double donorBasalt = stock[Basalt];
        if (donorBasalt > 0.0 && remUp > 0.0) {
            const double invBasalt = 1.0 / donorBasalt;
            for (int o = 0; o < out.count; ++o) {
                const double partBasalt = outBuf[o].stock[Basalt];
                const double frac = partBasalt > 0.0 ? std::min(1.0, partBasalt * invBasalt) : 0.0;
                const double upPart = std::min(remUp, ws.stateUnderplateMoment[idx] * frac);
                ws.shippedUnderplateMoment[std::size_t(out.edge[o])] = upPart;
                remUp -= upPart;
            }
        } else {
            remUp = 0.0;
            for (int o = 0; o < out.count; ++o) ws.shippedUnderplateMoment[std::size_t(out.edge[o])] = 0.0;
        }
        ws.remUnderplateMoment[idx] = remUp;
    }
    ws.remCore[idx] = rem;
    for (int o = 0; o < out.count; ++o) ws.shippedCore[std::size_t(out.edge[o])] = outBuf[o];
    if (hasFabric) shipFabricColumn(idx, out, col, rem, outBuf, donorSupport, remSupport, hasLid, ws);
    if (hasMelt) shipMeltColumn(idx, out, faces.data(), nbrs.data(), deg, ws);
}

} // namespace derivean::tectonics
