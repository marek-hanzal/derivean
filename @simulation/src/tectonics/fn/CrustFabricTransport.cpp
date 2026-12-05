#include "tectonics/fn/CrustTransportInternal.hpp"

#include "grid/type/IcoGrid.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/fn/StructuralFabric.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {
namespace {

inline void addFabricMoments(ColumnFabric& dst, const ColumnFabric& src, geometry::Vec3 dstNormal) {
    dst.nematic.xx += src.nematic.xx;
    dst.nematic.yy += src.nematic.yy;
    dst.nematic.zz += src.nematic.zz;
    dst.nematic.xy += src.nematic.xy;
    dst.nematic.xz += src.nematic.xz;
    dst.nematic.yz += src.nematic.yz;
    dst.thrustMoment += src.thrustMoment;
    dst.normalMoment += src.normalMoment;
    dst.strikeSlipMoment += src.strikeSlipMoment;
    dst.currentBurialMoment += src.currentBurialMoment;
    dst.peakBurialMoment += src.peakBurialMoment;
    dst.peakPressureMoment += src.peakPressureMoment;
    dst.peakTempMoment += src.peakTempMoment;
    dst.exhumationMoment += src.exhumationMoment;
    dst.volcanicEdificeMoment += src.volcanicEdificeMoment;
    dst.coastalRetreatMoment += src.coastalRetreatMoment;
    dst.erodedStrataTopMoment += src.erodedStrataTopMoment;
    for (std::size_t k = 0; k < 5; ++k) dst.faciesMoment[k] += src.faciesMoment[k];
    mergeFabricMemoryInto(dst, src, dstNormal);
}

inline ColumnFabric takeFabricShareFromRem(const ColumnFabric& initialCol, ColumnFabric& rem,
                                           double familyFrac, const StrataShipFracs& strataFracs) {
    ColumnFabric out{};
    const auto split = [&](double& r) {
        const double v = r * familyFrac;
        r -= v;
        return v;
    };
    out.nematic.xx = split(rem.nematic.xx);
    out.nematic.yy = split(rem.nematic.yy);
    out.nematic.zz = split(rem.nematic.zz);
    out.nematic.xy = split(rem.nematic.xy);
    out.nematic.xz = split(rem.nematic.xz);
    out.nematic.yz = split(rem.nematic.yz);
    out.thrustMoment = split(rem.thrustMoment);
    out.normalMoment = split(rem.normalMoment);
    out.strikeSlipMoment = split(rem.strikeSlipMoment);
    out.currentBurialMoment = split(rem.currentBurialMoment);
    out.peakBurialMoment = split(rem.peakBurialMoment);
    out.peakPressureMoment = split(rem.peakPressureMoment);
    out.peakTempMoment = split(rem.peakTempMoment);
    out.exhumationMoment = split(rem.exhumationMoment);
    out.volcanicEdificeMoment = split(rem.volcanicEdificeMoment);
    out.coastalRetreatMoment = split(rem.coastalRetreatMoment);
    out.erodedStrataTopMoment = split(rem.erodedStrataTopMoment);
    for (std::size_t k = 0; k < 5; ++k) out.faciesMoment[k] = split(rem.faciesMoment[k]);
    splitFabricMemoryShare(initialCol, rem, out, familyFrac, strataFracs);
    return out;
}

} // namespace

ColumnFabric packFabricCell(const CellFabric& cell, geometry::Vec3 cellNormal,
                            double support, double cellArea) {
    ColumnFabric cf{};
    cf.sourceNormal = cellNormal;
    if (!(support > 0.0)) return cf;
    cf.nematic = nematicOuter(cell.principalAxis, support * std::clamp(double(cell.anisotropy), 0.0, 1.0));
    cf.thrustMoment = support * std::max(0.0, double(cell.cumulativeThrustM));
    cf.normalMoment = support * std::max(0.0, double(cell.cumulativeNormalM));
    cf.strikeSlipMoment = support * std::max(0.0, double(cell.cumulativeStrikeSlipM));
    cf.currentBurialMoment = support * std::max(0.0, double(cell.currentBurialM));
    cf.peakBurialMoment = support * std::max(0.0, double(cell.peakBurialM));
    cf.peakPressureMoment = support * std::max(0.0, double(cell.peakPressurePa));
    cf.peakTempMoment = support * std::max(0.0, double(cell.peakTempK));
    cf.exhumationMoment = support * std::max(0.0, double(cell.cumulativeExhumationM));
    cf.volcanicEdificeMoment = support * std::max(0.0, double(cell.volcanicEdificeM));
    cf.coastalRetreatMoment = support * std::max(0.0, double(cell.coastalRetreatM));
    cf.erodedStrataTopMoment = support * std::max(0.0, double(cell.erodedStrataTopM));
    cf.faciesMoment = {
        support * std::max(0.0, double(cell.facies.marineCarbonate)),
        support * std::max(0.0, double(cell.facies.marineClastic)),
        support * std::max(0.0, double(cell.facies.forelandFlyschMolasse)),
        support * std::max(0.0, double(cell.facies.riftLacustrineEvaporite)),
        support * std::max(0.0, double(cell.facies.volcanicEdifice)),
    };
    cf.familyCount = std::min<uint8_t>(cell.familyCount, uint8_t(MaxStructuralFamilies));
    for (uint8_t k = 0; k < cf.familyCount; ++k) {
        cf.families[k] = cell.families[k];
        cf.familyWeight[k] = support * std::clamp(double(cell.families[k].intensity), 0.0, 1.0);
    }
    // Stratigraphic thickness is extensive over cell area: conserve exact bed volume A_i * h_u.
    cf.strataCount = std::min<uint8_t>(cell.strataCount, uint8_t(MaxStratigraphicUnits));
    for (uint8_t k = 0; k < cf.strataCount; ++k) {
        cf.strata[k] = cell.strata[k];
        cf.strataWeight[k] = cellArea * std::max(0.0, cell.strata[k].thicknessM);
    }
    cf.truncatedUnitId = cell.truncatedUnitId;
    cf.truncatedAgeYears = cell.truncatedAgeYears;
    cf.tagSupport = support;
    cf.boundary = cell.boundary;
    cf.regime = cell.regime;
    return cf;
}

void shipFabricColumn(std::size_t idx, const OutgoingFaces& out,
                      const ColumnCore& donorCol, const ColumnCore& remCol,
                      const ColumnCore* outBuf, double donorSupport, double remSupport,
                      bool hasLid, CrustTransportWorkspace& ws) {
    const ColumnFabric& col = ws.stateFabric[idx];
    ColumnFabric rem = col;
    if (donorSupport > 0.0) {
        const double dFSed = donorCol.stock[FelsicSediment], dBSed = donorCol.stock[BasaltSediment];
        const double dFRock = donorCol.stock[Felsic], dBRock = donorCol.stock[Basalt];
        const double donorSed = dFSed + dBSed;
        double supLeft = donorSupport;
        for (int o = 0; o < out.count; ++o) {
            const bool last = (o + 1 == out.count);
            const double pSup = hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]);
            const bool drainAll = (last && remSupport <= 0.0);
            const double famFrac = drainAll ? 1.0 : (supLeft > 0.0 ? std::clamp(pSup / supLeft, 0.0, 1.0) : 0.0);
            supLeft = std::max(0.0, supLeft - pSup);
            const double pSed = outBuf[o].stock[FelsicSediment] + outBuf[o].stock[BasaltSediment];
            const double fallback = drainAll ? 1.0
                : (donorSed > 0.0 ? std::clamp(pSed / donorSed, 0.0, 1.0)
                   : (remSupport <= 0.0 ? std::clamp(pSup / donorSupport, 0.0, 1.0) : std::clamp(out.frac[o], 0.0, 1.0)));
            // Match per-composition Barth-Jespersen shipment fractions so opposing felsic vs mafic
            // gradients conserve each stratigraphic bed's exact local physical thickness.
            const StrataShipFracs sFracs{
                .felsicSed = dFSed > 0.0 ? std::clamp(outBuf[o].stock[FelsicSediment] / dFSed, 0.0, 1.0) : fallback,
                .basaltSed = dBSed > 0.0 ? std::clamp(outBuf[o].stock[BasaltSediment] / dBSed, 0.0, 1.0) : fallback,
                .felsicRock = dFRock > 0.0 ? std::clamp(outBuf[o].stock[Felsic] / dFRock, 0.0, 1.0) : fallback,
                .basaltRock = dBRock > 0.0 ? std::clamp(outBuf[o].stock[Basalt] / dBRock, 0.0, 1.0) : fallback,
                .fallback = fallback,
                .drainAll = drainAll,
                .drainFelsicSed = last && dFSed > 0.0 && remCol.stock[FelsicSediment] <= 0.0,
                .drainBasaltSed = last && dBSed > 0.0 && remCol.stock[BasaltSediment] <= 0.0,
                .drainFelsicRock = last && dFRock > 0.0 && remCol.stock[Felsic] <= 0.0,
                .drainBasaltRock = last && dBRock > 0.0 && remCol.stock[Basalt] <= 0.0,
            };
            const bool anyStrata = sFracs.drainAll || sFracs.felsicSed > 0.0 || sFracs.basaltSed > 0.0
                || sFracs.felsicRock > 0.0 || sFracs.basaltRock > 0.0 || sFracs.fallback > 0.0;
            ColumnFabric sf = (famFrac > 0.0 || anyStrata)
                ? takeFabricShareFromRem(col, rem, famFrac, sFracs) : ColumnFabric{};
            sf.tagSupport = pSup;
            sf.boundary = col.boundary;
            sf.regime = col.regime;
            sf.sourceNormal = col.sourceNormal;
            ws.shippedFabric[std::size_t(out.edge[o])] = sf;
        }
    } else {
        for (int o = 0; o < out.count; ++o) ws.shippedFabric[std::size_t(out.edge[o])] = {};
    }
    if (!(remSupport > 0.0)) rem = {};
    rem.tagSupport = remSupport;
    rem.boundary = col.boundary;
    rem.regime = col.regime;
    rem.sourceNormal = col.sourceNormal;
    ws.remFabric[idx] = rem;
}

void gatherFabricColumn(const grid::IcoGrid& mesh, int cell, bool stationary,
                        double support, bool finalStep,
                        CrustTransportWorkspace& ws, CellFabric* outFinal) {
    const std::size_t idx = std::size_t(cell);
    const geometry::Vec3 dstNormal = mesh.centre[idx];
    ColumnFabric acc = stationary ? ws.stateFabric[idx] : ws.remFabric[idx];
    acc.sourceNormal = dstNormal;
    double bestTagSup = acc.tagSupport;
    BoundaryClass bestBnd = acc.boundary;
    TectonicRegime bestReg = acc.regime;
    uint32_t bestTrunc = acc.truncatedUnitId;
    float bestTruncAge = acc.truncatedAgeYears;

    const uint8_t deg = mesh.degree[idx];
    const auto& cEdges = mesh.cellEdges[idx];
    for (int k = 0; k < deg; ++k) {
        const std::size_t e = std::size_t(cEdges[k]);
        const Sweep& sw = ws.sweeps[e];
        if (sw.area > 0.0 && sw.donor != cell) {
            const ColumnFabric& sf = ws.shippedFabric[e];
            addFabricMoments(acc, sf, dstNormal);
            if (sf.tagSupport > bestTagSup) {
                bestTagSup = sf.tagSupport;
                bestBnd = sf.boundary;
                bestReg = sf.regime;
                bestTrunc = sf.truncatedUnitId;
                bestTruncAge = sf.truncatedAgeYears;
            }
        }
    }
    acc.tagSupport = support;
    acc.boundary = bestBnd;
    acc.regime = bestReg;
    acc.truncatedUnitId = bestTrunc;
    acc.truncatedAgeYears = bestTruncAge;

    if (!finalStep) {
        ws.nextStateFabric[idx] = acc;
        return;
    }
    if (!outFinal) return;
    if (!(support > 0.0)) {
        *outFinal = {};
        return;
    }
    const double invSup = 1.0 / support;
    CellFabric out{};
    decomposeTangentNematic(acc.nematic, dstNormal, support, out.principalAxis, out.anisotropy);
    out.cumulativeThrustM = float(std::max(0.0, acc.thrustMoment * invSup));
    out.cumulativeNormalM = float(std::max(0.0, acc.normalMoment * invSup));
    out.cumulativeStrikeSlipM = float(std::max(0.0, acc.strikeSlipMoment * invSup));
    out.currentBurialM = float(std::max(0.0, acc.currentBurialMoment * invSup));
    out.peakBurialM = float(std::max(double(out.currentBurialM), acc.peakBurialMoment * invSup));
    out.peakPressurePa = float(std::max(0.0, acc.peakPressureMoment * invSup));
    out.peakTempK = float(std::max(0.0, acc.peakTempMoment * invSup));
    out.cumulativeExhumationM = float(std::max(0.0, acc.exhumationMoment * invSup));
    out.volcanicEdificeM = float(std::max(0.0, acc.volcanicEdificeMoment * invSup));
    out.coastalRetreatM = float(std::max(0.0, acc.coastalRetreatMoment * invSup));
    out.erodedStrataTopM = float(std::max(0.0, acc.erodedStrataTopMoment * invSup));
    const double invArea = mesh.area[idx] > 0.0 ? (1.0 / mesh.area[idx]) : 0.0;
    unpackFabricMemory(acc, invSup, invArea, out);
    if (out.strataCount > 0) {
        syncFaciesFromStrata(out);
    } else {
        const double fSum = acc.faciesMoment[0] + acc.faciesMoment[1] + acc.faciesMoment[2]
            + acc.faciesMoment[3] + acc.faciesMoment[4];
        if (fSum > 0.0) {
            const double invF = 1.0 / fSum;
            out.facies = {
                float(acc.faciesMoment[0] * invF), float(acc.faciesMoment[1] * invF),
                float(acc.faciesMoment[2] * invF), float(acc.faciesMoment[3] * invF),
                float(acc.faciesMoment[4] * invF),
            };
        }
    }
    out.boundary = bestBnd;
    out.regime = bestReg;
    *outFinal = out;
}

} // namespace derivean::tectonics
