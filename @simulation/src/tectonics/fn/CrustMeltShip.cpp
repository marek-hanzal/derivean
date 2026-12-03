#include "tectonics/fn/CrustTransportInternal.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

double shipExtensiveFaces(const OutgoingFaces& out, const CrustTransportGeometry::Face* faces,
                          const int32_t* nbrs, const CellStencil* stencils, uint8_t deg,
                          double st, double m, double sx, double sy, double low, double high,
                          bool isFelsic, double* paidOut) {
    double proposed[6];
    double total = 0.0;
    if (low == high) {
        for (int o = 0; o < out.count; ++o) {
            const double p = st * out.frac[o];
            proposed[o] = p;
            total += p;
        }
    } else {
        double lim = 1.0;
        const double hiDiff = high - m;
        const double loDiff = low - m;
        for (int k = 0; k < deg; ++k) {
            const double delta = sx * faces[k].centre.x + sy * faces[k].centre.y;
            if (delta * lim > hiDiff) {
                lim = hiDiff / delta;
                if (lim == 0.0) break;
            } else if (delta * lim < loDiff) {
                lim = loDiff / delta;
                if (lim == 0.0) break;
            }
        }
        const double gradNormSq = sx * sx + sy * sy;
        for (int o = 0; o < out.count; ++o) {
            const double change = lim * (sx * out.x[o] + sy * out.y[o]);
            const double bounded = std::clamp(change, loDiff, hiDiff);
            double faceDens = std::max(0.0, m + bounded);
            // Restrict compressive CICSAM foot-sharpening strictly to the outer abyssal toe
            // (m < 1.5 km meeting < 200 m pure oceanic seafloor; Barth & Jespersen 1989; Ubbink & Issa 1999).
            if (isFelsic && gradNormSq > 0.0 && low < 200.0 && m < 1'500.0 && high > 1'500.0) {
                const double recv = stencils[std::size_t(nbrs[out.face[o]])].v[Felsic];
                const double upw = std::clamp(2.0 * m - recv, low, high);
                const double span = recv - upw;
                if (std::abs(span) > 1.0e-6) {
                    const double phiC = (m - upw) / span;
                    if (phiC > 0.0 && phiC < 1.0) {
                        const double cfl = std::clamp(out.sweptFraction, 1.0e-4, 1.0);
                        const double phiHC = std::min(1.0, phiC / cfl);
                        const double phiUQ = std::min(phiHC, (8.0 * cfl * phiC + (1.0 - cfl) * (6.0 * phiC + 3.0)) * 0.125);
                        const double phiF = std::clamp(phiUQ, phiC, 1.0);
                        const double uqDens = upw + phiF * span;
                        const double fLo = std::min(m, recv);
                        const double fHi = std::max(m, recv);
                        const double toeWeight = std::clamp((1'500.0 - m) / 1'300.0, 0.0, 1.0);
                        faceDens = ctFlerp(faceDens, std::clamp(uqDens, fLo, fHi), toeWeight);
                    }
                }
            }
            const double p = std::max(0.0, faceDens * out.area[o]);
            proposed[o] = p;
            total += p;
        }
    }
    const double uniform = st * out.sweptFraction;
    const double maxShip = std::max(uniform, st - low * out.unsweptArea);
    const double minShip = std::min(uniform, st - high * out.unsweptArea);
    double corr = 1.0;
    if (total > maxShip) corr = (maxShip - uniform) / (total - uniform);
    else if (total < minShip) corr = (uniform - minShip) / (uniform - total);
    double remStock = st;
    for (int o = 0; o < out.count; ++o) {
        const double amount = corr == 1.0 ? proposed[o] : ctFlerp(st * out.frac[o], proposed[o], corr);
        const double paid = std::min(amount, remStock);
        paidOut[o] = paid;
        remStock -= paid;
    }
    return remStock;
}

void shipMeltColumn(std::size_t idx, const OutgoingFaces& out,
                    const CrustTransportGeometry::Face* faces, const int32_t* nbrs,
                    uint8_t deg, CrustTransportWorkspace& ws) {
    if (!ws.cellHasMelt[idx]) {
        for (int o = 0; o < out.count; ++o) ws.edgeHasMelt[std::size_t(out.edge[o])] = 0;
        return;
    }
    const ColumnMelt& meltCol = ws.stateMelt[idx];
    ColumnMelt remM = meltCol;
    remM.volume = {};
    ColumnMelt outMelt[6]{};
    const auto& md = ws.meltDens[idx];
    double mSx[3]{}, mSy[3]{}, mLo[3]{md[0], md[1], md[2]}, mHi[3]{md[0], md[1], md[2]};
    for (int k = 0; k < deg; ++k) {
        const auto& adjM = ws.meltDens[std::size_t(nbrs[k])];
        const double wx = faces[k].weight.x, wy = faces[k].weight.y;
        for (std::size_t m = 0; m < 3; ++m) {
            const double a = adjM[m];
            const double d = a - md[m];
            mSx[m] = std::fma(d, wx, mSx[m]);
            mSy[m] = std::fma(d, wy, mSy[m]);
            mLo[m] = std::min(mLo[m], a);
            mHi[m] = std::max(mHi[m], a);
        }
    }
    for (std::size_t m = 0; m < 3; ++m) {
        const double donorMelt = meltCol.volume[m];
        if (donorMelt <= 0.0) continue;
        double paidBuf[6]{};
        remM.volume[m] = shipExtensiveFaces(out, faces, nbrs, ws.stencil.data(), deg,
                                            donorMelt, md[m], mSx[m], mSy[m], mLo[m], mHi[m], false, paidBuf);
        for (int o = 0; o < out.count; ++o) outMelt[o].volume[m] = paidBuf[o];
        const double invMelt = 1.0 / donorMelt;
        int lastOut = -1;
        for (int o = 0; o < out.count; ++o) {
            const double pm = outMelt[o].volume[m];
            if (pm <= 0.0) continue;
            lastOut = o;
            const double frac = std::min(1.0, pm * invMelt);
            const double ePart = std::min(remM.enthalpy[m], meltCol.enthalpy[m] * frac);
            const double wPart = std::min(remM.water[m], meltCol.water[m] * frac);
            const double cPart = std::min(remM.carbonMol[m], meltCol.carbonMol[m] * frac);
            outMelt[o].enthalpy[m] = ePart;
            outMelt[o].water[m] = wPart;
            outMelt[o].carbonMol[m] = cPart;
            remM.enthalpy[m] -= ePart;
            remM.water[m] -= wPart;
            remM.carbonMol[m] -= cPart;
        }
        // Flush any 1-ULP enthalpy/water/carbon remainder when 100% of melt volume evacuated.
        if (remM.volume[m] == 0.0 && lastOut >= 0) {
            outMelt[lastOut].enthalpy[m] += remM.enthalpy[m];
            outMelt[lastOut].water[m] += remM.water[m];
            outMelt[lastOut].carbonMol[m] += remM.carbonMol[m];
            remM.enthalpy[m] = 0.0;
            remM.water[m] = 0.0;
            remM.carbonMol[m] = 0.0;
        }
    }
    ws.remMelt[idx] = remM;
    for (int o = 0; o < out.count; ++o) {
        const std::size_t eIdx = std::size_t(out.edge[o]);
        const bool shipped = outMelt[o].volume[0] > 0.0 || outMelt[o].volume[1] > 0.0 || outMelt[o].volume[2] > 0.0;
        ws.edgeHasMelt[eIdx] = shipped ? 1 : 0;
        if (shipped) ws.shippedMelt[eIdx] = outMelt[o];
    }
}

} // namespace derivean::tectonics
