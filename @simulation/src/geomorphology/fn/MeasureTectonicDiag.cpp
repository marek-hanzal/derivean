#include "geomorphology/fn/MacroDiagnostics.hpp"

#include "astronomy/constant/Sky.hpp"
#include "petrology/constant/Crust.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace derivean::geomorphology {
namespace {

double pearsonWeighted(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& w) {
    if (x.size() < 3 || x.size() != y.size() || x.size() != w.size()) return 0.0;
    double wSum = 0.0, mx = 0.0, my = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        wSum += w[i];
        mx += w[i] * x[i];
        my += w[i] * y[i];
    }
    if (!(wSum > 0.0)) return 0.0;
    mx /= wSum;
    my /= wSum;
    double cov = 0.0, vx = 0.0, vy = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        const double dx = x[i] - mx;
        const double dy = y[i] - my;
        cov += w[i] * dx * dy;
        vx += w[i] * dx * dx;
        vy += w[i] * dy * dy;
    }
    return (vx > 0.0 && vy > 0.0) ? cov / std::sqrt(vx * vy) : 0.0;
}

double quantileSorted(std::vector<double>& v, double q) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    return v[size_t(std::clamp(q, 0.0, 1.0) * double(v.size() - 1))];
}

// Spherical-harmonic mantle temperature power spectrum: degree l = 1 vs l = 2..6.
void measureMantleSpectrum(const mantle::MantleState* mantle, TectonicCrustDiag& out) {
    if (!mantle || !mantle->basis || mantle->temp.empty()) return;
    const auto& b = *mantle->basis;
    std::vector<double> re, im;
    spectral::toSpectral(b, mantle->temp, re, im);
    double pTotal = 0.0, pL1 = 0.0, pL26 = 0.0;
    for (int k = 0; k < b.modes; ++k) {
        const int l = b.modeL[size_t(k)];
        if (l == 0) continue;
        const double mult = (b.modeM[size_t(k)] == 0) ? 1.0 : 2.0;
        const double p = mult * (re[size_t(k)] * re[size_t(k)] + im[size_t(k)] * im[size_t(k)]);
        pTotal += p;
        if (l == 1) pL1 += p;
        else if (l >= 2 && l <= 6) pL26 += p;
    }
    if (pTotal > 0.0) {
        out.mantlePowerL1Share = pL1 / pTotal;
        out.mantlePowerL2to6Share = pL26 / pTotal;
        out.mantleL1ToL26Ratio = pL26 > 0.0 ? pL1 / pL26 : 0.0;
    }
}

} // namespace

TectonicCrustDiag measureTectonicDiagnostics(const MacroDiagInput& input, bool hasOcean) {
    TectonicCrustDiag out{};
    if (!input.grid) return out;
    const grid::IcoGrid& g = *input.grid;
    const int n = g.cells;
    if (input.topography.elevation.size() != size_t(n)) return out;
    const bool oceanReady = hasOcean && input.ocean.oceanWet.size() == size_t(n);
    const bool hasVel = input.lid.velocity.size() == size_t(n);
    const bool hasStrain = input.lid.strainRate.size() == size_t(n);
    const bool hasDiv = input.lid.divergence.size() == size_t(n);
    const bool hasAge = input.crust.crustAge.size() == size_t(n);
    const bool hasMagma = input.crust.magmaticCrust.size() == size_t(n);

    measureMantleSpectrum(input.mantle, out);

    double totalArea = 0.0, u2Area = 0.0, deformArea = 0.0, totalStrainArea = 0.0;
    double divSq = 0.0, curlSq = 0.0;
    double contArea = 0.0, contFelSum = 0.0, contRhoSum = 0.0;
    double ocnArea = 0.0, ocnBasSum = 0.0, ocnRhoSum = 0.0;
    std::vector<std::pair<double, double>> strainCells;
    strainCells.reserve(size_t(n));
    std::vector<double> ocnAgesMyr, ocnSqrtAge, ocnRelElev, ocnW;
    std::vector<double> convElev, convRate, convW, loadElev, loadFel, loadW;
    loadElev.reserve(size_t(n));
    loadFel.reserve(size_t(n));
    loadW.reserve(size_t(n));

    for (int i = 0; i < n; ++i) {
        const size_t idx = size_t(i);
        const double a = g.area[idx];
        totalArea += a;
        const double rel = oceanReady ? double(input.topography.elevation[idx]) - input.ocean.seaLevel
                                      : double(input.topography.elevation[idx]);
        const double fKm = (!input.crust.felsic.empty() ? input.crust.felsic[idx] / a : 0.0) / 1000.0;
        const double bKm = (!input.crust.basalt.empty() ? input.crust.basalt[idx] / a : 0.0) / 1000.0;
        const double sKm = (!input.crust.sediment.empty() ? tectonics::sedimentVolume(input.crust, idx) / a : 0.0) / 1000.0;
        out.maxCellFelsicKm = std::max(out.maxCellFelsicKm, fKm);
        out.maxCellBasaltKm = std::max(out.maxCellBasaltKm, bKm);
        out.maxCellSedimentKm = std::max(out.maxCellSedimentKm, sKm);
        if (hasMagma) {
            const auto& m = input.crust.magmaticCrust[idx];
            const double mKm = (m.intrusion.volume + m.felsic.volume + m.lava.volume) / a / 1000.0;
            out.maxCellMagmaKm = std::max(out.maxCellMagmaKm, mKm);
        }
        const double crustKm = fKm + bKm;
        const double meanRho = crustKm > 1.0e-6
            ? (fKm * petrology::FelsicDensity + bKm * petrology::BasaltDensity) / crustKm
            : petrology::BasaltDensity;
        if (fKm >= 8.0) {
            contArea += a;
            contFelSum += a * fKm;
            contRhoSum += a * meanRho;
        } else {
            ocnArea += a;
            ocnBasSum += a * bKm;
            ocnRhoSum += a * meanRho;
            if (hasAge && bKm > 1.0) {
                const double ageMyr = double(input.crust.crustAge[idx]) / 1.0e6;
                ocnAgesMyr.push_back(ageMyr);
                if (oceanReady && input.ocean.oceanWet[idx] != 0) {
                    ocnSqrtAge.push_back(std::sqrt(std::max(0.0, ageMyr)));
                    ocnRelElev.push_back(rel);
                    ocnW.push_back(a);
                }
            }
        }
        loadElev.push_back(rel);
        loadFel.push_back(fKm);
        loadW.push_back(a);
        if (hasDiv) {
            const double dv = double(input.lid.divergence[idx]);
            out.maxLocalDivRatePerYr = std::max(out.maxLocalDivRatePerYr, std::abs(dv));
            if (!(oceanReady && input.ocean.oceanWet[idx] != 0)) {
                convElev.push_back(rel);
                convRate.push_back(-dv);
                convW.push_back(a);
            }
        }
        if (hasStrain) {
            const double sr = std::max(0.0, double(input.lid.strainRate[idx])) / astronomy::JulianYear;
            if (sr > 1.0e-15) deformArea += a;
            totalStrainArea += a * sr;
            strainCells.emplace_back(sr, a);
        }
        if (hasVel) {
            const double v = length(input.lid.velocity[idx]);
            u2Area += a * v * v;
            out.maxPlateSpeedCmYr = std::max(out.maxPlateSpeedCmYr, 100.0 * v);
            // Voronoi divergence & radial curl (Helmholtz toroidal/poloidal; Hager & O'Connell 1981).
            double divFlux = 0.0, curlFlux = 0.0;
            const geometry::Vec3 rHat = g.centre[idx];
            const uint8_t deg = g.degree[idx];
            for (uint8_t k = 0; k < deg; ++k) {
                const grid::IcoEdge& e = g.edges[size_t(g.cellEdges[idx][k])];
                const int j = g.neighbors[idx][k];
                const geometry::Vec3 vMid = (input.lid.velocity[idx] + input.lid.velocity[size_t(j)]) * 0.5;
                const geometry::Vec3 nOut = e.left == i ? e.normal : e.normal * -1.0;
                divFlux += dot(vMid, nOut) * e.length;
                curlFlux += dot(vMid, cross(rHat, nOut)) * e.length;
            }
            const double div = divFlux / a, curl = curlFlux / a;
            divSq += a * div * div;
            curlSq += a * curl * curl;
        }
    }

    if (totalArea > 0.0) {
        out.rmsPlateSpeedCmYr = 100.0 * std::sqrt(u2Area / totalArea);
        out.deformingAreaShare = deformArea / totalArea;
        out.contAreaShare = contArea / totalArea;
    }
    if (contArea > 0.0) {
        out.contMeanFelsicKm = contFelSum / contArea;
        out.contMeanDensityKgM3 = contRhoSum / contArea;
    }
    if (ocnArea > 0.0) {
        out.oceanMeanBasaltKm = ocnBasSum / ocnArea;
        out.oceanMeanDensityKgM3 = ocnRhoSum / ocnArea;
    }
    if (divSq > 0.0) out.toroidalPoloidalRatio = std::sqrt(curlSq / divSq);

    // Tackley (2000) plateness P1 = 1 - f_80 / 0.6 where f_80 is the area fraction carrying 80% of strain.
    if (totalStrainArea > 0.0 && totalArea > 0.0) {
        std::sort(strainCells.begin(), strainCells.end(), [](const auto& x, const auto& y) { return x.first > y.first; });
        double accStrain = 0.0, accArea = 0.0;
        const double target = 0.80 * totalStrainArea;
        for (const auto& [sr, a] : strainCells) {
            const double chunk = sr * a;
            if (accStrain + chunk >= target && chunk > 0.0) {
                accArea += a * (target - accStrain) / chunk;
                break;
            }
            accStrain += chunk;
            accArea += a;
        }
        const double f80 = accArea / totalArea;
        out.platenessP1 = std::clamp(1.0 - f80 / 0.60, 0.0, 1.0);
    }

    out.oceanAgeQ10Myr = quantileSorted(ocnAgesMyr, 0.10);
    out.oceanAgeMedianMyr = quantileSorted(ocnAgesMyr, 0.50);
    out.oceanAgeP95Myr = quantileSorted(ocnAgesMyr, 0.95);
    out.oceanAgeMaxMyr = quantileSorted(ocnAgesMyr, 1.00);
    out.oceanAgeDepthCorr = pearsonWeighted(ocnSqrtAge, ocnRelElev, ocnW);
    out.topoConvergenceCorr = pearsonWeighted(convElev, convRate, convW);
    out.topoLoadCorr = pearsonWeighted(loadElev, loadFel, loadW);
    out.rmsMantleSpeedCmYr = input.mantle ? 100.0 * input.mantle->rmsSpeed : 0.0;
    out.underthrustCount = int(input.tectonics.underthrust.size());
    out.ridgeMagmaKm3Yr = input.ridgeMagmaKm3Yr;
    out.arcMagmaKm3Yr = input.arcMagmaKm3Yr;
    out.plumeMagmaKm3Yr = input.plumeMagmaKm3Yr;
    out.activeVentCount = input.activeVentCount;
    out.dryVentCount = input.dryVentCount;
    out.seismicSiteCount = input.seismicSiteCount;
    out.lastForceError = input.lastForceError;
    out.lastSolveConverged = input.lastSolveConverged;
    return out;
}

} // namespace derivean::geomorphology
