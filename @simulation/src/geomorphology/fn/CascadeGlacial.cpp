#include "geomorphology/fn/CascadeGlacial.hpp"
#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/Metric.hpp"
#include "geomorphology/fn/CascadeRelief.hpp"
#include "geomorphology/fn/CascadeStability.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>

namespace derivean::geomorphology::detail {
namespace {

constexpr double IceDensity = 917.0, BasalYieldStressPa = 100.0e3, WeertmanCoeff = 1.0e-8;
constexpr double SnowShedSlopeTan = 0.83909963; // tan(40 deg) headwall avalanching (Gruber 2007)
constexpr std::array<int, 8> Dx{-1, 0, 1, -1, 1, -1, 0, 1}, Dz{-1, -1, -1, 0, 0, 1, 1, 1}, Opp{7, 6, 5, 4, 3, 2, 1, 0};

template<typename Fn>
void runRows(int rows, core::Workers* workers, Fn&& body) {
    if (workers && workers->threads() > 0 && rows > 1) workers->parallelFor(rows, std::forward<Fn>(body), 1);
    else body(0, rows);
}

inline int nbIndex(int gx, int gz, int k, int s) noexcept {
    const int nx = gx + Dx[size_t(k)], nz = gz + Dz[size_t(k)];
    return (nx >= 0 && nx < s && nz >= 0 && nz < s) ? (nz * s + nx) : -1;
}

void shedSteepHeadwallSnow(CascadeTile& tile, const CascadeBuildScratch& scratch, core::Workers* workers) {
    const int s = int(tile.stride());
    const double rScale = tile.planetRadiusM / geometry::PlanetRadius;
    std::vector<std::array<double, 8>> flux(tile.nodeCount());
    for (int iter = 0; iter < 6; ++iter) {
        runRows(s, workers, [&](int z0, int z1) {
            for (int gz = z0; gz < z1; ++gz) for (int gx = 0; gx < s; ++gx) {
                const size_t i = size_t(gz * s + gx);
                flux[i].fill(0.0);
                const double m = scratch.boundaryMask[i], w = tile.nodeWeight[i], h = tile.iceThicknessM[i];
                if (!(m > 0.0) || !(w > 0.0) || !(h > 0.25)) continue;
                const double zI = tile.bedrockM[i] + tile.sedimentM[i];
                std::array<double, 8> ex{};
                double sumEx = 0.0, maxEx = 0.0;
                for (int k = 0; k < 8; ++k) {
                    const int ji = nbIndex(gx, gz, k, s);
                    if (ji < 0 || !(scratch.boundaryMask[size_t(ji)] > 0.0) || !(tile.nodeWeight[size_t(ji)] > 0.0)) continue;
                    const size_t j = size_t(ji);
                    const double d = std::max(1.0e-3, geometry::distanceBetween(scratch.unitDirs[i], scratch.unitDirs[j]) * rScale);
                    const double e = (zI - (tile.bedrockM[j] + tile.sedimentM[j])) / d - SnowShedSlopeTan;
                    if (e > 0.0) { ex[size_t(k)] = e; sumEx += e; maxEx = std::max(maxEx, e); }
                }
                if (!(sumEx > 0.0)) continue;
                const double sc = (w * h * std::min(0.55, 0.45 * maxEx / (0.35 + maxEx)) * m) / sumEx;
                for (int k = 0; k < 8; ++k) if (ex[size_t(k)] > 0.0) flux[i][size_t(k)] = sc * ex[size_t(k)];
            }
        });
        runRows(s, workers, [&](int z0, int z1) {
            for (int gz = z0; gz < z1; ++gz) for (int gx = 0; gx < s; ++gx) {
                const size_t i = size_t(gz * s + gx);
                const double w = tile.nodeWeight[i];
                if (!(scratch.boundaryMask[i] > 0.0) || !(w > 0.0)) continue;
                double netV = 0.0;
                for (int k = 0; k < 8; ++k) {
                    netV -= flux[i][size_t(k)];
                    const int ji = nbIndex(gx, gz, k, s);
                    if (ji >= 0) netV += flux[size_t(ji)][size_t(Opp[size_t(k)])];
                }
                tile.iceThicknessM[i] = std::max(0.0, tile.iceThicknessM[i] + netV / w);
            }
        });
    }
}

} // namespace

void runCascadeGlacialPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* workers) {
    const int s = int(tile.stride());
    const size_t n = tile.nodeCount();
    const double rScale = tile.planetRadiusM / geometry::PlanetRadius;
    double maxIce = 0.0;
    for (size_t i = 0; i < n; ++i) maxIce = std::max(maxIce, tile.iceThicknessM[i]);
    if (maxIce > 0.5) {
        shedSteepHeadwallSnow(tile, scratch, workers);
        std::vector<double> surf(n), qIce(n), qTill(n, 0.0), bedCut(n, 0.0), moraineDep(n, 0.0);
        for (size_t i = 0; i < n; ++i) {
            surf[i] = tile.bedrockM[i] + tile.sedimentM[i] + tile.iceThicknessM[i];
            qIce[i] = tile.iceThicknessM[i] * std::max(tile.nodeWeight[i], 1.0e-12);
        }
        std::vector<uint32_t> order(n);
        std::iota(order.begin(), order.end(), 0u);
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return (surf[a] != surf[b]) ? (surf[a] > surf[b]) : (a < b); });
        const double amp = options.glacialReliefM * (tile.tier == CascadeTier::Region ? 1.0 : (tile.tier == CascadeTier::Local ? 0.55 : 0.35));
        for (uint32_t i : order) {
            const double hIce = tile.iceThicknessM[i], m = scratch.boundaryMask[i];
            const double wI = std::max(tile.nodeWeight[i], 1.0e-12);
            if (!(hIce > 1.0)) {
                // Retain and deposit all glacial till reaching an ice-free terminus foreland cell.
                if (qTill[i] > 0.0 && m > 0.0 && tile.nodeWeight[i] > 0.0) {
                    moraineDep[i] += qTill[i] / wI;
                    qTill[i] = 0.0;
                }
                continue;
            }
            const int gx = int(i) % s, gz = int(i) / s;
            int bestJ = -1, bestValleyJ = -1, validNb = 0;
            double bestSlope = 0.0, bestValleySlope = 0.0, sumBedDiff = 0.0;
            bool touchesWall = false;
            const double bedI = tile.bedrockM[i] + tile.sedimentM[i];
            for (int k = 0; k < 8; ++k) {
                const int ji = nbIndex(gx, gz, k, s);
                if (ji < 0) continue;
                const size_t j = size_t(ji);
                const double dist = std::max(1.0e-3, geometry::distanceBetween(scratch.unitDirs[i], scratch.unitDirs[j]) * rScale);
                const double sl = (surf[i] - surf[j]) / dist;
                if (sl > bestSlope) { bestSlope = sl; bestJ = ji; }
                const double bedJ = tile.bedrockM[j] + tile.sedimentM[j];
                // Valley glaciers follow descending trough bed/surface rather than spilling uphill over valley walls.
                if (bedJ <= bedI + 0.15 * hIce && sl > bestValleySlope) { bestValleySlope = sl; bestValleyJ = ji; }
                sumBedDiff += (tile.bedrockM[j] - tile.bedrockM[i]);
                ++validNb;
                touchesWall = touchesWall || (tile.iceThicknessM[j] < 0.25 * hIce);
            }
            if (bestValleyJ >= 0) { bestJ = bestValleyJ; bestSlope = bestValleySlope; }
            if (bestJ >= 0) qIce[size_t(bestJ)] += qIce[i];
            if (!(m > 0.0)) continue;
            // Hallet (1979) / MacGregor et al. (2000): trunk thickness & discharge control sliding abrasion u_s^2.
            const double tauB = std::min(BasalYieldStressPa, IceDensity * physics::Gravity * hIce * std::max(bestSlope, 0.015));
            const double hRatio = std::min(2.5, hIce / 180.0);
            const double qScale = std::min(1.6, core::approx::pow(std::max(0.25, qIce[i] / std::max(tile.nodeWeight[i] * 260.0, 1.0e-12)), 0.35));
            const double uNorm = std::min(3.6, (WeertmanCoeff * tauB * tauB / 100.0) * hRatio * qScale);
            double cut = 0.55 * m * amp * std::min(2.0, lithologyErodibility(tile.lithology[i]) * 1.4) * (uNorm * uNorm);
            if (validNb > 0 && (sumBedDiff / double(validNb)) > 2.0 && hIce > 15.0) cut += 0.15 * m * amp * hRatio;
            cut = std::min(cut, std::min(55.0, 0.45 * hIce));
            bedCut[i] = cut;
            const double tillIn = qTill[i] + wI * cut;
            const bool atTerm = (bestJ < 0 || tile.iceThicknessM[size_t(bestJ)] < 0.35 * hIce || bestSlope < 0.015);
            const double depFrac = atTerm ? 0.65 : ((touchesWall && hIce < 160.0) ? 0.25 : (bestSlope < 0.03 ? 0.08 : 0.02));
            moraineDep[i] += (tillIn * depFrac) / wI;
            if (bestJ >= 0 && scratch.boundaryMask[size_t(bestJ)] > 0.0) qTill[size_t(bestJ)] += tillIn * (1.0 - depFrac);
            else moraineDep[i] += (tillIn * (1.0 - depFrac)) / wI;
        }
        for (size_t i = 0; i < n; ++i) if (scratch.boundaryMask[i] > 0.0) {
            tile.bedrockM[i] -= bedCut[i];
            tile.sedimentM[i] = std::max(0.0, tile.sedimentM[i] + moraineDep[i]);
        }
        // Conservative U-trough floor widening (Harbor 1992): thick trunk ice abrades high trough
        // flanks and sweeps uneven subglacial till toward the trunk floor / lateral & terminal moraines.
        if (!scratch.hasExplicitStabilityNode) (void)applyCulmannStabilityAndScree(tile, scratch, 6u, 0.35, workers);
        std::vector<double> nextBed(n), nextSed(n);
        const double trunkIceThresh = std::max(180.0, 0.58 * maxIce);
        double marginWeightSum = 0.0;
        std::vector<uint8_t> isMoraineBench(n, 0u);
        for (size_t i = 0; i < n; ++i) {
            if (scratch.boundaryMask[i] > 0.0 && tile.nodeWeight[i] > 0.0 && tile.iceThicknessM[i] <= trunkIceThresh) {
                const int gx = int(i) % s, gz = int(i) / s;
                bool nearIce = (tile.iceThicknessM[i] > 1.0);
                double maxLocalSlope = 0.0;
                const double zI = tile.bedrockM[i] + tile.sedimentM[i];
                for (int k = 0; k < 8; ++k) {
                    const int ji = nbIndex(gx, gz, k, s);
                    if (ji < 0) continue;
                    if (tile.iceThicknessM[size_t(ji)] > 10.0) nearIce = true;
                    const double d = std::max(1.0e-3, geometry::distanceBetween(scratch.unitDirs[i], scratch.unitDirs[size_t(ji)]) * rScale);
                    maxLocalSlope = std::max(maxLocalSlope, std::abs(zI - (tile.bedrockM[size_t(ji)] + tile.sedimentM[size_t(ji)])) / d);
                }
                if (nearIce && maxLocalSlope < 0.55) {
                    isMoraineBench[i] = 1u;
                    marginWeightSum += tile.nodeWeight[i] * scratch.boundaryMask[i];
                }
            }
        }
        double widenVol = 0.0;
        for (int pass = 0; pass < 4; ++pass) {
            nextBed = tile.bedrockM; nextSed = tile.sedimentM;
            for (int gz = 1; gz + 1 < s; ++gz) for (int gx = 1; gx + 1 < s; ++gx) {
                const size_t i = size_t(gz * s + gx);
                const double m = scratch.boundaryMask[i], hI = tile.iceThicknessM[i];
                if (!(m > 0.0) || !(hI > trunkIceThresh)) continue;
                const double zSubI = tile.bedrockM[i] + tile.sedimentM[i];
                double minSub = zSubI;
                for (int k = 0; k < 8; ++k) {
                    const int ji = nbIndex(gx, gz, k, s);
                    if (ji >= 0 && tile.iceThicknessM[size_t(ji)] > trunkIceThresh) {
                        const double zSubJ = tile.bedrockM[size_t(ji)] + tile.sedimentM[size_t(ji)];
                        if (std::abs(zSubJ - zSubI) < 0.45 * hI) minSub = std::min(minSub, zSubJ);
                    }
                }
                if (minSub < zSubI) {
                    const double cutTotal = 0.65 * m * (zSubI - minSub);
                    const double cutSed = std::min(tile.sedimentM[i], cutTotal);
                    const double cutBed = cutTotal - cutSed;
                    nextSed[i] = tile.sedimentM[i] - cutSed;
                    nextBed[i] = tile.bedrockM[i] - cutBed;
                    widenVol += tile.nodeWeight[i] * cutTotal;
                }
            }
            tile.bedrockM.swap(nextBed); tile.sedimentM.swap(nextSed);
        }
        if (widenVol > 0.0 && marginWeightSum > 1.0e-30) {
            const double depM = widenVol / marginWeightSum;
            for (size_t i = 0; i < n; ++i) {
                if (isMoraineBench[i] != 0u) tile.sedimentM[i] += scratch.boundaryMask[i] * depM;
            }
        }
        for (size_t i = 0; i < n; ++i) tile.elevationM[i] = tile.bedrockM[i] + tile.sedimentM[i] + tile.iceThicknessM[i];
    }
    applyPeriglacialPatternedGround(tile, scratch, workers);
}

} // namespace derivean::geomorphology::detail
