#include "geomorphology/fn/CascadeGlacial.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "geomorphology/fn/CascadeRelief.hpp"
#include "geomorphology/fn/CascadeStability.hpp"
#include "physics/constant/Earth.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>
#include <vector>
namespace derivean::geomorphology {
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

// Kessler & Werner (2003) permafrost freeze-thaw sorting: stone circles (< 5 deg) and downslope
// stone stripes (5..25 deg) via zero-sum pairwise clast/silt & frost-heave exchange.
void applyPeriglacialPatternedGround(CascadeTile& tile, const CascadeBuildScratch& scratch, core::Workers* workers) {
    const int s = int(tile.stride());
    const size_t n = tile.nodeCount();
    const double rScale = tile.planetRadiusM / geometry::PlanetRadius;
    std::vector<double> ftIndex(n, 0.0), sortPot(n, 0.0);
    bool anyActive = false;
    for (size_t i = 0; i < n; ++i) {
        if (!(scratch.boundaryMask[i] > 0.0)) continue;
        ftIndex[i] = freezeThawSortingIndex(
            estimateGroundTemperatureK(scratch.unitDirs[i], tile.elevationM[i] - tile.seaLevelM, tile.ageYears),
            tile.iceThicknessM[i]);
        anyActive = anyActive || (ftIndex[i] > 0.05);
    }
    if (!anyActive) return;

    const geometry::Vec3 tileCenter = geometry::tileCenterUnit(tile.key);
    runRows(s, workers, [&](int z0, int z1) {
        for (int gz = z0; gz < z1; ++gz) {
            const int zm = std::max(0, gz - 1), zp = std::min(s - 1, gz + 1);
            for (int gx = 0; gx < s; ++gx) {
                const size_t i = size_t(gz * s + gx);
                if (!(ftIndex[i] > 0.05)) continue;
                const size_t iL = size_t(gz * s + std::max(0, gx - 1)), iR = size_t(gz * s + std::min(s - 1, gx + 1));
                const size_t iD = size_t(zm * s + gx), iU = size_t(zp * s + gx);
                const double dx = std::max(1.0e-3, geometry::distanceBetween(scratch.unitDirs[iL], scratch.unitDirs[iR]) * rScale);
                const double dz = std::max(1.0e-3, geometry::distanceBetween(scratch.unitDirs[iD], scratch.unitDirs[iU]) * rScale);
                const geometry::Vec3 tX = geometry::normalized(scratch.unitDirs[iR] - scratch.unitDirs[iL]);
                const geometry::Vec3 tZ = geometry::normalized(scratch.unitDirs[iU] - scratch.unitDirs[iD]);
                const geometry::Vec3 gVec = tX * ((tile.elevationM[iR] - tile.elevationM[iL]) / dx) + tZ * ((tile.elevationM[iU] - tile.elevationM[iD]) / dz);
                const double sl = geometry::length(gVec), wk = std::numbers::pi / std::max(2.0 * scratch.cellSpacingM[i], 1.0);
                const geometry::Vec3 relP = (scratch.unitDirs[i] - tileCenter) * tile.planetRadiusM;
                const geometry::Vec3 sDir = (sl > 1.0e-5) ? geometry::normalized(geometry::cross(scratch.unitDirs[i], gVec)) : tX;
                const double circle = core::approx::cos(wk * geometry::dot(relP, tX)) * core::approx::cos(wk * geometry::dot(relP, tZ));
                const double blend = std::clamp((sl - 0.08) / 0.14, 0.0, 1.0);
                sortPot[i] = ftIndex[i] * ((1.0 - blend) * circle + blend * core::approx::cos(wk * geometry::dot(relP, sDir)));
            }
        }
    });

    std::vector<double> sedDelta(n, 0.0);
    std::vector<std::array<double, 4>> lithDelta(n, std::array<double, 4>{});
    for (int gz = 1; gz + 1 < s; ++gz) for (int gx = 1; gx + 1 < s; ++gx) {
        const size_t i = size_t(gz * s + gx);
        const double wI = tile.nodeWeight[i], mI = scratch.boundaryMask[i];
        if (!(wI > 0.0) || !(mI > 0.0) || !(ftIndex[i] > 0.05)) continue;
        for (const size_t j : {i + 1u, i + size_t(s)}) {
            const double wJ = tile.nodeWeight[j], mJ = scratch.boundaryMask[j];
            if (!(wJ > 0.0) || !(mJ > 0.0) || !(ftIndex[j] > 0.05)) continue;
            const double diff = (sortPot[j] - sortPot[i]) * std::min(mI, mJ), wMin = std::min(wI, wJ), fl = 0.09 * diff;
            const double mv = (fl >= 0.0)
                ? std::min({fl, 0.45 * (1.0 - tile.lithology[i].shares[2]), 0.45 * tile.lithology[j].shares[2]})
                : -std::min({-fl, 0.45 * (1.0 - tile.lithology[j].shares[2]), 0.45 * tile.lithology[i].shares[2]});
            const size_t src = (mv >= 0.0) ? i : j;
            const double cSrc = std::max(1.0e-9, 1.0 - tile.lithology[src].shares[2]), fineVol = wMin * mv;
            lithDelta[i][2] += fineVol / wI; lithDelta[j][2] -= fineVol / wJ;
            for (size_t c : {size_t(0), size_t(1), size_t(3)}) {
                const double share = tile.lithology[src].shares[c] / cSrc;
                lithDelta[i][c] -= (fineVol * share) / wI; lithDelta[j][c] += (fineVol * share) / wJ;
            }
            const double minSed = std::min(tile.sedimentM[i], tile.sedimentM[j]);
            const double sedVol = wMin * (0.22 * diff * minSed / (1.0 + 0.1 * minSed));
            sedDelta[i] -= sedVol / wI; sedDelta[j] += sedVol / wJ;
        }
    }
    for (size_t i = 0; i < n; ++i) if (scratch.boundaryMask[i] > 0.0) {
        tile.sedimentM[i] = std::max(0.0, tile.sedimentM[i] + sedDelta[i]);
        double lSum = 0.0;
        for (size_t c = 0; c < 4u; ++c) { tile.lithology[i].shares[c] = std::max(0.0, tile.lithology[i].shares[c] + lithDelta[i][c]); lSum += tile.lithology[i].shares[c]; }
        if (lSum > 1.0e-15) for (double& sh : tile.lithology[i].shares) sh /= lSum;
        tile.elevationM[i] = tile.bedrockM[i] + tile.sedimentM[i] + tile.iceThicknessM[i];
    }
}
} // namespace

double milankovitchElaOffsetM(double ageYears) noexcept {
    return -380.0 * core::exact::cos((2.0 * std::numbers::pi) * (ageYears / 41000.0)) - 240.0 * core::exact::cos((2.0 * std::numbers::pi) * (ageYears / 100000.0));
}
double estimateGroundTemperatureK(geometry::Vec3 unitDir, double elevAboveSeaM, double ageYears) noexcept {
    const double sLat = std::clamp(unitDir.z, -1.0, 1.0);
    return 298.0 - 44.0 * (sLat * sLat) - 0.0065 * std::max(0.0, elevAboveSeaM) + 0.0065 * milankovitchElaOffsetM(ageYears);
}
double freezeThawSortingIndex(double groundTempK, double iceThicknessM) noexcept {
    if (iceThicknessM >= 5.0 || groundTempK >= 274.0 || groundTempK <= 248.0) return 0.0;
    const double dT = (groundTempK - 267.0) / 5.5;
    return std::clamp(1.0 - iceThicknessM / 5.0, 0.0, 1.0) * core::approx::exp(-0.5 * dT * dT);
}

namespace detail {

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
        for (size_t i = 0; i < n; ++i) { surf[i] = tile.bedrockM[i] + tile.sedimentM[i] + tile.iceThicknessM[i]; qIce[i] = tile.iceThicknessM[i] * std::max(tile.nodeWeight[i], 1.0e-12); }
        std::vector<uint32_t> order(n);
        std::iota(order.begin(), order.end(), 0u);
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return (surf[a] != surf[b]) ? (surf[a] > surf[b]) : (a < b); });
        const double amp = options.glacialReliefM * (tile.tier == CascadeTier::Region ? 1.0 : (tile.tier == CascadeTier::Local ? 0.55 : 0.35));
        for (uint32_t i : order) {
            const double hIce = tile.iceThicknessM[i], m = scratch.boundaryMask[i];
            if (!(hIce > 1.0)) continue;
            const int gx = int(i) % s, gz = int(i) / s;
            int bestJ = -1, validNb = 0;
            double bestSlope = 0.0, sumBedDiff = 0.0;
            bool touchesWall = false;
            for (int k = 0; k < 8; ++k) {
                const int ji = nbIndex(gx, gz, k, s);
                if (ji < 0) continue;
                const size_t j = size_t(ji);
                const double sl = (surf[i] - surf[j]) / std::max(1.0e-3, geometry::distanceBetween(scratch.unitDirs[i], scratch.unitDirs[j]) * rScale);
                if (sl > bestSlope) { bestSlope = sl; bestJ = ji; }
                sumBedDiff += (tile.bedrockM[j] - tile.bedrockM[i]);
                ++validNb;
                touchesWall = touchesWall || (tile.iceThicknessM[j] < 0.25 * hIce);
            }
            if (bestJ >= 0) qIce[size_t(bestJ)] += qIce[i];
            if (!(m > 0.0)) continue;
            const double tauB = std::min(BasalYieldStressPa, IceDensity * physics::Gravity * hIce * std::max(bestSlope, 0.015));
            const double hRatio = std::min(2.5, hIce / 180.0);
            const double qScale = core::approx::pow(std::max(0.25, qIce[i] / std::max(tile.nodeWeight[i] * 260.0, 1.0e-12)), 0.40);
            const double uNorm = std::min(4.0, (WeertmanCoeff * tauB * tauB / 100.0) * hRatio * qScale);
            double cut = m * amp * std::min(2.0, lithologyErodibility(tile.lithology[i]) * 1.4) * (uNorm * uNorm);
            if (validNb > 0 && (sumBedDiff / double(validNb)) > 2.0 && hIce > 15.0) cut += m * 0.25 * amp * hRatio;
            cut = std::min(cut, std::max(4.0, 0.85 * hIce));
            bedCut[i] = cut;
            const double wI = std::max(tile.nodeWeight[i], 1.0e-12), tillIn = qTill[i] + wI * cut;
            const bool atTerm = (bestJ < 0 || tile.iceThicknessM[size_t(bestJ)] < 0.35 * hIce || bestSlope < 0.02);
            const double depFrac = atTerm ? 0.65 : (touchesWall ? 0.28 : (bestSlope < 0.04 ? 0.22 : 0.08));
            moraineDep[i] += (tillIn * depFrac) / wI;
            if (bestJ >= 0 && scratch.boundaryMask[size_t(bestJ)] > 0.0) qTill[size_t(bestJ)] += tillIn * (1.0 - depFrac);
            else moraineDep[i] += (tillIn * (1.0 - depFrac)) / wI;
        }
        for (size_t i = 0; i < n; ++i) if (scratch.boundaryMask[i] > 0.0) {
            tile.bedrockM[i] -= bedCut[i];
            tile.sedimentM[i] = std::max(0.0, tile.sedimentM[i] + moraineDep[i]);
        }
        std::vector<double> nextBed(n), nextSed(n);
        for (int pass = 0; pass < 4; ++pass) {
            nextBed = tile.bedrockM; nextSed = tile.sedimentM;
            for (int gz = 1; gz + 1 < s; ++gz) for (int gx = 1; gx + 1 < s; ++gx) {
                const size_t i = size_t(gz * s + gx);
                const double m = scratch.boundaryMask[i], hI = tile.iceThicknessM[i];
                if (!(m > 0.0) || !(hI > 150.0)) continue;
                double minNb = tile.bedrockM[i], sumSed = tile.sedimentM[i], cnt = 1.0;
                for (int k = 0; k < 8; ++k) {
                    const int ji = nbIndex(gx, gz, k, s);
                    if (ji >= 0 && tile.iceThicknessM[size_t(ji)] > 150.0 && std::abs(tile.bedrockM[size_t(ji)] - tile.bedrockM[i]) < 0.45 * hI) {
                        minNb = std::min(minNb, tile.bedrockM[size_t(ji)]); sumSed += tile.sedimentM[size_t(ji)]; cnt += 1.0;
                    }
                }
                if (minNb < tile.bedrockM[i]) nextBed[i] = tile.bedrockM[i] + 0.65 * m * (minNb - tile.bedrockM[i]);
                nextSed[i] = tile.sedimentM[i] + 0.65 * m * ((sumSed / cnt) - tile.sedimentM[i]);
            }
            tile.bedrockM.swap(nextBed); tile.sedimentM.swap(nextSed);
        }
        for (size_t i = 0; i < n; ++i) tile.elevationM[i] = tile.bedrockM[i] + tile.sedimentM[i] + tile.iceThicknessM[i];
        if (!scratch.hasExplicitStabilityNode) (void)applyCulmannStabilityAndScree(tile, scratch, 6u, 0.35, workers);
    }
    applyPeriglacialPatternedGround(tile, scratch, workers);
}

} // namespace detail
} // namespace derivean::geomorphology
