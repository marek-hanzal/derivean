#include "geomorphology/fn/CascadeGlacial.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "geometry/fn/Metric.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <vector>

namespace derivean::geomorphology {
namespace {

template<typename Fn>
void runRows(int rows, core::Workers* workers, Fn&& body) {
    if (workers && workers->threads() > 0 && rows > 1) workers->parallelFor(rows, std::forward<Fn>(body), 1);
    else body(0, rows);
}

} // namespace

double milankovitchElaOffsetM(double ageYears) noexcept {
    return -380.0 * core::exact::cos((2.0 * std::numbers::pi) * (ageYears / 41000.0))
         - 240.0 * core::exact::cos((2.0 * std::numbers::pi) * (ageYears / 100000.0));
}

double estimateGroundTemperatureK(geometry::Vec3 unitDir, double elevAboveSeaM, double ageYears) noexcept {
    const double sLat = std::clamp(unitDir.z, -1.0, 1.0);
    return 298.0 - 44.0 * (sLat * sLat) - 0.0065 * std::max(0.0, elevAboveSeaM)
         + 0.0065 * milankovitchElaOffsetM(ageYears);
}

double freezeThawSortingIndex(double groundTempK, double iceThicknessM,
                              double waterDepthM, double poreMoisture) noexcept {
    // Strictly subaerial exposed ground with pore moisture in seasonal freeze-thaw band (Kessler & Werner 2003).
    if (waterDepthM > 0.05 || iceThicknessM >= 5.0
        || groundTempK >= 274.0 || groundTempK <= 248.0 || !(poreMoisture > 0.02)) {
        return 0.0;
    }
    const double dT = (groundTempK - 267.0) / 5.5;
    const double moist = std::clamp((poreMoisture - 0.02) / 0.18, 0.0, 1.0);
    return std::clamp(1.0 - iceThicknessM / 5.0, 0.0, 1.0) * moist * core::approx::exp(-0.5 * dT * dT);
}

namespace detail {

// Kessler & Werner (2003) permafrost freeze-thaw sorting: stone circles (< 5 deg) and downslope
// stone stripes (5..25 deg) via zero-sum pairwise clast/silt & frost-heave exchange strictly on
// exposed subaerial active-layer permafrost.
void applyPeriglacialPatternedGround(CascadeTile& tile, const CascadeBuildScratch& scratch, core::Workers* workers) {
    const int s = int(tile.stride());
    const size_t n = tile.nodeCount();
    const double rScale = tile.planetRadiusM / geometry::PlanetRadius;
    std::vector<double> ftIndex(n, 0.0), sortPot(n, 0.0);
    bool anyActive = false;
    for (size_t i = 0; i < n; ++i) {
        if (!(scratch.boundaryMask[i] > 0.0)) continue;
        const double marineDepth = (tile.hasWaterIdentity && tile.marineHeadM[i] > CascadeDryHeadM * 0.5
                                    && tile.marineHeadM[i] > tile.elevationM[i])
            ? (tile.marineHeadM[i] - tile.elevationM[i]) : 0.0;
        const double effWater = std::max(tile.waterDepthM[i], marineDepth);
        if (effWater > 0.05 || !(tile.sedimentM[i] > 0.05)) continue;
        const bool hasClimate = tile.hasStructuralForcing && tile.structural[i].valid;
        const double tempK = hasClimate
            ? tile.structural[i].groundTempK
            : estimateGroundTemperatureK(scratch.unitDirs[i], tile.elevationM[i] - tile.seaLevelM, tile.ageYears);
        const double moisture = hasClimate ? std::clamp(tile.structural[i].precipMYr, 0.0, 2.0) : 1.0;
        ftIndex[i] = freezeThawSortingIndex(tempK, tile.iceThicknessM[i], effWater, moisture);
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
                const geometry::Vec3 gVec = tX * ((tile.elevationM[iR] - tile.elevationM[iL]) / dx)
                                          + tZ * ((tile.elevationM[iU] - tile.elevationM[iD]) / dz);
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

} // namespace detail
} // namespace derivean::geomorphology
