#include "geomorphology/fn/CascadeRelief.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "geomorphology/fn/CascadeStability.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <vector>

namespace derivean::geomorphology {
namespace {

// Relative bedrock erodibility K_rel by lithology channel (Sklar & Dietrich 2001;
// Stock & Montgomery 1999): [0] granite/quartzite, [1] basalt, [2] weak shale/sediment, [3] metamorphic.
constexpr std::array<double, 4> ChannelErodibility{0.25, 0.35, 3.20, 0.40};

template<typename Fn>
void runRows(int rows, core::Workers* workers, Fn&& body) {
    if (workers && workers->threads() > 0 && rows > 1) workers->parallelFor(rows, std::forward<Fn>(body), 1);
    else body(0, rows);
}

inline double tierScale(CascadeTier tier) noexcept {
    return (tier == CascadeTier::Region) ? 1.0 : ((tier == CascadeTier::Local) ? 0.45 : 0.25);
}

} // namespace

double lithologyErodibility(const CascadeLithology& lith) noexcept {
    double sum = 0.0;
    for (double sh : lith.shares) sum += std::max(0.0, sh);
    if (!(sum > 1.0e-15)) return 1.0;
    double k = 0.0;
    const double inv = 1.0 / sum;
    for (size_t c = 0; c < 4u; ++c) k += (std::max(0.0, lith.shares[c]) * inv) * ChannelErodibility[c];
    return k;
}

double streamPowerIncisionFactor(double dischargeM3Yr, double slope,
                                 const CascadeLithology& lith) noexcept {
    if (!(dischargeM3Yr > 0.0) || !(slope > 0.0)) return 0.0;
    return lithologyErodibility(lith) * core::approx::pow(std::max(0.0, dischargeM3Yr * 1.0e-7), 0.45) * slope;
}

namespace detail {

void runCascadeReliefPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                          const CascadeBuildOptions& options, core::Workers* workers) {
    if (tile.hasStructuralForcing) {
        applyStructuralTectonicRelief(tile, scratch, options, workers);
        if (!scratch.hasExplicitStabilityNode) runCascadeStabilityPass(tile, scratch, options, workers);
        return;
    }
    const uint32_t s = tile.stride();
    const size_t n = tile.nodeCount();
    const double radiusScale = tile.planetRadiusM / geometry::PlanetRadius;
    const double amp = options.reliefAmplitudeM * tierScale(tile.tier);

    // 1. Authoritative parent elevation gradient, Laplacian curvature, and directional coherence.
    std::vector<double> z0(n, 0.0), slope0(n, 0.0), lap0(n, 0.0), coherence(n, 0.0);
    std::vector<geometry::Vec3> grad3(n);
    for (size_t i = 0; i < n; ++i) z0[i] = tile.bedrockM[i] + tile.sedimentM[i];

    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            const int zL = std::max(0, gz - 1), zH = std::min(int(s) - 1, gz + 1);
            for (int gx = 0; gx < int(s); ++gx) {
                const int xL = std::max(0, gx - 1), xH = std::min(int(s) - 1, gx + 1);
                const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                const size_t iL = size_t(gz) * size_t(s) + size_t(xL), iR = size_t(gz) * size_t(s) + size_t(xH);
                const size_t iD = size_t(zL) * size_t(s) + size_t(gx), iU = size_t(zH) * size_t(s) + size_t(gx);
                const double dx = std::max(1.0e-3, geometry::distanceBetween(scratch.unitDirs[iL], scratch.unitDirs[iR]) * radiusScale);
                const double dz = std::max(1.0e-3, geometry::distanceBetween(scratch.unitDirs[iD], scratch.unitDirs[iU]) * radiusScale);
                const geometry::Vec3 tX = geometry::normalized(scratch.unitDirs[iR] - scratch.unitDirs[iL]);
                const geometry::Vec3 tZ = geometry::normalized(scratch.unitDirs[iU] - scratch.unitDirs[iD]);
                grad3[i] = tX * ((z0[iR] - z0[iL]) / dx) + tZ * ((z0[iU] - z0[iD]) / dz);
                slope0[i] = geometry::length(grad3[i]);
                lap0[i] = 0.25 * (z0[iL] + z0[iR] + z0[iD] + z0[iU]) - z0[i];
            }
        }
    });

    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            for (int gx = 0; gx < int(s); ++gx) {
                const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                geometry::Vec3 sumG{};
                double sumMag = 0.0;
                for (int dz = -1; dz <= 1; ++dz) {
                    const int nz = std::clamp(gz + dz, 0, int(s) - 1);
                    for (int dx = -1; dx <= 1; ++dx) {
                        const size_t j = size_t(nz) * size_t(s) + size_t(std::clamp(gx + dx, 0, int(s) - 1));
                        sumG = sumG + grad3[j];
                        sumMag += slope0[j];
                    }
                }
                coherence[i] = (sumMag > 1.0e-9) ? std::clamp(geometry::length(sumG) / sumMag, 0.0, 1.0) : 0.0;
            }
        }
    });

    // 2. Deterministic sequential tile-wide relief and range-front statistics (bit-exact 1-vs-N).
    double minZ = 1.0e30, maxZ = -1.0e30, sumSlope = 0.0, sumCohSteep = 0.0;
    double sumW = 0.0, sumSteepW = 0.0, sumStepM = 0.0, basinFootW = 0.0;
    geometry::Vec3 meanGrad{}, scarpCenter{};
    for (size_t i = 0; i < n; ++i) {
        const double w = tile.nodeWeight[i];
        if (!(w > 0.0)) continue;
        minZ = std::min(minZ, z0[i]);
        maxZ = std::max(maxZ, z0[i]);
        sumSlope += w * slope0[i];
        sumW += w;
        sumStepM += w * scratch.cellSpacingM[i];
        if (slope0[i] > 0.14) {
            sumSteepW += w;
            sumCohSteep += w * coherence[i];
            meanGrad = meanGrad + grad3[i] * w;
            scarpCenter = scarpCenter + scratch.unitDirs[i] * w;
        } else if (tile.sedimentM[i] > 15.0) {
            basinFootW += w;
        }
    }
    const double reliefM = std::max(0.0, maxZ - minZ);
    const double meanSlope = (sumW > 0.0) ? (sumSlope / sumW) : 0.0;
    const double avgStepM = (sumW > 0.0) ? (sumStepM / sumW) : 100.0;
    const double steepShare = (sumW > 0.0) ? (sumSteepW / sumW) : 0.0;
    const double scarpCoh = (sumSteepW > 0.0) ? (sumCohSteep / sumSteepW) : 0.0;
    const bool isFaultFront = (reliefM > 350.0 && scarpCoh > 0.82 && steepShare > 0.12 && steepShare < 0.72 && basinFootW > 0.05 * sumW);
    const bool isOldUpland = (!isFaultFront && meanSlope < 0.24 && reliefM < 900.0);

    const geometry::Vec3 tileCenter = geometry::tileCenterUnit(tile.key);
    const geometry::Vec3 dipAxis = (geometry::length(meanGrad) > 1.0e-12)
        ? geometry::normalized(meanGrad * -1.0)
        : geometry::normalized(geometry::cross(tileCenter, {0.0, 0.0, 1.0}));
    const geometry::Vec3 strikeAxis = geometry::normalized(geometry::cross(tileCenter, dipAxis));
    const bool resolveFrontFacets = (4.0 * avgStepM <= 4500.0);
    const double canyonSpacingM = resolveFrontFacets
        ? std::clamp(2.0 * reliefM, 4.0 * avgStepM, 4500.0)
        : (4.0 * avgStepM);
    double faultFootDipM = -1.0e30;
    if (isFaultFront && resolveFrontFacets) {
        for (size_t i = 0; i < n; ++i) {
            if (tile.nodeWeight[i] > 0.0 && slope0[i] > 0.14)
                faultFootDipM = std::max(faultFootDipM, geometry::dot(scratch.unitDirs[i] - tileCenter, dipAxis) * tile.planetRadiusM);
        }
    }

    // 3. Structural relief evolution: fault-block facets + fans, collisional ribs, or Roering creep.
    std::vector<double> dBed(n, 0.0), dSed(n, 0.0);
    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            for (int gx = 0; gx < int(s); ++gx) {
                const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                const double m = scratch.boundaryMask[i];
                if (!(m > 0.0)) continue;
                const double kRel = lithologyErodibility(tile.lithology[i]);
                const double strength = std::clamp(1.0 - tile.lithology[i].shares[2], 0.0, 1.0);
                const double relH = (reliefM > 1.0) ? std::clamp((z0[i] - minZ) / reliefM, 0.0, 1.0) : 0.5;

                if (isFaultFront && resolveFrontFacets) {
                    // Fault-block range front (Talling et al. 1997; Ellis et al. 1999; Petit et al. 2009).
                    const double strikeM = geometry::dot(scratch.unitDirs[i] - tileCenter, strikeAxis) * tile.planetRadiusM;
                    const double dipM = geometry::dot(scratch.unitDirs[i] - tileCenter, dipAxis) * tile.planetRadiusM;
                    const double sinP = std::abs(core::approx::sin(std::numbers::pi * strikeM / canyonSpacingM));
                    const double frontAlign = std::clamp(geometry::dot(grad3[i] * -1.0, dipAxis) / std::max(slope0[i], 1.0e-6), 0.0, 1.0);
                    const double onFront = frontAlign * std::clamp((slope0[i] - 0.08) / 0.16, 0.0, 1.0);
                    if (onFront > 0.0) {
                        const double facetMask = std::clamp((sinP - 0.25 * relH) / std::max(0.25, 1.0 - 0.25 * relH), 0.0, 1.0);
                        const double canyonCut = (1.0 - facetMask) * onFront * (0.10 * reliefM + amp) * kRel;
                        dBed[i] += m * (facetMask * onFront * (0.12 * amp) * (0.5 + strength) - canyonCut);
                    } else if (slope0[i] < 0.09 && relH < 0.25) {
                        // Coalescing alluvial fans (2..8 deg ramp) peaking at perpendicular canyon mouths.
                        const double distBasin = std::max(0.0, dipM - faultFootDipM);
                        const double fanRadius = std::clamp(1.6 * reliefM, 1500.0, 5000.0);
                        const double radial = core::approx::exp(-distBasin / (0.55 * fanRadius));
                        const double mouthWeight = (1.0 - sinP) * (1.0 - sinP);
                        dSed[i] += m * (0.45 + 0.55 * mouthWeight) * radial * std::min(0.14 * reliefM, 4.5 * amp);
                    }
                } else if (isOldUpland) {
                    // Roering et al. (1999) nonlinear hillslope diffusion smoothing old crystalline uplands.
                    const double r = std::min(0.85, slope0[i] / 1.25);
                    const double smoothDelta = (0.28 / std::max(0.15, 1.0 - r * r)) * lap0[i];
                    const double rockBias = (strength - 0.5) * (0.15 * amp) * (relH - 0.5);
                    dBed[i] += m * (0.65 * smoothDelta + rockBias);
                    dSed[i] += m * (0.35 * smoothDelta);
                } else {
                    // Active collisional high range: differential structural uplift & strong-rock wall sharpening.
                    const double structCurv = std::clamp(-lap0[i] / std::max(avgStepM * 0.08, 1.0), -1.5, 1.5);
                    const double cliffFactor = (strength - 0.35) * std::clamp(slope0[i] / 0.35, 0.0, 2.0);
                    const double diffWear = (0.75 - kRel) * 0.25 * amp * std::min(1.5, slope0[i] * 2.0);
                    dBed[i] += m * ((0.65 * structCurv + 0.55 * cliffFactor) * amp + diffWear);
                    dSed[i] -= m * std::max(0.0, slope0[i] - 0.45) * 0.25 * tile.sedimentM[i];
                }
            }
        }
    });

    for (size_t i = 0; i < n; ++i) {
        tile.bedrockM[i] += dBed[i];
        tile.sedimentM[i] = std::max(0.0, tile.sedimentM[i] + dSed[i]);
        tile.elevationM[i] = tile.bedrockM[i] + tile.sedimentM[i] + tile.iceThicknessM[i];
    }
    if (!scratch.hasExplicitStabilityNode) runCascadeStabilityPass(tile, scratch, options, workers);
}

} // namespace detail
} // namespace derivean::geomorphology
