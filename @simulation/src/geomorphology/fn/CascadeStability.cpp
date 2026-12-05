#include "geomorphology/fn/CascadeStability.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/Metric.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean::geomorphology {
namespace {

constexpr double DegToRad = std::numbers::pi / 180.0;
constexpr std::array<int, 8> Dx{-1, 0, 1, -1, 1, -1, 0, 1};
constexpr std::array<int, 8> Dz{-1, -1, -1, 0, 0, 1, 1, 1};
constexpr std::array<int, 8> Opp{7, 6, 5, 4, 3, 2, 1, 0};

// Macro-scale rock-mass strength by lithology channel (Schmidt & Montgomery 1995; Carson & Kirkby 1972;
// Burbank et al. 1996, docs/credits/landscape.md): [0] granite/quartzite, [1] basalt, [2] weak shale, [3] metamorphic.
constexpr std::array<double, 4> ChannelCohesionPa{2.2e6, 1.8e6, 4.5e4, 1.5e6};
constexpr std::array<double, 4> ChannelFrictionDeg{42.0, 40.0, 32.0, 38.0};
constexpr std::array<double, 4> ChannelDensityKgM3{2670.0, 2950.0, 2350.0, 2750.0};
// Angular talus / scree repose slopes (32..38 deg; Carson 1977; Kirkby & Statham 1975).
constexpr std::array<double, 4> ChannelReposeTan{0.7265425280, 0.7002075382, 0.6494075932, 0.7002075382};

template<typename Fn>
void runRows(int rows, core::Workers* workers, Fn&& body) {
    if (workers && workers->threads() > 0 && rows > 1) workers->parallelFor(rows, std::forward<Fn>(body), 1);
    else body(0, rows);
}

double totalSolidIntegral(const CascadeTile& tile) noexcept {
    double sum = 0.0;
    for (size_t i = 0; i < tile.nodeCount(); ++i) {
        if (tile.nodeWeight[i] > 0.0) sum += tile.nodeWeight[i] * (tile.bedrockM[i] + tile.sedimentM[i]);
    }
    return sum;
}

} // namespace

RockStrengthParams rockStrengthForLithology(const CascadeLithology& lith) noexcept {
    double sum = 0.0;
    for (double sh : lith.shares) sum += std::max(0.0, sh);
    std::array<double, 4> w{0.25, 0.25, 0.25, 0.25};
    if (sum > 1.0e-15) {
        const double inv = 1.0 / sum;
        for (size_t c = 0; c < 4u; ++c) w[c] = std::max(0.0, lith.shares[c]) * inv;
    }
    double logC = 0.0, phiDeg = 0.0, rho = 0.0, repTan = 0.0;
    for (size_t c = 0; c < 4u; ++c) {
        logC += w[c] * core::approx::log(ChannelCohesionPa[c]);
        phiDeg += w[c] * ChannelFrictionDeg[c];
        rho += w[c] * ChannelDensityKgM3[c];
        repTan += w[c] * ChannelReposeTan[c];
    }
    return {
        .cohesionPa = core::approx::exp(logC),
        .frictionRad = phiDeg * DegToRad,
        .densityKgM3 = rho,
        .reposeTan = std::clamp(repTan, 0.6248693519, 0.7812856265),
    };
}

double culmannCriticalHeightM(const RockStrengthParams& rock, double slopeRad) noexcept {
    const double beta = std::clamp(slopeRad, 0.0, std::numbers::pi * 0.5);
    const double phi = std::clamp(rock.frictionRad, 0.05, 1.40);
    if (beta <= phi + 1.0e-4) return 1.0e9;
    const double denomAngle = std::max(1.0e-9, 1.0 - core::exact::cos(beta - phi));
    const double rhoG = std::max(100.0, rock.densityKgM3) * physics::Gravity;
    return (4.0 * std::max(0.0, rock.cohesionPa) * core::exact::sin(beta) * core::exact::cos(phi)) / (rhoG * denomAngle);
}

CascadeStabilityAudit applyCulmannStabilityAndScree(CascadeTile& tile,
                                                    const CascadeBuildScratch& scratch,
                                                    uint32_t iterations,
                                                    double rockToScreeFraction,
                                                    core::Workers* workers) {
    CascadeStabilityAudit audit{};
    if (!tile.valid() || scratch.unitDirs.size() != tile.nodeCount() || iterations == 0u) return audit;

    const uint32_t s = tile.stride();
    const size_t n = tile.nodeCount();
    const double radiusScale = tile.planetRadiusM / geometry::PlanetRadius;
    const double screeFrac = std::clamp(rockToScreeFraction, 0.0, 1.0);
    audit.totalSolidBefore = totalSolidIntegral(tile);

    std::vector<RockStrengthParams> rockParams(n);
    std::vector<std::array<double, 8>> distM(n);
    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            for (int gx = 0; gx < int(s); ++gx) {
                const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                rockParams[i] = rockStrengthForLithology(tile.lithology[i]);
                for (int k = 0; k < 8; ++k) {
                    const int nx = gx + Dx[size_t(k)], nz = gz + Dz[size_t(k)];
                    if (nx < 0 || nx >= int(s) || nz < 0 || nz >= int(s)) distM[i][size_t(k)] = 0.0;
                    else distM[i][size_t(k)] = std::max(1.0e-3, geometry::distanceBetween(
                        scratch.unitDirs[i], scratch.unitDirs[size_t(nz) * size_t(s) + size_t(nx)]) * radiusScale);
                }
            }
        }
    });

    std::vector<std::array<double, 8>> sedFlux(n), rockFlux(n);
    std::vector<uint8_t> rockFailed(n, 0u), sedFailed(n, 0u);
    std::vector<double> wallH(n, 0.0), nextWallH(n, 0.0);

    for (uint32_t iter = 0; iter < iterations; ++iter) {
        // Mesh-independent contiguous steep-wall height above cliff foot (Schmidt & Montgomery 1995).
        std::fill(wallH.begin(), wallH.end(), 0.0);
        for (int pass = 0; pass < 6; ++pass) {
            runRows(int(s), workers, [&](int zBegin, int zEnd) {
                for (int gz = zBegin; gz < zEnd; ++gz) for (int gx = 0; gx < int(s); ++gx) {
                    const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                    double hMax = 0.0;
                    const double zI = tile.bedrockM[i] + tile.sedimentM[i];
                    const double minTan = rockParams[i].reposeTan;
                    for (int k = 0; k < 8; ++k) {
                        const double d = distM[i][size_t(k)];
                        if (!(d > 0.0)) continue;
                        const size_t j = size_t(gz + Dz[size_t(k)]) * size_t(s) + size_t(gx + Dx[size_t(k)]);
                        const double drop = zI - (tile.bedrockM[j] + tile.sedimentM[j]);
                        if (drop > d * minTan) hMax = std::max(hMax, drop + wallH[j]);
                    }
                    nextWallH[i] = hMax;
                }
            });
            wallH.swap(nextWallH);
        }

        runRows(int(s), workers, [&](int zBegin, int zEnd) {
            for (int gz = zBegin; gz < zEnd; ++gz) {
                for (int gx = 0; gx < int(s); ++gx) {
                    const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                    sedFlux[i].fill(0.0);
                    rockFlux[i].fill(0.0);
                    const double m = scratch.boundaryMask[i], w = tile.nodeWeight[i];
                    if (!(m > 0.0) || !(w > 0.0)) continue;
                    const double zI = tile.bedrockM[i] + tile.sedimentM[i], sedI = tile.sedimentM[i];
                    const RockStrengthParams& rp = rockParams[i];
                    double sumEx = 0.0, maxEx = 0.0, maxDrop = 0.0, maxSlope = 0.0;
                    std::array<double, 8> ex{};
                    for (int k = 0; k < 8; ++k) {
                        const double d = distM[i][size_t(k)];
                        if (!(d > 0.0)) continue;
                        const size_t j = size_t(gz + Dz[size_t(k)]) * size_t(s) + size_t(gx + Dx[size_t(k)]);
                        if (!(scratch.boundaryMask[j] > 0.0) || !(tile.nodeWeight[j] > 0.0)) continue;
                        const double drop = zI - (tile.bedrockM[j] + tile.sedimentM[j]);
                        if (!(drop > 0.0)) continue;
                        const double sl = drop / d;
                        if (sl > maxSlope) { maxSlope = sl; maxDrop = drop; }
                        const double e = drop - d * rp.reposeTan;
                        if (e > 0.0) { ex[size_t(k)] = e; sumEx += e; maxEx = std::max(maxEx, e); }
                    }
                    if (!(sumEx > 0.0)) continue;
                    const double invEx = 1.0 / sumEx;
                    double dhSed = 0.0;
                    if (sedI > 0.0) {
                        dhSed = std::min(sedI, 0.36 * maxEx) * m;
                        if (dhSed > 1.0e-12) {
                            sedFailed[i] = 1u;
                            const double vol = w * dhSed;
                            for (int k = 0; k < 8; ++k) if (ex[size_t(k)] > 0.0) sedFlux[i][size_t(k)] = vol * (ex[size_t(k)] * invEx);
                        }
                    }
                    const double hc = culmannCriticalHeightM(rp, core::exact::atan(maxSlope));
                    const double effHeight = std::max(0.0, std::max(maxDrop, wallH[i]) - dhSed);
                    if (effHeight > hc) {
                        const double overRatio = std::min(1.0, (effHeight - hc) / std::max(hc, 8.0));
                        const double dhRock = std::min(0.36 * maxEx, 0.45 * (effHeight - hc)) * overRatio * m;
                        if (dhRock > 1.0e-12) {
                            rockFailed[i] = 1u;
                            const double vol = w * dhRock;
                            for (int k = 0; k < 8; ++k) if (ex[size_t(k)] > 0.0) rockFlux[i][size_t(k)] = vol * (ex[size_t(k)] * invEx);
                        }
                    }
                }
            }
        });
        runRows(int(s), workers, [&](int zBegin, int zEnd) {
            for (int gz = zBegin; gz < zEnd; ++gz) {
                for (int gx = 0; gx < int(s); ++gx) {
                    const size_t i = size_t(gz) * size_t(s) + size_t(gx);
                    const double w = tile.nodeWeight[i];
                    if (!(scratch.boundaryMask[i] > 0.0) || !(w > 0.0)) continue;
                    double outSed = 0.0, inSed = 0.0, outRock = 0.0, inRock = 0.0;
                    for (int k = 0; k < 8; ++k) {
                        outSed += sedFlux[i][size_t(k)];
                        outRock += rockFlux[i][size_t(k)];
                        const int nx = gx + Dx[size_t(k)], nz = gz + Dz[size_t(k)];
                        if (nx >= 0 && nx < int(s) && nz >= 0 && nz < int(s)) {
                            const size_t j = size_t(nz) * size_t(s) + size_t(nx);
                            inSed += sedFlux[j][size_t(Opp[size_t(k)])];
                            inRock += rockFlux[j][size_t(Opp[size_t(k)])];
                        }
                    }
                    const double invW = 1.0 / w;
                    tile.bedrockM[i] += (-outRock + (1.0 - screeFrac) * inRock) * invW;
                    tile.sedimentM[i] = std::max(0.0, tile.sedimentM[i] + (inSed - outSed + screeFrac * inRock) * invW);
                    tile.elevationM[i] = tile.bedrockM[i] + tile.sedimentM[i] + tile.iceThicknessM[i];
                }
            }
        });
    }

    audit.totalSolidAfter = totalSolidIntegral(tile);
    const double scale = std::max(std::abs(audit.totalSolidBefore), std::max(tile.parentBudget.areaSum, 1.0e-30));
    audit.relMassError = std::abs(audit.totalSolidAfter - audit.totalSolidBefore) / scale;
    for (size_t i = 0; i < n; ++i) {
        audit.failedRockNodes += rockFailed[i];
        audit.failedSedimentNodes += sedFailed[i];
    }
    return audit;
}

namespace detail {

void runCascadeStabilityPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                             const CascadeBuildOptions& /*options*/, core::Workers* workers) {
    (void)applyCulmannStabilityAndScree(tile, scratch, 14u, 0.35, workers);
}

} // namespace detail
} // namespace derivean::geomorphology
