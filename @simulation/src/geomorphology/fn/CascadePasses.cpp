#include "geomorphology/fn/CascadePasses.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/Metric.hpp"
#include "geomorphology/fn/CascadeRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>

namespace derivean::geomorphology::detail {
namespace {

constexpr std::array<int, 8> Dx{-1, 0, 1, -1, 1, -1, 0, 1};
constexpr std::array<int, 8> Dz{-1, -1, -1, 0, 0, 1, 1, 1};

template<typename Fn>
void runRows(int rows, core::Workers* workers, Fn&& body) {
    if (workers && workers->threads() > 0 && rows > 1) workers->parallelFor(rows, std::forward<Fn>(body), 1);
    else body(0, rows);
}

inline double tierScale(CascadeTier tier) noexcept {
    return (tier == CascadeTier::Region) ? 1.0 : ((tier == CascadeTier::Local) ? 0.35 : 0.16);
}

inline double tierFrequency(CascadeTier tier) noexcept {
    return (tier == CascadeTier::Region) ? 48.0 : ((tier == CascadeTier::Local) ? 512.0 : 4096.0);
}

inline bool isMarineSubmerged(const CascadeTile& tile, size_t i, double zSurface) noexcept {
    return tile.hasWaterIdentity && tile.isMarineConnected[i] != 0u
        && tile.marineHeadM[i] > CascadeDryHeadM * 0.5 && tile.marineHeadM[i] > zSurface;
}

} // namespace

void runCascadeSlopePass(CascadeTile& tile, const CascadeBuildScratch& scratch, core::Workers* workers) {
    const uint32_t s = tile.stride();
    const double radiusScale = tile.planetRadiusM / geometry::PlanetRadius;
    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            const int z0 = std::max(0, gz - 1), z1 = std::min(int(s) - 1, gz + 1);
            for (int gx = 0; gx < int(s); ++gx) {
                const int x0 = std::max(0, gx - 1), x1 = std::min(int(s) - 1, gx + 1);
                const size_t iL = size_t(gz) * size_t(s) + size_t(x0), iR = size_t(gz) * size_t(s) + size_t(x1);
                const size_t iD = size_t(z0) * size_t(s) + size_t(gx), iU = size_t(z1) * size_t(s) + size_t(gx);
                const double dx = std::max(1.0e-6, geometry::distanceBetween(scratch.unitDirs[iL], scratch.unitDirs[iR]) * radiusScale);
                const double dz = std::max(1.0e-6, geometry::distanceBetween(scratch.unitDirs[iD], scratch.unitDirs[iU]) * radiusScale);
                const double dhdx = (tile.elevationM[iR] - tile.elevationM[iL]) / dx;
                const double dhdz = (tile.elevationM[iU] - tile.elevationM[iD]) / dz;
                const geometry::Vec3 tX = geometry::normalized(scratch.unitDirs[iR] - scratch.unitDirs[iL]);
                const geometry::Vec3 tZ = geometry::normalized(scratch.unitDirs[iU] - scratch.unitDirs[iD]);
                const double cosA = std::clamp(geometry::dot(tX, tZ), -0.95, 0.95);
                const double sin2 = std::max(1.0e-4, 1.0 - cosA * cosA);
                const double grad2 = (dhdx * dhdx + dhdz * dhdz - 2.0 * cosA * dhdx * dhdz) / sin2;
                tile.slope[size_t(gz) * size_t(s) + size_t(gx)] = std::sqrt(std::max(0.0, grad2));
            }
        }
    });
}

// Sphere-native topological stream-power incision (Whipple & Tucker 1999), ordered stratigraphic
// caprock-over-shale waterfall undercutting (Haviv et al. 2010; Scheingross & Lamb 2017), and
// mass-conserving valley-floor / alluvial-fan deposition (Shobe et al. 2017; Quinn et al. 1991).
void runCascadeFluvialPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* /*workers*/) {
    const uint32_t s = tile.stride();
    const size_t n = tile.nodeCount();
    const double radiusScale = tile.planetRadiusM / geometry::PlanetRadius;
    const double amp = options.fluvialIncisionM * tierScale(tile.tier);

    std::vector<double> z(n, 0.0), q(n, 0.0);
    double refTopBedrock = -1.0e30;
    for (size_t i = 0; i < n; ++i) {
        z[i] = tile.bedrockM[i] + tile.sedimentM[i];
        q[i] = isMarineSubmerged(tile, i, z[i]) ? 0.0 : std::max(0.0, tile.riverDischargeM3Yr[i]);
        if (tile.nodeWeight[i] > 0.0) refTopBedrock = std::max(refTopBedrock, scratch.baseBedrockM[i]);
    }
    for (const auto& rc : tile.riverCrossings) {
        if (!(rc.dischargeM3Yr > 0.0)) continue;
        size_t bestIdx = 0;
        double bestDot = -2.0;
        const geometry::Vec3 rcDir = geometry::normalized(rc.crossingDir);
        for (size_t i = 0; i < n; ++i) {
            const double d = geometry::dot(scratch.unitDirs[i], rcDir);
            if (d > bestDot) { bestDot = d; bestIdx = i; }
        }
        if (!isMarineSubmerged(tile, bestIdx, z[bestIdx])) q[bestIdx] = std::max(q[bestIdx], rc.dischargeM3Yr);
    }

    auto effCompetence = [&](size_t k) noexcept -> double {
        const double depthBelowTop = std::max(0.0, refTopBedrock - tile.bedrockM[k]);
        const double cutDepth = std::max(0.0, scratch.baseBedrockM[k] - tile.bedrockM[k]);
        const double cDepth = tile.contactDepthM[k];
        if (cDepth > 0.0 && (depthBelowTop >= cDepth || cutDepth >= cDepth)) return tile.subLayerCompetence[k];
        return tile.topLayerCompetence[k];
    };

    std::vector<int> receiver(n, -1);
    std::vector<double> recSlope(n, 0.0), recDrop(n, 0.0), qs(n, 0.0);
    std::vector<uint32_t> order(n);
    std::iota(order.begin(), order.end(), 0u);

    constexpr int FluvialSubsteps = 5;
    const double stepAmp = amp / double(FluvialSubsteps);
    for (int sub = 0; sub < FluvialSubsteps; ++sub) {
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return (z[a] != z[b]) ? (z[a] > z[b]) : (a < b); });
        if (sub == 0) {
            for (uint32_t i : order) {
                const int gx = int(i % s), gz = int(i / s);
                int bestJ = -1;
                double bestS = 0.0, bestDrop = 0.0, sumS = 0.0;
                std::array<double, 8> wFlow{};
                std::array<int, 8> nbIdx{};
                for (int k = 0; k < 8; ++k) {
                    const int nx = gx + Dx[size_t(k)], nz = gz + Dz[size_t(k)];
                    nbIdx[size_t(k)] = -1;
                    if (nx < 0 || nx >= int(s) || nz < 0 || nz >= int(s)) continue;
                    const size_t j = size_t(nz) * size_t(s) + size_t(nx);
                    const double drop = z[i] - z[j];
                    if (!(drop > 0.0)) continue;
                const double d = std::max(1.0e-3, geometry::distanceBetween(scratch.unitDirs[i], scratch.unitDirs[j]) * radiusScale);
                const double sl = drop / d;
                nbIdx[size_t(k)] = int(j); wFlow[size_t(k)] = sl; sumS += sl;
                if (sl > bestS) { bestS = sl; bestDrop = drop; bestJ = int(j); }
            }
            receiver[i] = bestJ; recSlope[i] = bestS; recDrop[i] = bestDrop;
            if (bestJ < 0 || !(q[i] > 0.0)) continue;
            const double focus = std::clamp(q[i] / (q[i] + 5.0e6), 0.25, 0.92), routed = 0.25 * q[i];
            q[size_t(bestJ)] += focus * routed;
            if (sumS > 0.0) {
                const double invS = (1.0 - focus) * routed / sumS;
                for (int k = 0; k < 8; ++k) if (nbIdx[size_t(k)] >= 0) q[size_t(nbIdx[size_t(k)])] += wFlow[size_t(k)] * invS;
            }
        }
        } else {
            for (uint32_t i : order) if (const int j = receiver[i]; j >= 0) {
                const double drop = std::max(0.0, z[i] - z[size_t(j)]);
                const double d = std::max(1.0e-3, geometry::distanceBetween(scratch.unitDirs[i], scratch.unitDirs[size_t(j)]) * radiusScale);
                recDrop[i] = drop; recSlope[i] = drop / d;
            }
        }

        std::fill(qs.begin(), qs.end(), 0.0);
        for (uint32_t i : order) {
            const double m = scratch.boundaryMask[i], wI = std::max(tile.nodeWeight[i], 1.0e-12);
            const int j = receiver[i];
            const double sl = recSlope[i], drop = recDrop[i], qi = q[i];
            if (qs[i] > 0.0 && m > 0.0) {
                const bool flowsIn = (j >= 0 && scratch.boundaryMask[size_t(j)] > 0.0);
                const double flatDep = flowsIn ? std::clamp((0.08 - sl) / 0.08, 0.0, 0.45) : 0.65;
                const double maxDep = (j >= 0) ? (0.25 * drop) : (qs[i] / wI);
                const double depH = std::min((qs[i] * flatDep) / wI, maxDep);
                tile.sedimentM[i] += depH; z[i] += depH;
                const double rem = std::max(0.0, qs[i] - depH * wI);
                if (flowsIn) qs[size_t(j)] += rem;
            }
            if (m > 0.0 && qi > 0.0 && j >= 0 && drop > 0.0 && !isMarineSubmerged(tile, i, z[i])) {
                const auto& li = tile.lithology[i];
                const auto& lj = tile.lithology[size_t(j)];
                double lipScale = 0.60, sp = streamPowerIncisionFactor(qi, std::max(sl, 0.008), li);
                if (tile.hasStratigraphy) {
                    const double compI = effCompetence(i), compJ = effCompetence(size_t(j));
                    const bool capLip = (compI > 0.55 && compJ < 0.40);
                    const bool benchToe = (compI < 0.40 && compJ > 0.55);
                    lipScale = capLip ? 0.05 : (compI < 0.40 ? (benchToe ? 1.85 : 2.40) : 0.45);
                    const double stratK = 0.20 + 3.20 * (1.0 - compI) * (1.0 - compI);
                    sp = stratK * core::approx::pow(std::max(0.0, qi * 1.0e-7), 0.45) * std::max(sl, 0.008);
                } else {
                    const bool capLip = ((li.shares[0] + li.shares[1] + 0.8 * li.shares[3]) > 0.55 && lj.shares[2] > 0.45);
                    lipScale = capLip ? 0.05 : ((li.shares[2] > 0.50) ? 2.40 : 0.60);
                }
                const double cut = std::min(0.45 * drop, m * stepAmp * lipScale * std::min(4.5, sp * 22.0));
                tile.bedrockM[i] -= cut; z[i] -= cut;
                if (scratch.boundaryMask[size_t(j)] > 0.0) qs[size_t(j)] += wI * cut;
                else tile.sedimentM[i] += 0.35 * cut;
                if (sub == 0) {
                    const double dChannel = m * 0.04 * core::approx::pow(qi * 1.0e-7, 0.35);
                    if (tile.hasWaterIdentity) {
                        if (tile.riverDepthM[i] > 0.0 || tile.freshwaterDepthM[i] <= 0.0) tile.riverDepthM[i] = std::max(0.0, tile.riverDepthM[i] + dChannel);
                    } else tile.waterDepthM[i] = std::max(0.0, tile.waterDepthM[i] + dChannel);
                    tile.riverDischargeM3Yr[i] = qi;
                }
            }
        }
    }
    for (size_t i = 0; i < n; ++i) tile.elevationM[i] = tile.bedrockM[i] + tile.sedimentM[i] + tile.iceThicknessM[i];
}

void runCascadeCoastalPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* workers) {
    const uint32_t s = tile.stride();
    const double amp = options.coastalShelfM * tierScale(tile.tier);
    const double freq = tierFrequency(tile.tier) * 2.0;
    const uint64_t streamSeed = core::stream(tile.seed, 0x434F41535441ULL);
    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            for (int gx = 0; gx < int(s); ++gx) {
                const size_t idx = size_t(gz) * size_t(s) + size_t(gx);
                const double m = scratch.boundaryMask[idx];
                const double distSea = std::abs(tile.elevationM[idx] - tile.seaLevelM);
                if (!(m > 0.0) || distSea > 180.0) continue;
                if (tile.hasWaterIdentity && tile.isMarineConnected[idx] == 0u) continue;
                const double band = 1.0 - distSea / 180.0;
                const geometry::Vec3 u = scratch.unitDirs[idx];
                const double n = core::gradientNoise3(streamSeed, u.x * freq, u.y * freq, u.z * freq);
                const double delta = m * band * amp * 0.20 * n;
                const double take = (delta >= 0.0) ? delta : -std::min(tile.sedimentM[idx], -delta);
                tile.sedimentM[idx] += take; tile.bedrockM[idx] -= take;
                tile.elevationM[idx] = tile.bedrockM[idx] + tile.sedimentM[idx] + tile.iceThicknessM[idx];
            }
        }
    });
}

void runCascadeVolcanicPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                            const CascadeBuildOptions& options, core::Workers* workers) {
    const uint32_t s = tile.stride();
    const double amp = options.volcanicReliefM * tierScale(tile.tier);
    const double freq = tierFrequency(tile.tier) * 1.75;
    const uint64_t streamSeed = core::stream(tile.seed, 0x564F4C43414EULL);
    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            for (int gx = 0; gx < int(s); ++gx) {
                const size_t idx = size_t(gz) * size_t(s) + size_t(gx);
                const double m = scratch.boundaryMask[idx];
                const double mafic = tile.lithology[idx].shares[1];
                if (!(m > 0.0) || !(mafic > 0.05)) continue;
                const geometry::Vec3 u = scratch.unitDirs[idx];
                const double n = core::gradientNoise3(streamSeed, u.x * freq, u.y * freq, u.z * freq);
                tile.bedrockM[idx] += m * amp * mafic * 0.5 * n;
                tile.lithology[idx].shares[1] = std::max(0.0, mafic * (1.0 + 0.15 * m * n));
                tile.elevationM[idx] = tile.bedrockM[idx] + tile.sedimentM[idx] + tile.iceThicknessM[idx];
            }
        }
    });
}

} // namespace derivean::geomorphology::detail
