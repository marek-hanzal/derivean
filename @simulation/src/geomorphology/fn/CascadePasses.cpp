#include "geomorphology/fn/CascadePasses.hpp"

#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/Metric.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::geomorphology::detail {
namespace {

template<typename Fn>
void runRows(int rows, core::Workers* workers, Fn&& body) {
    if (workers && workers->threads() > 0 && rows > 1) {
        workers->parallelFor(rows, std::forward<Fn>(body), 1);
    } else {
        body(0, rows);
    }
}

inline double tierScale(CascadeTier tier) noexcept {
    switch (tier) {
        case CascadeTier::Region: return 1.0;
        case CascadeTier::Local:  return 0.32;
        case CascadeTier::Site:   return 0.10;
    }
    return 1.0;
}

inline double tierFrequency(CascadeTier tier) noexcept {
    switch (tier) {
        case CascadeTier::Region: return 48.0;
        case CascadeTier::Local:  return 512.0;
        case CascadeTier::Site:   return 4096.0;
    }
    return 48.0;
}

} // namespace

void runCascadeSlopePass(CascadeTile& tile, const CascadeBuildScratch& scratch, core::Workers* workers) {
    const uint32_t s = tile.stride();
    const double radiusScale = tile.planetRadiusM / geometry::PlanetRadius;
    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            const int z0 = std::max(0, gz - 1);
            const int z1 = std::min(int(s) - 1, gz + 1);
            for (int gx = 0; gx < int(s); ++gx) {
                const int x0 = std::max(0, gx - 1);
                const int x1 = std::min(int(s) - 1, gx + 1);
                const size_t iL = size_t(gz) * size_t(s) + size_t(x0);
                const size_t iR = size_t(gz) * size_t(s) + size_t(x1);
                const size_t iD = size_t(z0) * size_t(s) + size_t(gx);
                const size_t iU = size_t(z1) * size_t(s) + size_t(gx);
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

void runCascadeReliefPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                          const CascadeBuildOptions& options, core::Workers* workers) {
    const uint32_t s = tile.stride();
    const double amp = options.reliefAmplitudeM * tierScale(tile.tier);
    const double freq = tierFrequency(tile.tier);
    const uint64_t streamSeed = core::stream(tile.seed, 0x52454C494546ULL);
    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            for (int gx = 0; gx < int(s); ++gx) {
                const size_t idx = size_t(gz) * size_t(s) + size_t(gx);
                const double m = scratch.boundaryMask[idx];
                if (!(m > 0.0)) continue;
                const geometry::Vec3 u = scratch.unitDirs[idx];
                const double n = core::fractalNoise3(streamSeed, u.x * freq, u.y * freq, u.z * freq, 3, 0.5);
                const double competence = 0.6 + 0.8 * (tile.lithology[idx].shares[0] + tile.lithology[idx].shares[3]);
                tile.bedrockM[idx] += m * amp * competence * n;
                tile.sedimentM[idx] = std::max(0.0, tile.sedimentM[idx] * (1.0 - 0.12 * m * n));
                tile.elevationM[idx] = tile.bedrockM[idx] + tile.sedimentM[idx] + tile.iceThicknessM[idx];
            }
        }
    });
}

void runCascadeFluvialPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* workers) {
    const uint32_t s = tile.stride();
    const double amp = options.fluvialIncisionM * tierScale(tile.tier);
    const double freq = tierFrequency(tile.tier) * 1.5;
    const uint64_t streamSeed = core::stream(tile.seed, 0x464C55564941ULL);
    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            for (int gx = 0; gx < int(s); ++gx) {
                const size_t idx = size_t(gz) * size_t(s) + size_t(gx);
                const double m = scratch.boundaryMask[idx];
                const double q = tile.riverDischargeM3Yr[idx];
                if (!(m > 0.0) || !(q > 0.0)) continue;
                const geometry::Vec3 u = scratch.unitDirs[idx];
                const double n = core::gradientNoise3(streamSeed, u.x * freq, u.y * freq, u.z * freq);
                tile.riverDischargeM3Yr[idx] = std::max(0.0, q * (1.0 + 0.25 * m * n));
                const double cut = m * amp * std::min(1.0, std::sqrt(q * 1.0e-7)) * (0.5 - 0.5 * n);
                tile.bedrockM[idx] -= 0.6 * cut;
                tile.sedimentM[idx] = std::max(0.0, tile.sedimentM[idx] + 0.4 * cut);
                tile.waterDepthM[idx] = std::max(0.0, tile.waterDepthM[idx] * (1.0 + 0.15 * m * std::max(0.0, n)));
                tile.elevationM[idx] = tile.bedrockM[idx] + tile.sedimentM[idx] + tile.iceThicknessM[idx];
            }
        }
    });
}

void runCascadeGlacialPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* workers) {
    const uint32_t s = tile.stride();
    const double amp = options.glacialReliefM * tierScale(tile.tier);
    const double freq = tierFrequency(tile.tier) * 1.25;
    const uint64_t streamSeed = core::stream(tile.seed, 0x474C41434941ULL);
    runRows(int(s), workers, [&](int zBegin, int zEnd) {
        for (int gz = zBegin; gz < zEnd; ++gz) {
            for (int gx = 0; gx < int(s); ++gx) {
                const size_t idx = size_t(gz) * size_t(s) + size_t(gx);
                const double m = scratch.boundaryMask[idx];
                const double ice = tile.iceThicknessM[idx];
                if (!(m > 0.0) || !(ice > 0.0)) continue;
                const geometry::Vec3 u = scratch.unitDirs[idx];
                const double n = core::gradientNoise3(streamSeed, u.x * freq, u.y * freq, u.z * freq);
                tile.iceThicknessM[idx] = std::max(0.0, ice * (1.0 + 0.18 * m * n));
                tile.bedrockM[idx] -= m * amp * std::min(1.0, ice * 1.0e-3) * (0.25 * n);
                tile.elevationM[idx] = tile.bedrockM[idx] + tile.sedimentM[idx] + tile.iceThicknessM[idx];
            }
        }
    });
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
                if (!(m > 0.0) || distSea > 250.0) continue;
                const double band = 1.0 - distSea / 250.0;
                const geometry::Vec3 u = scratch.unitDirs[idx];
                const double n = core::gradientNoise3(streamSeed, u.x * freq, u.y * freq, u.z * freq);
                tile.sedimentM[idx] = std::max(0.0, tile.sedimentM[idx] + m * band * amp * 0.25 * (1.0 + n));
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
