#include "geomorphology/fn/CascadeSample.hpp"

#include "geometry/fn/CubedSphere.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::geomorphology {
namespace {

inline double bilerp(double v00, double v10, double v01, double v11, double tx, double tz) noexcept {
    const double row0 = v00 + (v10 - v00) * tx;
    const double row1 = v01 + (v11 - v01) * tx;
    return row0 + (row1 - row0) * tz;
}

inline double relErr(double actual, double target, double scale) noexcept {
    const double denom = std::max(std::abs(target), scale);
    return std::abs(actual - target) / denom;
}

} // namespace

CascadeSurfaceSample sampleCascadeTile(const CascadeTile& tile, geometry::Vec3 unitDir) noexcept {
    CascadeSurfaceSample out{};
    if (!tile.valid()) return out;

    const geometry::FaceXiEta fx = geometry::projectUnitToFace(unitDir, tile.key.face);
    if (fx.face >= uint8_t(geometry::FaceCount)) return out;

    const geometry::TileBounds b = geometry::tileBounds(tile.key);
    const double spanXi = b.xiMax - b.xiMin;
    const double spanEta = b.etaMax - b.etaMin;
    if (!(spanXi > 0.0) || !(spanEta > 0.0)) return out;

    const double gx = double(tile.apron) + ((fx.xi - b.xiMin) / spanXi) * double(tile.intervals);
    const double gz = double(tile.apron) + ((fx.eta - b.etaMin) / spanEta) * double(tile.intervals);
    const uint32_t s = tile.stride();
    const double maxCoord = double(s - 1u);
    if (gx < -1.0e-7 || gx > maxCoord + 1.0e-7 || gz < -1.0e-7 || gz > maxCoord + 1.0e-7) return out;

    const double cx = std::clamp(gx, 0.0, maxCoord);
    const double cz = std::clamp(gz, 0.0, maxCoord);
    const uint32_t x0 = std::min(s - 2u, uint32_t(cx));
    const uint32_t z0 = std::min(s - 2u, uint32_t(cz));
    const uint32_t x1 = x0 + 1u;
    const uint32_t z1 = z0 + 1u;
    const double tx = std::clamp(cx - double(x0), 0.0, 1.0);
    const double tz = std::clamp(cz - double(z0), 0.0, 1.0);

    const size_t i00 = size_t(z0) * size_t(s) + size_t(x0);
    const size_t i10 = size_t(z0) * size_t(s) + size_t(x1);
    const size_t i01 = size_t(z1) * size_t(s) + size_t(x0);
    const size_t i11 = size_t(z1) * size_t(s) + size_t(x1);

    out.bedrockM = bilerp(tile.bedrockM[i00], tile.bedrockM[i10], tile.bedrockM[i01], tile.bedrockM[i11], tx, tz);
    out.sedimentM = std::max(0.0, bilerp(tile.sedimentM[i00], tile.sedimentM[i10], tile.sedimentM[i01], tile.sedimentM[i11], tx, tz));
    out.waterDepthM = std::max(0.0, bilerp(tile.waterDepthM[i00], tile.waterDepthM[i10], tile.waterDepthM[i01], tile.waterDepthM[i11], tx, tz));
    out.iceThicknessM = std::max(0.0, bilerp(tile.iceThicknessM[i00], tile.iceThicknessM[i10], tile.iceThicknessM[i01], tile.iceThicknessM[i11], tx, tz));
    out.riverDischargeM3Yr = std::max(0.0, bilerp(tile.riverDischargeM3Yr[i00], tile.riverDischargeM3Yr[i10], tile.riverDischargeM3Yr[i01], tile.riverDischargeM3Yr[i11], tx, tz));
    out.slope = std::max(0.0, bilerp(tile.slope[i00], tile.slope[i10], tile.slope[i01], tile.slope[i11], tx, tz));
    out.elevationM = out.bedrockM + out.sedimentM + out.iceThicknessM;

    double lithSum = 0.0;
    for (size_t c = 0; c < 4u; ++c) {
        const double v = std::max(0.0, bilerp(
            tile.lithology[i00].shares[c], tile.lithology[i10].shares[c],
            tile.lithology[i01].shares[c], tile.lithology[i11].shares[c], tx, tz));
        out.lithology.shares[c] = v;
        lithSum += v;
    }
    if (lithSum > 1.0e-15) {
        const double inv = 1.0 / lithSum;
        for (double& share : out.lithology.shares) share *= inv;
    } else {
        out.lithology = {};
    }
    out.seaLevelM = tile.seaLevelM;
    out.valid = true;
    return out;
}

CascadeConservationBudget measureCascadeBudget(const CascadeTile& tile) noexcept {
    CascadeConservationBudget b{};
    if (!tile.valid()) return b;
    const size_t n = tile.nodeCount();
    for (size_t idx = 0; idx < n; ++idx) {
        const double w = tile.nodeWeight[idx];
        if (!(w > 0.0)) continue;
        b.areaSum += w;
        b.elevationIntegral += w * tile.elevationM[idx];
        b.bedrockIntegral += w * tile.bedrockM[idx];
        b.sedimentIntegral += w * tile.sedimentM[idx];
        b.waterIntegral += w * tile.waterDepthM[idx];
        b.iceIntegral += w * tile.iceThicknessM[idx];
        b.dischargeIntegral += w * tile.riverDischargeM3Yr[idx];
        for (size_t c = 0; c < 4u; ++c) {
            b.lithologyIntegral[c] += w * tile.lithology[idx].shares[c];
        }
    }
    return b;
}

double cascadeConservationError(const CascadeTile& tile) noexcept {
    if (!tile.valid()) return 1.0;
    const CascadeConservationBudget actual = measureCascadeBudget(tile);
    const CascadeConservationBudget& target = tile.parentBudget;
    const double areaScale = std::max(target.areaSum, 1.0e-30);
    double maxErr = 0.0;
    maxErr = std::max(maxErr, relErr(actual.elevationIntegral, target.elevationIntegral, areaScale));
    maxErr = std::max(maxErr, relErr(actual.bedrockIntegral, target.bedrockIntegral, areaScale));
    maxErr = std::max(maxErr, relErr(actual.sedimentIntegral, target.sedimentIntegral, areaScale));
    maxErr = std::max(maxErr, relErr(actual.waterIntegral, target.waterIntegral, areaScale));
    maxErr = std::max(maxErr, relErr(actual.iceIntegral, target.iceIntegral, areaScale));
    maxErr = std::max(maxErr, relErr(actual.dischargeIntegral, target.dischargeIntegral, areaScale));
    for (size_t c = 0; c < 4u; ++c) {
        maxErr = std::max(maxErr, relErr(actual.lithologyIntegral[c], target.lithologyIntegral[c], areaScale));
    }
    return maxErr;
}

} // namespace derivean::geomorphology
