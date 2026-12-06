#include "geomorphology/fn/CascadeSample.hpp"

#include "geometry/fn/CubedSphere.hpp"

#include <algorithm>
#include <array>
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

    const std::array<size_t, 4> idx{
        size_t(z0) * size_t(s) + size_t(x0), size_t(z0) * size_t(s) + size_t(x1),
        size_t(z1) * size_t(s) + size_t(x0), size_t(z1) * size_t(s) + size_t(x1),
    };
    const std::array<double, 4> wt{(1.0 - tx) * (1.0 - tz), tx * (1.0 - tz), (1.0 - tx) * tz, tx * tz};

    out.bedrockM = bilerp(tile.bedrockM[idx[0]], tile.bedrockM[idx[1]], tile.bedrockM[idx[2]], tile.bedrockM[idx[3]], tx, tz);
    out.sedimentM = std::max(0.0, bilerp(tile.sedimentM[idx[0]], tile.sedimentM[idx[1]], tile.sedimentM[idx[2]], tile.sedimentM[idx[3]], tx, tz));
    out.waterDepthM = std::max(0.0, bilerp(tile.waterDepthM[idx[0]], tile.waterDepthM[idx[1]], tile.waterDepthM[idx[2]], tile.waterDepthM[idx[3]], tx, tz));
    out.iceThicknessM = std::max(0.0, bilerp(tile.iceThicknessM[idx[0]], tile.iceThicknessM[idx[1]], tile.iceThicknessM[idx[2]], tile.iceThicknessM[idx[3]], tx, tz));
    out.riverDischargeM3Yr = std::max(0.0, bilerp(tile.riverDischargeM3Yr[idx[0]], tile.riverDischargeM3Yr[idx[1]], tile.riverDischargeM3Yr[idx[2]], tile.riverDischargeM3Yr[idx[3]], tx, tz));
    out.slope = std::max(0.0, bilerp(tile.slope[idx[0]], tile.slope[idx[1]], tile.slope[idx[2]], tile.slope[idx[3]], tx, tz));
    out.elevationM = out.bedrockM + out.sedimentM + out.iceThicknessM;

    if (tile.hasWaterIdentity) {
        out.hasWaterIdentity = true;
        out.freshwaterDepthM = std::max(0.0, bilerp(
            tile.freshwaterDepthM[idx[0]], tile.freshwaterDepthM[idx[1]],
            tile.freshwaterDepthM[idx[2]], tile.freshwaterDepthM[idx[3]], tx, tz));
        const double rDepth = std::max(0.0, bilerp(
            tile.riverDepthM[idx[0]], tile.riverDepthM[idx[1]],
            tile.riverDepthM[idx[2]], tile.riverDepthM[idx[3]], tx, tz));
        out.riverHeadM = (rDepth > 1.0e-4) ? (out.elevationM + rDepth) : CascadeDryHeadM;
        double mHeadSum = 0.0, mHeadW = 0.0, connW = 0.0;
        for (size_t k = 0; k < 4u; ++k) {
            if (tile.marineHeadM[idx[k]] > CascadeDryHeadM * 0.5) {
                mHeadSum += wt[k] * tile.marineHeadM[idx[k]];
                mHeadW += wt[k];
            }
            if (tile.isMarineConnected[idx[k]] != 0u) connW += wt[k];
        }
        out.isMarineConnected = (connW >= 0.5);
        out.marineHeadM = (mHeadW >= 0.5) ? (mHeadSum / mHeadW) : CascadeDryHeadM;
    }
    if (tile.hasStratigraphy) {
        out.hasStratigraphy = true;
        out.topLayerCompetence = std::clamp(bilerp(
            tile.topLayerCompetence[idx[0]], tile.topLayerCompetence[idx[1]],
            tile.topLayerCompetence[idx[2]], tile.topLayerCompetence[idx[3]], tx, tz), 0.05, 0.98);
        out.subLayerCompetence = std::clamp(bilerp(
            tile.subLayerCompetence[idx[0]], tile.subLayerCompetence[idx[1]],
            tile.subLayerCompetence[idx[2]], tile.subLayerCompetence[idx[3]], tx, tz), 0.05, 0.98);
        out.contactDepthM = std::max(0.0, bilerp(
            tile.contactDepthM[idx[0]], tile.contactDepthM[idx[1]],
            tile.contactDepthM[idx[2]], tile.contactDepthM[idx[3]], tx, tz));
    }
    if (tile.hasStructuralForcing) {
        CascadeStructuralForcing sf{};
        geometry::Vec3 strikeSum{};
        double validW = 0.0;
        size_t domK = 0u;
        for (size_t k = 0; k < 4u; ++k) {
            if (wt[k] > wt[domK]) domK = k;
            const auto& c = tile.structural[idx[k]];
            if (!c.valid) continue;
            validW += wt[k];
            const geometry::Vec3 st = (geometry::dot(strikeSum, c.strikeAxis) < 0.0) ? (c.strikeAxis * -1.0) : c.strikeAxis;
            strikeSum = strikeSum + st * wt[k];
            sf.orogenIntensity += wt[k] * c.orogenIntensity;
            sf.faultThrowM += wt[k] * c.faultThrowM;
            sf.faultSignedDistM += wt[k] * c.faultSignedDistM;
            sf.convergenceRate += wt[k] * c.convergenceRate;
            sf.crustThicknessM += wt[k] * c.crustThicknessM;
            sf.exhumationM += wt[k] * c.exhumationM;
            sf.volcanicEdificeM += wt[k] * c.volcanicEdificeM;
            sf.groundTempK += wt[k] * c.groundTempK;
            sf.precipMYr += wt[k] * c.precipMYr;
        }
        if (validW > 0.5) {
            const double invW = 1.0 / validW;
            const geometry::Vec3 stTan = strikeSum - unitDir * geometry::dot(strikeSum, unitDir);
            sf.strikeAxis = (geometry::length(stTan) > 1.0e-12) ? geometry::normalized(stTan) : geometry::Vec3{};
            sf.orogenIntensity *= invW; sf.faultThrowM *= invW; sf.faultSignedDistM *= invW;
            sf.convergenceRate *= invW; sf.crustThicknessM *= invW; sf.exhumationM *= invW;
            sf.volcanicEdificeM *= invW; sf.groundTempK *= invW; sf.precipMYr *= invW;
            sf.regime = tile.structural[idx[domK]].regime;
            sf.valid = true;
            out.structural = sf;
        }
    }

    double lithSum = 0.0;
    for (size_t c = 0; c < 4u; ++c) {
        const double v = std::max(0.0, bilerp(
            tile.lithology[idx[0]].shares[c], tile.lithology[idx[1]].shares[c],
            tile.lithology[idx[2]].shares[c], tile.lithology[idx[3]].shares[c], tx, tz));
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
        for (size_t c = 0; c < 4u; ++c) b.lithologyIntegral[c] += w * tile.lithology[idx].shares[c];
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
    // Coupled solid mass conservation: bedrock <-> sediment conversion preserves sum(bedrock + sediment).
    const double actualSolid = actual.bedrockIntegral + actual.sedimentIntegral;
    const double targetSolid = target.bedrockIntegral + target.sedimentIntegral;
    maxErr = std::max(maxErr, relErr(actualSolid, targetSolid, areaScale));
    maxErr = std::max(maxErr, relErr(actual.bedrockIntegral + tile.bedrockToSedimentIntegral, target.bedrockIntegral, areaScale));
    maxErr = std::max(maxErr, relErr(actual.sedimentIntegral - tile.bedrockToSedimentIntegral, target.sedimentIntegral, areaScale));
    maxErr = std::max(maxErr, relErr(actual.waterIntegral, target.waterIntegral, areaScale));
    maxErr = std::max(maxErr, relErr(actual.iceIntegral, target.iceIntegral, areaScale));
    maxErr = std::max(maxErr, relErr(actual.dischargeIntegral, target.dischargeIntegral, areaScale));
    for (size_t c = 0; c < 4u; ++c) {
        maxErr = std::max(maxErr, relErr(actual.lithologyIntegral[c], target.lithologyIntegral[c], areaScale));
    }
    return maxErr;
}

} // namespace derivean::geomorphology
