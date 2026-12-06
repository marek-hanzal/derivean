#include "geomorphology/fn/CascadePasses.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean::geomorphology::detail {
namespace {

void projectNonNegativeConserved(std::vector<double>& field,
                                 const std::vector<double>& base,
                                 const std::vector<double>& weight,
                                 const std::vector<double>& mask) noexcept {
    double baseInt = 0.0;
    double curInt = 0.0;
    const size_t n = field.size();
    for (size_t i = 0; i < n; ++i) {
        const double wm = weight[i] * mask[i];
        if (!(wm > 0.0)) continue;
        baseInt += wm * base[i];
        curInt += wm * std::max(0.0, field[i]);
    }
    if (baseInt <= 0.0) {
        for (size_t i = 0; i < n; ++i) field[i] = (1.0 - mask[i]) * base[i];
        return;
    }
    if (!(curInt > 1.0e-30)) {
        for (size_t i = 0; i < n; ++i) field[i] = base[i];
        return;
    }
    const double scale = baseInt / curInt;
    for (size_t i = 0; i < n; ++i) {
        const double m = mask[i];
        field[i] = (m > 0.0) ? ((1.0 - m) * base[i] + m * (scale * std::max(0.0, field[i]))) : base[i];
    }
}

void projectLithologyConserved(std::vector<CascadeLithology>& lith,
                               const std::vector<CascadeLithology>& base,
                               const std::vector<double>& weight,
                               const std::vector<double>& mask) {
    const size_t n = lith.size();
    std::array<double, 4> targetCol{};
    std::vector<size_t> active;
    active.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const double wm = weight[i] * mask[i];
        if (!(wm > 0.0)) continue;
        active.push_back(i);
        for (size_t c = 0; c < 4u; ++c) targetCol[c] += wm * base[i].shares[c];
    }
    if (active.empty()) {
        for (size_t i = 0; i < n; ++i) lith[i] = base[i];
        return;
    }
    std::vector<std::array<double, 4>> mat(active.size());
    for (size_t k = 0; k < active.size(); ++k) {
        const size_t i = active[k];
        const double r = weight[i] * mask[i];
        for (size_t c = 0; c < 4u; ++c) {
            mat[k][c] = (targetCol[c] > 0.0) ? (r * std::max(1.0e-9, lith[i].shares[c])) : 0.0;
        }
    }
    // Deterministic Sinkhorn-Knopp biproportional scaling (Sinkhorn & Knopp 1967; docs/credits/numerics.md)
    // conserving both pointwise simplex (sum_c share_c == 1) and tile-wide per-lithology mass integrals to < 1e-14.
    for (int iter = 0; iter < 64; ++iter) {
        double maxErr = 0.0;
        for (size_t k = 0; k < active.size(); ++k) {
            const double targetRow = weight[active[k]] * mask[active[k]];
            const double rowSum = mat[k][0] + mat[k][1] + mat[k][2] + mat[k][3];
            if (rowSum > 0.0) {
                const double inv = targetRow / rowSum;
                maxErr = std::max(maxErr, std::abs(inv - 1.0));
                for (size_t c = 0; c < 4u; ++c) mat[k][c] *= inv;
            }
        }
        std::array<double, 4> colSum{};
        for (size_t k = 0; k < active.size(); ++k) {
            for (size_t c = 0; c < 4u; ++c) colSum[c] += mat[k][c];
        }
        for (size_t c = 0; c < 4u; ++c) {
            if (!(targetCol[c] > 0.0) || !(colSum[c] > 0.0)) continue;
            const double inv = targetCol[c] / colSum[c];
            maxErr = std::max(maxErr, std::abs(inv - 1.0));
            for (size_t k = 0; k < active.size(); ++k) mat[k][c] *= inv;
        }
        if (maxErr < 1.0e-14) break;
    }
    for (size_t i = 0; i < n; ++i) lith[i] = base[i];
    for (size_t k = 0; k < active.size(); ++k) {
        const size_t i = active[k];
        const double m = mask[i];
        const double r = weight[i] * m;
        const double invR = (r > 0.0) ? (1.0 / r) : 0.0;
        for (size_t c = 0; c < 4u; ++c) {
            lith[i].shares[c] = (1.0 - m) * base[i].shares[c] + m * (mat[k][c] * invR);
        }
    }
}

} // namespace

void runCascadeConservePass(CascadeTile& tile, const CascadeBuildScratch& scratch, core::Workers* /*workers*/) {
    // Deterministic canonical row-major conservation projection (bit-identical on 1 vs N threads).
    const size_t n = tile.nodeCount();
    projectNonNegativeConserved(tile.iceThicknessM, scratch.baseIceThicknessM, tile.nodeWeight, scratch.boundaryMask);
    projectNonNegativeConserved(tile.riverDischargeM3Yr, scratch.baseDischargeM3Yr, tile.nodeWeight, scratch.boundaryMask);
    projectLithologyConserved(tile.lithology, scratch.baseLithology, tile.nodeWeight, scratch.boundaryMask);

    // Coupled solid mass conservation (`sum(bedrockM + sedimentM)` exact, preserving newly eroded
    // glacial moraines, fluvial deposits, and scree via tracked `bedrock -> sediment` conversion).
    double solidResidual = 0.0;
    double maskArea = 0.0;
    double sedDeltaInt = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double m = scratch.boundaryMask[i];
        tile.sedimentM[i] = (m > 0.0)
            ? ((1.0 - m) * scratch.baseSedimentM[i] + m * std::max(0.0, tile.sedimentM[i]))
            : scratch.baseSedimentM[i];
        const double w = tile.nodeWeight[i];
        if (!(w > 0.0)) continue;
        const double curSolid = tile.bedrockM[i] + tile.sedimentM[i];
        const double baseSolid = scratch.baseBedrockM[i] + scratch.baseSedimentM[i];
        solidResidual += w * (curSolid - baseSolid);
        sedDeltaInt += w * (tile.sedimentM[i] - scratch.baseSedimentM[i]);
        maskArea += w * m;
    }
    const double shift = (maskArea > 1.0e-30) ? (solidResidual / maskArea) : 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double m = scratch.boundaryMask[i];
        tile.bedrockM[i] = (m > 0.0) ? (tile.bedrockM[i] - shift * m) : scratch.baseBedrockM[i];
        tile.elevationM[i] = tile.bedrockM[i] + tile.sedimentM[i] + tile.iceThicknessM[i];
    }
    tile.bedrockToSedimentIntegral = sedDeltaInt;

    // Liquid water conservation preserving distinct marine, freshwater, and river identities.
    if (tile.hasWaterIdentity) {
        projectNonNegativeConserved(tile.freshwaterDepthM, scratch.baseFreshwaterDepthM, tile.nodeWeight, scratch.boundaryMask);
        projectNonNegativeConserved(tile.riverDepthM, scratch.baseRiverDepthM, tile.nodeWeight, scratch.boundaryMask);
        double curWaterInt = 0.0, baseWaterInt = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const double mHead = tile.marineHeadM[i];
            const double dMarine = (mHead > CascadeDryHeadM * 0.5 && mHead > tile.elevationM[i])
                ? (mHead - tile.elevationM[i]) : 0.0;
            tile.waterDepthM[i] = std::max({dMarine, tile.freshwaterDepthM[i], tile.riverDepthM[i]});
            if (tile.nodeWeight[i] > 0.0 && scratch.boundaryMask[i] > 0.0) {
                curWaterInt += tile.nodeWeight[i] * scratch.boundaryMask[i] * tile.waterDepthM[i];
                baseWaterInt += tile.nodeWeight[i] * scratch.boundaryMask[i] * scratch.baseWaterDepthM[i];
            }
        }
        const double tol = 1.0e-13 * std::max(tile.parentBudget.areaSum, 1.0e-30);
        if (std::abs(curWaterInt - baseWaterInt) > tol) {
            projectNonNegativeConserved(tile.waterDepthM, scratch.baseWaterDepthM, tile.nodeWeight, scratch.boundaryMask);
        }
    } else {
        projectNonNegativeConserved(tile.waterDepthM, scratch.baseWaterDepthM, tile.nodeWeight, scratch.boundaryMask);
    }
}

} // namespace derivean::geomorphology::detail
