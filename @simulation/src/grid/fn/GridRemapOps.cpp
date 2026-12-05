// Deterministic domain-agnostic remapping primitives on S² (Jones 1999; Farhat et al. 1998).
#include "grid/fn/GridRemap.hpp"

#include "core/service/Workers.hpp"
#include "geometry/fn/Frame.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>

namespace derivean::grid {
namespace {

template <typename Fn>
void runRows(int32_t count, core::Workers* workers, Fn&& fn) {
    if (workers && count >= 1024) workers->parallelFor(int(count), fn, 256);
    else fn(0, int(count));
}

inline geometry::Vec3 projectTangent(geometry::Vec3 v, geometry::Vec3 normal) {
    return v - normal * dot(v, normal);
}

// Solves G * x = rhs where G = sum_i (I - n_i n_i^T) is the 3x3 SPD tangent-projection Gram matrix.
geometry::Vec3 solveTangentGram(const IcoGrid& grid, geometry::Vec3 rhs) {
    double g00 = 0.0, g01 = 0.0, g02 = 0.0, g11 = 0.0, g12 = 0.0, g22 = 0.0;
    for (int32_t i = 0; i < grid.cells; ++i) {
        const auto c = grid.centre[std::size_t(i)];
        g00 += 1.0 - c.x * c.x; g01 -= c.x * c.y; g02 -= c.x * c.z; g11 += 1.0 - c.y * c.y; g12 -= c.y * c.z; g22 += 1.0 - c.z * c.z;
    }
    const double c00 = g11 * g22 - g12 * g12, c01 = g02 * g12 - g01 * g22, c02 = g01 * g12 - g02 * g11;
    const double c11 = g00 * g22 - g02 * g02, c12 = g01 * g02 - g00 * g12, c22 = g00 * g11 - g01 * g01;
    const double det = g00 * c00 + g01 * c01 + g02 * c02;
    if (!(std::abs(det) > 1.0e-18)) return {};
    const double inv = 1.0 / det;
    return {(c00 * rhs.x + c01 * rhs.y + c02 * rhs.z) * inv, (c01 * rhs.x + c11 * rhs.y + c12 * rhs.z) * inv, (c02 * rhs.x + c12 * rhs.y + c22 * rhs.z) * inv};
}

} // namespace

void remapExtensiveRaw(const RemapOverlapCsr& map, std::span<const double> src,
                       std::span<double> dst, core::Workers* workers) {
    assert(int32_t(src.size()) == map.srcCells && int32_t(dst.size()) == map.dstCells);
    runRows(map.dstCells, workers, [&](int begin, int end) {
        for (int j = begin; j < end; ++j) {
            double sum = 0.0;
            for (int32_t k = map.rowOffsets[std::size_t(j)]; k < map.rowOffsets[std::size_t(j + 1)]; ++k) {
                const int32_t i = map.srcCols[std::size_t(k)];
                const double aSrc = map.srcAreaM2[std::size_t(i)];
                if (aSrc > 0.0) sum += (map.overlapAreaM2[std::size_t(k)] / aSrc) * src[std::size_t(i)];
            }
            dst[std::size_t(j)] = sum;
        }
    });
}

void remapAreaDensityRaw(const RemapOverlapCsr& map, std::span<const double> src,
                         std::span<double> dst, core::Workers* workers) {
    assert(int32_t(src.size()) == map.srcCells && int32_t(dst.size()) == map.dstCells);
    runRows(map.dstCells, workers, [&](int begin, int end) {
        for (int j = begin; j < end; ++j) {
            double num = 0.0;
            for (int32_t k = map.rowOffsets[std::size_t(j)]; k < map.rowOffsets[std::size_t(j + 1)]; ++k)
                num += map.overlapAreaM2[std::size_t(k)] * src[std::size_t(map.srcCols[std::size_t(k)])];
            const double aDst = map.dstAreaM2[std::size_t(j)];
            dst[std::size_t(j)] = aDst > 0.0 ? (num / aDst) : 0.0;
        }
    });
}

void remapCapacityWeightedRaw(const RemapOverlapCsr& map, std::span<const double> srcCapacity,
                              std::span<const double> srcIntensive, std::span<double> dstCapacity,
                              std::span<double> dstIntensive, core::Workers* workers) {
    assert(int32_t(srcCapacity.size()) == map.srcCells && int32_t(srcIntensive.size()) == map.srcCells);
    assert(int32_t(dstCapacity.size()) == map.dstCells && int32_t(dstIntensive.size()) == map.dstCells);
    runRows(map.dstCells, workers, [&](int begin, int end) {
        for (int j = begin; j < end; ++j) {
            double capSum = 0.0, numSum = 0.0;
            for (int32_t k = map.rowOffsets[std::size_t(j)]; k < map.rowOffsets[std::size_t(j + 1)]; ++k) {
                const int32_t i = map.srcCols[std::size_t(k)];
                const double aSrc = map.srcAreaM2[std::size_t(i)];
                if (!(aSrc > 0.0)) continue;
                const double c = (map.overlapAreaM2[std::size_t(k)] / aSrc) * srcCapacity[std::size_t(i)];
                capSum += c;
                numSum += c * srcIntensive[std::size_t(i)];
            }
            dstCapacity[std::size_t(j)] = capSum;
            dstIntensive[std::size_t(j)] = capSum > 0.0 ? (numSum / capSum) : 0.0;
        }
    });
}

void prolongTangentWorkConservingRaw(const RemapPlan& plan, std::span<const geometry::Vec3> coarseVec,
                                     std::span<geometry::Vec3> fineVec, core::Workers* workers) {
    const auto& wm = plan.coarseToFineWork;
    const IcoGrid& coarse = plan.srcIsCoarser ? *plan.src : *plan.dst;
    const IcoGrid& fine = plan.srcIsCoarser ? *plan.dst : *plan.src;
    assert(int32_t(coarseVec.size()) == wm.coarseCells && int32_t(fineVec.size()) == wm.fineCells);
    geometry::Vec3 bSum{};
    for (int32_t i = 0; i < wm.coarseCells; ++i)
        bSum = bSum + projectTangent(coarseVec[std::size_t(i)], coarse.centre[std::size_t(i)]);
    const geometry::Vec3 alpha = solveTangentGram(coarse, bSum);
    runRows(wm.fineCells, workers, [&](int begin, int end) {
        for (int j = begin; j < end; ++j) {
            const auto v = wm.coarseVerts[std::size_t(j)];
            const auto w = wm.weights[std::size_t(j)];
            const geometry::Vec3 u3 =
                (coarseVec[std::size_t(v[0])] - projectTangent(alpha, coarse.centre[std::size_t(v[0])])) * w[0] +
                (coarseVec[std::size_t(v[1])] - projectTangent(alpha, coarse.centre[std::size_t(v[1])])) * w[1] +
                (coarseVec[std::size_t(v[2])] - projectTangent(alpha, coarse.centre[std::size_t(v[2])])) * w[2] + alpha;
            fineVec[std::size_t(j)] = projectTangent(u3, fine.centre[std::size_t(j)]);
        }
    });
}

void restrictTangentForceWorkConservingRaw(const RemapPlan& plan, std::span<const geometry::Vec3> fineForce,
                                           std::span<geometry::Vec3> coarseForce, core::Workers* workers) {
    const auto& wm = plan.coarseToFineWork;
    const IcoGrid& coarse = plan.srcIsCoarser ? *plan.src : *plan.dst;
    const IcoGrid& fine = plan.srcIsCoarser ? *plan.dst : *plan.src;
    assert(int32_t(fineForce.size()) == wm.fineCells && int32_t(coarseForce.size()) == wm.coarseCells);
    runRows(wm.coarseCells, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            geometry::Vec3 fSum{};
            for (int32_t k = wm.coarseOffsets[std::size_t(i)]; k < wm.coarseOffsets[std::size_t(i + 1)]; ++k) {
                const auto fj = std::size_t(wm.fineIndices[std::size_t(k)]);
                fSum = fSum + projectTangent(fineForce[fj], fine.centre[fj]) * wm.fineWeights[std::size_t(k)];
            }
            coarseForce[std::size_t(i)] = projectTangent(fSum, coarse.centre[std::size_t(i)]);
        }
    });
    geometry::Vec3 sumFine{}, sumCoarse{};
    for (int32_t j = 0; j < wm.fineCells; ++j)
        sumFine = sumFine + projectTangent(fineForce[std::size_t(j)], fine.centre[std::size_t(j)]);
    for (int32_t i = 0; i < wm.coarseCells; ++i) sumCoarse = sumCoarse + coarseForce[std::size_t(i)];
    const geometry::Vec3 beta = solveTangentGram(coarse, sumFine - sumCoarse);
    runRows(wm.coarseCells, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i)
            coarseForce[std::size_t(i)] = coarseForce[std::size_t(i)] + projectTangent(beta, coarse.centre[std::size_t(i)]);
    });
}

void remapTangentTensorRaw(const RemapPlan& plan, bool forward,
                           std::span<const TangentTensor2D> srcTensor,
                           std::span<TangentTensor2D> dstTensor, core::Workers* workers) {
    const RemapOverlapCsr& map = forward ? plan.srcToDst : plan.dstToSrc;
    const IcoGrid& srcGrid = forward ? *plan.src : *plan.dst;
    const IcoGrid& dstGrid = forward ? *plan.dst : *plan.src;
    assert(int32_t(srcTensor.size()) == map.srcCells && int32_t(dstTensor.size()) == map.dstCells);
    runRows(map.dstCells, workers, [&](int begin, int end) {
        for (int j = begin; j < end; ++j) {
            const geometry::Vec3 cDst = dstGrid.centre[std::size_t(j)];
            const auto fDst = geometry::geographicFrame(cDst);
            double sxx = 0.0, syy = 0.0, sxy = 0.0, wSum = 0.0;
            for (int32_t k = map.rowOffsets[std::size_t(j)]; k < map.rowOffsets[std::size_t(j + 1)]; ++k) {
                const int32_t i = map.srcCols[std::size_t(k)];
                const double w = map.overlapAreaM2[std::size_t(k)];
                const geometry::Vec3 cSrc = srcGrid.centre[std::size_t(i)];
                const auto fSrc = geometry::geographicFrame(cSrc);
                const geometry::Vec3 e1 = geometry::transport(fSrc.first, cSrc, cDst);
                const geometry::Vec3 e2 = geometry::transport(fSrc.second, cSrc, cDst);
                const double c11 = dot(e1, fDst.first), c12 = dot(e2, fDst.first);
                const double c21 = dot(e1, fDst.second), c22 = dot(e2, fDst.second);
                const auto& t = srcTensor[std::size_t(i)];
                const double t11 = c11 * (t.xx * c11 + t.xy * c12) + c12 * (t.xy * c11 + t.yy * c12);
                const double t22 = c21 * (t.xx * c21 + t.xy * c22) + c22 * (t.xy * c21 + t.yy * c22);
                const double t12 = c11 * (t.xx * c21 + t.xy * c22) + c12 * (t.xy * c21 + t.yy * c22);
                sxx += w * t11; syy += w * t22; sxy += w * t12; wSum += w;
            }
            const double inv = wSum > 0.0 ? (1.0 / wSum) : 0.0;
            dstTensor[std::size_t(j)] = {sxx * inv, syy * inv, sxy * inv};
        }
    });
}

void remapAxialOrientationRaw(const RemapPlan& plan, bool forward,
                              std::span<const AxialOrientation> srcAxis,
                              std::span<AxialOrientation> dstAxis, core::Workers* workers) {
    const RemapOverlapCsr& map = forward ? plan.srcToDst : plan.dstToSrc;
    const IcoGrid& srcGrid = forward ? *plan.src : *plan.dst;
    const IcoGrid& dstGrid = forward ? *plan.dst : *plan.src;
    assert(int32_t(srcAxis.size()) == map.srcCells && int32_t(dstAxis.size()) == map.dstCells);
    runRows(map.dstCells, workers, [&](int begin, int end) {
        for (int j = begin; j < end; ++j) {
            const geometry::Vec3 cDst = dstGrid.centre[std::size_t(j)];
            const auto fDst = geometry::geographicFrame(cDst);
            double qxx = 0.0, qyy = 0.0, qxy = 0.0, wSum = 0.0;
            for (int32_t k = map.rowOffsets[std::size_t(j)]; k < map.rowOffsets[std::size_t(j + 1)]; ++k) {
                const int32_t i = map.srcCols[std::size_t(k)];
                const double w = map.overlapAreaM2[std::size_t(k)];
                const auto& sf = srcAxis[std::size_t(i)];
                wSum += w;
                if (!(sf.strength > 0.0) || !(length(sf.axis) > 1.0e-12)) continue;
                const geometry::Vec3 ax = geometry::transport(normalized(sf.axis), srcGrid.centre[std::size_t(i)], cDst);
                const double x = dot(ax, fDst.first), y = dot(ax, fDst.second);
                const double s = w * std::clamp(sf.strength, 0.0, 1.0);
                qxx += s * (x * x - 0.5);
                qyy += s * (y * y - 0.5);
                qxy += s * (x * y);
            }
            if (!(wSum > 0.0)) { dstAxis[std::size_t(j)] = {}; continue; }
            const double d = 0.5 * (qxx - qyy) / wSum;
            const double off = qxy / wSum;
            const double strength = std::clamp(2.0 * std::sqrt(d * d + off * off), 0.0, 1.0);
            if (!(strength > 1.0e-12)) { dstAxis[std::size_t(j)] = {fDst.first, 0.0}; continue; }
            const double r = std::sqrt(d * d + off * off);
            const double vx = d >= 0.0 ? (d + r) : off;
            const double vy = d >= 0.0 ? off : (r - d);
            const double vLen = std::sqrt(vx * vx + vy * vy);
            const double cx = vLen > 1.0e-15 ? vx / vLen : 0.0;
            const double cy = vLen > 1.0e-15 ? vy / vLen : 1.0;
            dstAxis[std::size_t(j)] = {normalized(fDst.first * cx + fDst.second * cy), strength};
        }
    });
}

void remapBoolCoverageRaw(const RemapOverlapCsr& map, std::span<const uint8_t> srcFlag,
                          std::span<BoolCoverage> dstCoverage, core::Workers* workers) {
    assert(int32_t(srcFlag.size()) == map.srcCells && int32_t(dstCoverage.size()) == map.dstCells);
    runRows(map.dstCells, workers, [&](int begin, int end) {
        for (int j = begin; j < end; ++j) {
            double hitArea = 0.0;
            bool any = false, all = true;
            for (int32_t k = map.rowOffsets[std::size_t(j)]; k < map.rowOffsets[std::size_t(j + 1)]; ++k) {
                const bool w = srcFlag[std::size_t(map.srcCols[std::size_t(k)])] != 0;
                any |= w;
                all &= w;
                if (w) hitArea += map.overlapAreaM2[std::size_t(k)];
            }
            const double aDst = map.dstAreaM2[std::size_t(j)];
            dstCoverage[std::size_t(j)] = {aDst > 0.0 ? std::clamp(hitArea / aDst, 0.0, 1.0) : 0.0, any, any && all};
        }
    });
}

void restrictBoundaryFluxRaw(const BoundaryEdgeMap& map, std::span<const double> fineEdgeFlux,
                             std::span<double> coarseEdgeFlux, core::Workers* workers) {
    assert(int32_t(fineEdgeFlux.size()) == map.fineEdges && int32_t(coarseEdgeFlux.size()) == map.coarseEdges);
    runRows(map.coarseEdges, workers, [&](int begin, int end) {
        for (int ce = begin; ce < end; ++ce) {
            double sum = 0.0;
            for (int32_t k = map.coarseOffsets[std::size_t(ce)]; k < map.coarseOffsets[std::size_t(ce + 1)]; ++k)
                sum += map.signedShare[std::size_t(k)] * fineEdgeFlux[std::size_t(map.fineEdgeIdx[std::size_t(k)])];
            coarseEdgeFlux[std::size_t(ce)] = sum;
        }
    });
}

} // namespace derivean::grid
