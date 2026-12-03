#include "tectonics/fn/CrustTransportInternal.hpp"

#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

#if defined(__aarch64__)
#include <arm_neon.h>
#elif defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
#include <immintrin.h>
#endif

namespace derivean::tectonics {

// Bit-identical 8-lane double neighbor gradient & min/max pass (NEON 4x128 / AVX2 2x256 / scalar fma).
void computeStencilGradients8(const CellStencil& meanS,
                              const CellStencil* __restrict stencils,
                              const int32_t* __restrict nbrs,
                              const CrustTransportGeometry::Face* __restrict faces,
                              uint8_t deg,
                              double* __restrict slopeX, double* __restrict slopeY,
                              double* __restrict lo, double* __restrict hi) {
#if defined(__aarch64__)
    const float64x2_t m0 = vld1q_f64(meanS.v);
    const float64x2_t m1 = vld1q_f64(meanS.v + 2);
    const float64x2_t m2 = vld1q_f64(meanS.v + 4);
    const float64x2_t m3 = vld1q_f64(meanS.v + 6);
    float64x2_t lo0 = m0, lo1 = m1, lo2 = m2, lo3 = m3;
    float64x2_t hi0 = m0, hi1 = m1, hi2 = m2, hi3 = m3;
    float64x2_t sx0 = vdupq_n_f64(0.0), sx1 = vdupq_n_f64(0.0);
    float64x2_t sx2 = vdupq_n_f64(0.0), sx3 = vdupq_n_f64(0.0);
    float64x2_t sy0 = vdupq_n_f64(0.0), sy1 = vdupq_n_f64(0.0);
    float64x2_t sy2 = vdupq_n_f64(0.0), sy3 = vdupq_n_f64(0.0);
    for (int k = 0; k < deg; ++k) {
        const double* adj = stencils[std::size_t(nbrs[k])].v;
        const float64x2_t a0 = vld1q_f64(adj);
        const float64x2_t a1 = vld1q_f64(adj + 2);
        const float64x2_t a2 = vld1q_f64(adj + 4);
        const float64x2_t a3 = vld1q_f64(adj + 6);
        const float64x2_t d0 = vsubq_f64(a0, m0);
        const float64x2_t d1 = vsubq_f64(a1, m1);
        const float64x2_t d2 = vsubq_f64(a2, m2);
        const float64x2_t d3 = vsubq_f64(a3, m3);
        const float64x2_t wx = vdupq_n_f64(faces[k].weight.x);
        const float64x2_t wy = vdupq_n_f64(faces[k].weight.y);
        sx0 = vfmaq_f64(sx0, d0, wx);
        sx1 = vfmaq_f64(sx1, d1, wx);
        sx2 = vfmaq_f64(sx2, d2, wx);
        sx3 = vfmaq_f64(sx3, d3, wx);
        sy0 = vfmaq_f64(sy0, d0, wy);
        sy1 = vfmaq_f64(sy1, d1, wy);
        sy2 = vfmaq_f64(sy2, d2, wy);
        sy3 = vfmaq_f64(sy3, d3, wy);
        lo0 = vminq_f64(lo0, a0);
        lo1 = vminq_f64(lo1, a1);
        lo2 = vminq_f64(lo2, a2);
        lo3 = vminq_f64(lo3, a3);
        hi0 = vmaxq_f64(hi0, a0);
        hi1 = vmaxq_f64(hi1, a1);
        hi2 = vmaxq_f64(hi2, a2);
        hi3 = vmaxq_f64(hi3, a3);
    }
    vst1q_f64(slopeX, sx0);
    vst1q_f64(slopeX + 2, sx1);
    vst1q_f64(slopeX + 4, sx2);
    vst1q_f64(slopeX + 6, sx3);
    vst1q_f64(slopeY, sy0);
    vst1q_f64(slopeY + 2, sy1);
    vst1q_f64(slopeY + 4, sy2);
    vst1q_f64(slopeY + 6, sy3);
    vst1q_f64(lo, lo0);
    vst1q_f64(lo + 2, lo1);
    vst1q_f64(lo + 4, lo2);
    vst1q_f64(lo + 6, lo3);
    vst1q_f64(hi, hi0);
    vst1q_f64(hi + 2, hi1);
    vst1q_f64(hi + 4, hi2);
    vst1q_f64(hi + 6, hi3);
#elif defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
    const __m256d m0 = _mm256_load_pd(meanS.v);
    const __m256d m1 = _mm256_load_pd(meanS.v + 4);
    __m256d lo0 = m0, lo1 = m1, hi0 = m0, hi1 = m1;
    __m256d sx0 = _mm256_setzero_pd(), sx1 = _mm256_setzero_pd();
    __m256d sy0 = _mm256_setzero_pd(), sy1 = _mm256_setzero_pd();
    for (int k = 0; k < deg; ++k) {
        const double* adj = stencils[std::size_t(nbrs[k])].v;
        const __m256d a0 = _mm256_load_pd(adj);
        const __m256d a1 = _mm256_load_pd(adj + 4);
        const __m256d d0 = _mm256_sub_pd(a0, m0);
        const __m256d d1 = _mm256_sub_pd(a1, m1);
        const __m256d wx = _mm256_set1_pd(faces[k].weight.x);
        const __m256d wy = _mm256_set1_pd(faces[k].weight.y);
        sx0 = _mm256_fmadd_pd(d0, wx, sx0);
        sx1 = _mm256_fmadd_pd(d1, wx, sx1);
        sy0 = _mm256_fmadd_pd(d0, wy, sy0);
        sy1 = _mm256_fmadd_pd(d1, wy, sy1);
        lo0 = _mm256_min_pd(lo0, a0);
        lo1 = _mm256_min_pd(lo1, a1);
        hi0 = _mm256_max_pd(hi0, a0);
        hi1 = _mm256_max_pd(hi1, a1);
    }
    _mm256_storeu_pd(slopeX, sx0);
    _mm256_storeu_pd(slopeX + 4, sx1);
    _mm256_storeu_pd(slopeY, sy0);
    _mm256_storeu_pd(slopeY + 4, sy1);
    _mm256_storeu_pd(lo, lo0);
    _mm256_storeu_pd(lo + 4, lo1);
    _mm256_storeu_pd(hi, hi0);
    _mm256_storeu_pd(hi + 4, hi1);
#else
    for (int s = 0; s < 8; ++s) {
        lo[s] = hi[s] = meanS.v[s];
        slopeX[s] = slopeY[s] = 0.0;
    }
    for (int k = 0; k < deg; ++k) {
        const double* adj = stencils[std::size_t(nbrs[k])].v;
        const double wx = faces[k].weight.x;
        const double wy = faces[k].weight.y;
        for (int s = 0; s < 8; ++s) {
            const double a = adj[s];
            const double d = a - meanS.v[s];
            slopeX[s] = std::fma(d, wx, slopeX[s]);
            slopeY[s] = std::fma(d, wy, slopeY[s]);
            lo[s] = std::min(lo[s], a);
            hi[s] = std::max(hi[s], a);
        }
    }
#endif
}

std::shared_ptr<const CrustTransportGeometry> makeCrustTransportGeometry(
    std::shared_ptr<const grid::IcoGrid> grid, core::Workers* workers) {
    auto geometry = std::make_shared<CrustTransportGeometry>();
    geometry->grid = std::move(grid);
    const auto& mesh = *geometry->grid;
    geometry->cells.resize(std::size_t(mesh.cells));
    geometry->invArea.resize(std::size_t(mesh.cells));
    geometry->leftMask.resize(std::size_t(mesh.cells));
    for (int i = 0; i < mesh.cells; ++i) geometry->invArea[std::size_t(i)] = 1.0 / mesh.area[std::size_t(i)];
    const double inverseSpacing = 1.0 / mesh.meanSpacing;
    const double project = geometry::PlanetRadius * inverseSpacing;
    std::vector<geometry::Vec3> centroids(std::size_t(mesh.cells));
    forTransportCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            geometry::Vec3 boundary{};
            uint8_t mask = 0;
            for (int k = 0; k < mesh.degree[i]; ++k) {
                const auto& edge = mesh.edges[mesh.cellEdges[i][k]];
                const bool isLeft = (edge.left == i);
                if (isLeft) mask |= uint8_t(1u << k);
                boundary = boundary + edge.normal * (isLeft ? edge.length : -edge.length);
            }
            geometry->leftMask[std::size_t(i)] = mask;
            centroids[i] = boundary * (-geometry::PlanetRadius / (2.0 * mesh.area[i]));
        }
    });
    forTransportCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const geometry::Vec3 radial = mesh.centre[i];
            const geometry::Vec3 axis = std::abs(radial.z) < 0.9 ? geometry::Vec3{0, 0, 1} : geometry::Vec3{1, 0, 0};
            const geometry::Vec3 x = normalized(cross(axis, radial));
            const geometry::Vec3 y = cross(radial, x);
            const auto tangent = [&](geometry::Vec3 v, double scale) -> std::pair<double, double> {
                return {dot(v, x) * scale, dot(v, y) * scale};
            };
            std::array<std::pair<double, double>, 6> neighbor{};
            double xx = 0.0, yy = 0.0, xy = 0.0;
            for (int k = 0; k < mesh.degree[i]; ++k) {
                const auto d = tangent(centroids[mesh.neighbors[i][k]] - centroids[i], project);
                neighbor[k] = d;
                xx += d.first * d.first;
                xy += d.first * d.second;
                yy += d.second * d.second;
            }
            const double determinant = xx * yy - xy * xy;
            for (int k = 0; k < mesh.degree[i]; ++k) {
                const grid::IcoEdge& edge = mesh.edges[mesh.cellEdges[i][k]];
                const geometry::Vec3 mid = normalized(mesh.triangles[edge.triA].circumcentre + mesh.triangles[edge.triB].circumcentre);
                const auto [dx, dy] = neighbor[k];
                const auto [cx, cy] = tangent(mid - centroids[i], project);
                const auto [ox, oy] = tangent(edge.normal, edge.left == i ? inverseSpacing : -inverseSpacing);
                auto& face = geometry->cells[i][k];
                face.weight = {(yy * dx - xy * dy) / determinant, (xx * dy - xy * dx) / determinant};
                face.centre = {cx, cy};
                face.outwardPerM = {ox, oy};
            }
        }
    });
    return geometry;
}

} // namespace derivean::tectonics
