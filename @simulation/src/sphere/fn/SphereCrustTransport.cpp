// Finite-volume reconstruction, face transfer and host inventories share one
// owner (993 lines) so every tracer follows its accepted material parcel.
// Uses 64 B cache-line-aligned double CellStencil SIMD neighbor pass (NEON/AVX2),
// split 96 B ShippedEdgeCore + sparse 72 B ShippedEdgeMelt, zero-copy stationary
// cells, and exact double remainder conservation.
#include "sphere/fn/SphereCrust.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "profile/fn/StepProfile.hpp"
#include "planet/type/Planet.hpp"
#include "sphere/fn/SphereSlabPath.hpp"
#include "hydrology/type/RiverExchange.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(__aarch64__)
#include <arm_neon.h>
#elif defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
#include <immintrin.h>
#endif

namespace derivean::sim {

struct CrustTransportGeometry {
    struct Tangent {
        double x{}, y{};
    };
    struct Face {
        Tangent weight;
        Tangent centre;
        Tangent outwardPerM;
    };

    std::shared_ptr<const grid::IcoGrid> grid;
    std::vector<std::array<Face, 6>> cells;
    std::vector<double> invArea;
    std::vector<uint8_t> leftMask; // bit k set iff edges[cellEdges[i][k]].left == i
};
static_assert(sizeof(CrustTransportGeometry::Face) == 48);

namespace {

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

enum CoreHost : size_t {
    Felsic = 0, Basalt = 1, FelsicSediment = 2, BasaltSediment = 3, Residue = 4, Lid = 5, CoreHostCount = 6
};

// Single 64-byte cache-line double reconstruction stencil per cell:
// [0..5] = CoreHost densities (m), [6] = damage (0..1), [7] = cratonKeel (0..1).
struct alignas(64) CellStencil {
    double v[8]{};
};
static_assert(sizeof(CellStencil) == 64);

using CoreStocks = std::array<double, CoreHostCount>;

struct CoreTracers {
    double ageMoment{};
    double damageMoment{};
    double faultSlipMoment{};
    double cratonMoment{};
    double shallowWater{};
    double buriedWater{};
};

struct ColumnCore {
    CoreStocks stock{};
    CoreTracers tracers{};
};
static_assert(sizeof(ColumnCore) == 96);

struct ColumnMelt {
    std::array<double, 3> volume{};
    std::array<double, 3> enthalpy{};
    std::array<double, 3> water{};
    std::array<double, 3> carbonMol{};
};
static_assert(sizeof(ColumnMelt) == 96);

struct Sweep {
    int32_t donor{};
    double area{}, fraction{}, halfWidth{};
};

struct CrustTransportWorkspace {
    std::vector<ColumnCore> stateCore, nextStateCore;
    std::vector<ColumnMelt> stateMelt, nextStateMelt;
    std::vector<uint8_t> cellHasMelt, nextCellHasMelt;
    std::vector<CellStencil> stencil, nextStencil;
    std::vector<std::array<double, 3>> meltDens, nextMeltDens;
    std::vector<double> faultVal, nextFaultVal;
    std::vector<ColumnCore> remCore;
    std::vector<ColumnMelt> remMelt;
    std::vector<ColumnCore> shippedCore;
    std::vector<ColumnMelt> shippedMelt;
    std::vector<uint8_t> edgeHasMelt;
    std::vector<double> outflow;
    std::vector<Sweep> sweeps;
    std::vector<hydrology::RiverExchange> nextExchange;
    std::vector<double> blockFastest;
};

CrustTransportWorkspace& transportWorkspace() {
    static thread_local CrustTransportWorkspace ws;
    return ws;
}

template<class Work>
void forCells(const grid::IcoGrid& grid, core::Workers* workers, const Work& work) {
    if (workers && grid.cells >= 2048) {
        const int grain = grid.cells <= 8192 ? 256 : 512;
        workers->parallelFor(grid.cells, work, grain);
    } else {
        work(0, grid.cells);
    }
}

// Bit-identical 8-lane double neighbor gradient & min/max pass (NEON 4x128 / AVX2 2x256 / scalar fma).
inline void computeStencilGradients8(const CellStencil& meanS,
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
        const double* adj = stencils[size_t(nbrs[k])].v;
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
        const double* adj = stencils[size_t(nbrs[k])].v;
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
        const double* adj = stencils[size_t(nbrs[k])].v;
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

std::shared_ptr<const CrustTransportGeometry> makeGeometry(std::shared_ptr<const grid::IcoGrid> grid, core::Workers* workers) {
    auto geometry = std::make_shared<CrustTransportGeometry>();
    geometry->grid = std::move(grid);
    const auto& mesh = *geometry->grid;
    geometry->cells.resize(size_t(mesh.cells));
    geometry->invArea.resize(size_t(mesh.cells));
    geometry->leftMask.resize(size_t(mesh.cells));
    for (int i = 0; i < mesh.cells; ++i) geometry->invArea[size_t(i)] = 1.0 / mesh.area[size_t(i)];
    const double inverseSpacing = 1.0 / mesh.meanSpacing;
    const double project = geometry::PlanetRadius * inverseSpacing;
    std::vector<geometry::Vec3> centroids(size_t(mesh.cells));
    forCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            geometry::Vec3 boundary{};
            uint8_t mask = 0;
            for (int k = 0; k < mesh.degree[i]; ++k) {
                const auto& edge = mesh.edges[mesh.cellEdges[i][k]];
                const bool isLeft = (edge.left == i);
                if (isLeft) mask |= uint8_t(1u << k);
                boundary = boundary + edge.normal * (isLeft ? edge.length : -edge.length);
            }
            geometry->leftMask[size_t(i)] = mask;
            centroids[i] = boundary * (-geometry::PlanetRadius / (2.0 * mesh.area[i]));
        }
    });
    forCells(mesh, workers, [&](int begin, int end) {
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

// Barth-Jespersen / CICSAM column shipping with fused 8-lane SIMD neighbor stencil,
// split 96 B core + sparse 72 B melt edges, and exact double remainder conservation.
void shipColumn(const grid::IcoGrid& mesh, const CrustTransportGeometry& geometry, int cell,
                CrustTransportWorkspace& ws, const size_t* activeCoreHosts, size_t activeCoreCount,
                bool hasLid, bool hasAltered, bool hasMelt, bool hasCraton, bool hasFaultSlip) {
    const size_t idx = size_t(cell);
    const double sweptFraction = ws.outflow[idx];
    if (sweptFraction == 0.0) return; // gather reads directly from ws.stateCore/stateMelt

    const ColumnCore& col = ws.stateCore[idx];
    const CoreStocks& stock = col.stock;
    const uint8_t deg = mesh.degree[idx];
    const auto& nbrs = mesh.neighbors[idx];
    const auto& cEdges = mesh.cellEdges[idx];
    const auto& faces = geometry.cells[idx];

    int outCount = 0;
    int outFace[6], outEdge[6];
    double outArea[6], outFrac[6], outX[6], outY[6];
    for (int k = 0; k < deg; ++k) {
        const int eIdx = cEdges[k];
        const Sweep& sw = ws.sweeps[size_t(eIdx)];
        if (sw.donor != cell || sw.area <= 0.0) continue;
        const auto& face = faces[k];
        outFace[outCount] = k;
        outEdge[outCount] = eIdx;
        outArea[outCount] = sw.area;
        outFrac[outCount] = sw.fraction;
        outX[outCount] = face.centre.x - face.outwardPerM.x * sw.halfWidth;
        outY[outCount] = face.centre.y - face.outwardPerM.y * sw.halfWidth;
        ++outCount;
    }

    ColumnCore rem = col;
    rem.stock = {};
    ColumnCore outBuf[6]{};
    const double unsweptArea = mesh.area[idx] * (1.0 - sweptFraction);

    // Single SIMD neighbor pass for all 6 core hosts + damage + craton (1 cache line per neighbor).
    const CellStencil& meanS = ws.stencil[idx];
    alignas(64) double sxArr[8], syArr[8], loArr[8], hiArr[8];
    computeStencilGradients8(meanS, ws.stencil.data(), nbrs.data(), faces.data(), deg,
                             sxArr, syArr, loArr, hiArr);

    auto shipExtensive = [&](double st, double m, double sx, double sy, double low, double high,
                             bool isFelsic, auto setOut) -> double {
        double proposed[6];
        double total = 0.0;
        if (low == high) {
            for (int o = 0; o < outCount; ++o) {
                const double p = st * outFrac[o];
                proposed[o] = p;
                total += p;
            }
        } else {
            double lim = 1.0;
            const double hiDiff = high - m;
            const double loDiff = low - m;
            for (int k = 0; k < deg; ++k) {
                const double delta = sx * faces[k].centre.x + sy * faces[k].centre.y;
                if (delta * lim > hiDiff) {
                    lim = hiDiff / delta;
                    if (lim == 0.0) break;
                } else if (delta * lim < loDiff) {
                    lim = loDiff / delta;
                    if (lim == 0.0) break;
                }
            }
            const double gradNormSq = sx * sx + sy * sy;
            for (int o = 0; o < outCount; ++o) {
                const double change = lim * (sx * outX[o] + sy * outY[o]);
                const double bounded = std::clamp(change, loDiff, hiDiff);
                double faceDens = std::max(0.0, m + bounded);
                // Restrict compressive CICSAM foot-sharpening strictly to the outer abyssal toe
                // (m < 1.5 km meeting < 200 m pure oceanic seafloor) so graded continental shelves
                // (1.5-35 km) preserve their monotonic Barth-Jespersen slope without anti-diffusion
                // into 1-cell vertical cliffs, while preventing trace < 200 m numerical films from
                // smearing across abyssal plains (Barth & Jespersen 1989; Ubbink & Issa 1999).
                if (isFelsic && gradNormSq > 0.0 && low < 200.0 && m < 1'500.0 && high > 1'500.0) {
                    const double recv = ws.stencil[size_t(nbrs[outFace[o]])].v[Felsic];
                    const double upw = std::clamp(2.0 * m - recv, low, high);
                    const double span = recv - upw;
                    if (std::abs(span) > 1.0e-6) {
                        const double phiC = (m - upw) / span;
                        if (phiC > 0.0 && phiC < 1.0) {
                            const double cfl = std::clamp(sweptFraction, 1.0e-4, 1.0);
                            const double phiHC = std::min(1.0, phiC / cfl);
                            const double phiUQ = std::min(phiHC, (8.0 * cfl * phiC + (1.0 - cfl) * (6.0 * phiC + 3.0)) * 0.125);
                            const double phiF = std::clamp(phiUQ, phiC, 1.0);
                            const double uqDens = upw + phiF * span;
                            const double fLo = std::min(m, recv);
                            const double fHi = std::max(m, recv);
                            const double toeWeight = std::clamp((1'500.0 - m) / 1'300.0, 0.0, 1.0);
                            faceDens = flerp(faceDens, std::clamp(uqDens, fLo, fHi), toeWeight);
                        }
                    }
                }
                const double p = std::max(0.0, faceDens * outArea[o]);
                proposed[o] = p;
                total += p;
            }
        }
        const double uniform = st * sweptFraction;
        const double maxShip = std::max(uniform, st - low * unsweptArea);
        const double minShip = std::min(uniform, st - high * unsweptArea);
        double corr = 1.0;
        if (total > maxShip) corr = (maxShip - uniform) / (total - uniform);
        else if (total < minShip) corr = (uniform - minShip) / (uniform - total);
        double remStock = st;
        for (int o = 0; o < outCount; ++o) {
            const double amount = corr == 1.0 ? proposed[o] : flerp(st * outFrac[o], proposed[o], corr);
            const double paid = std::min(amount, remStock);
            setOut(o, paid);
            remStock -= paid;
        }
        return remStock;
    };

    for (size_t hi = 0; hi < activeCoreCount; ++hi) {
        const size_t h = activeCoreHosts[hi];
        const double st = stock[h];
        if (st <= 0.0) continue;
        rem.stock[h] = shipExtensive(st, meanS.v[h], sxArr[h], syArr[h], loArr[h], hiArr[h], h == Felsic,
                                     [&](int o, double paid) { outBuf[o].stock[h] = paid; });
    }

    // Exact remainder-conserving transport of secondary tracers using precomputed SIMD gradients.
    const double donorSupport = hasLid ? stock[Lid] : (stock[Felsic] + stock[Basalt]);
    const double remSupport = hasLid ? rem.stock[Lid] : (rem.stock[Felsic] + rem.stock[Basalt]);
    const auto shipIntensiveGrad = [&](double m, double sx, double sy, double low, double high,
                                       double totalMoment, double& remMoment, auto setEdgeMoment) {
        if (!(donorSupport > 0.0) || !(totalMoment > 0.0)) return;
        if (low == high) {
            for (int o = 0; o < outCount; ++o) {
                const double pSup = hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]);
                const double paid = std::clamp(pSup * m, 0.0, std::min(remMoment, pSup));
                setEdgeMoment(o, paid);
                remMoment -= paid;
            }
            return;
        }
        double lim = 1.0;
        const double hiDiff = high - m, loDiff = low - m;
        for (int k = 0; k < deg; ++k) {
            const double delta = sx * faces[k].centre.x + sy * faces[k].centre.y;
            if (delta * lim > hiDiff) {
                lim = hiDiff / delta;
                if (lim == 0.0) break;
            } else if (delta * lim < loDiff) {
                lim = loDiff / delta;
                if (lim == 0.0) break;
            }
        }
        double proposed[6];
        double uniformSum = 0.0, propSum = 0.0;
        for (int o = 0; o < outCount; ++o) {
            const double pSup = hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]);
            const double fVal = std::clamp(m + std::clamp(lim * (sx * outX[o] + sy * outY[o]), loDiff, hiDiff), 0.0, 1.0);
            proposed[o] = pSup * fVal;
            propSum += proposed[o];
            uniformSum += pSup * m;
        }
        const double maxShip = std::max(uniformSum, totalMoment - low * remSupport);
        const double minShip = std::min(uniformSum, totalMoment - high * remSupport);
        double corr = 1.0;
        if (propSum > maxShip && propSum > uniformSum) corr = (maxShip - uniformSum) / (propSum - uniformSum);
        else if (propSum < minShip && uniformSum > propSum) corr = (uniformSum - minShip) / (uniformSum - propSum);
        for (int o = 0; o < outCount; ++o) {
            const double pSup = hasLid ? outBuf[o].stock[Lid] : (outBuf[o].stock[Felsic] + outBuf[o].stock[Basalt]);
            const double amount = corr == 1.0 ? proposed[o] : flerp(pSup * m, proposed[o], corr);
            const double paid = std::clamp(amount, 0.0, std::min(remMoment, pSup));
            setEdgeMoment(o, paid);
            remMoment -= paid;
        }
    };

    if (col.tracers.damageMoment > 0.0) {
        shipIntensiveGrad(meanS.v[6], sxArr[6], syArr[6], loArr[6], hiArr[6],
                          col.tracers.damageMoment, rem.tracers.damageMoment,
                          [&](int o, double v) { outBuf[o].tracers.damageMoment = v; });
    }
    if (hasCraton && col.tracers.cratonMoment > 0.0) {
        shipIntensiveGrad(meanS.v[7], sxArr[7], syArr[7], loArr[7], hiArr[7],
                          col.tracers.cratonMoment, rem.tracers.cratonMoment,
                          [&](int o, double v) { outBuf[o].tracers.cratonMoment = v; });
    }
    if (hasFaultSlip && col.tracers.faultSlipMoment > 0.0) {
        const double mf = ws.faultVal[idx];
        double loF = mf, hiF = mf, sxF = 0.0, syF = 0.0;
        for (int k = 0; k < deg; ++k) {
            const double a = ws.faultVal[size_t(nbrs[k])];
            const double d = a - mf;
            sxF = std::fma(d, faces[k].weight.x, sxF);
            syF = std::fma(d, faces[k].weight.y, syF);
            loF = std::min(loF, a);
            hiF = std::max(hiF, a);
        }
        shipIntensiveGrad(mf, sxF, syF, loF, hiF,
                          col.tracers.faultSlipMoment, rem.tracers.faultSlipMoment,
                          [&](int o, double v) { outBuf[o].tracers.faultSlipMoment = v; });
    }

    const double donorBasalt = stock[Basalt];
    if (donorBasalt > 0.0) {
        const double invBasalt = 1.0 / donorBasalt;
        for (int o = 0; o < outCount; ++o) {
            const double partBasalt = outBuf[o].stock[Basalt];
            if (partBasalt <= 0.0) continue;
            const double frac = std::min(1.0, partBasalt * invBasalt);
            auto& stTr = outBuf[o].tracers;
            const double agePart = std::min(rem.tracers.ageMoment, col.tracers.ageMoment * frac);
            stTr.ageMoment = agePart;
            rem.tracers.ageMoment -= agePart;
            if (hasAltered) {
                const double shPart = std::min(rem.tracers.shallowWater, col.tracers.shallowWater * frac);
                const double buPart = std::min(rem.tracers.buriedWater, col.tracers.buriedWater * frac);
                stTr.shallowWater = shPart;
                stTr.buriedWater = buPart;
                rem.tracers.shallowWater -= shPart;
                rem.tracers.buriedWater -= buPart;
            }
        }
    }

    ws.remCore[idx] = rem;
    for (int o = 0; o < outCount; ++o) ws.shippedCore[size_t(outEdge[o])] = outBuf[o];

    if (hasMelt) {
        if (!ws.cellHasMelt[idx]) {
            for (int o = 0; o < outCount; ++o) ws.edgeHasMelt[size_t(outEdge[o])] = 0;
        } else {
            const ColumnMelt& meltCol = ws.stateMelt[idx];
            ColumnMelt remM = meltCol;
            remM.volume = {};
            ColumnMelt outMelt[6]{};
            const auto& md = ws.meltDens[idx];
            double mSx[3]{}, mSy[3]{}, mLo[3]{md[0], md[1], md[2]}, mHi[3]{md[0], md[1], md[2]};
            for (int k = 0; k < deg; ++k) {
                const auto& adjM = ws.meltDens[size_t(nbrs[k])];
                const double wx = faces[k].weight.x, wy = faces[k].weight.y;
                for (size_t m = 0; m < 3; ++m) {
                    const double a = adjM[m];
                    const double d = a - md[m];
                    mSx[m] = std::fma(d, wx, mSx[m]);
                    mSy[m] = std::fma(d, wy, mSy[m]);
                    mLo[m] = std::min(mLo[m], a);
                    mHi[m] = std::max(mHi[m], a);
                }
            }
            for (size_t m = 0; m < 3; ++m) {
                const double donorMelt = meltCol.volume[m];
                if (donorMelt <= 0.0) continue;
                remM.volume[m] = shipExtensive(donorMelt, md[m], mSx[m], mSy[m], mLo[m], mHi[m], false,
                                               [&](int o, double paid) { outMelt[o].volume[m] = paid; });
                const double invMelt = 1.0 / donorMelt;
                int lastOut = -1;
                for (int o = 0; o < outCount; ++o) {
                    const double pm = outMelt[o].volume[m];
                    if (pm <= 0.0) continue;
                    lastOut = o;
                    const double frac = std::min(1.0, pm * invMelt);
                    const double ePart = std::min(remM.enthalpy[m], meltCol.enthalpy[m] * frac);
                    const double wPart = std::min(remM.water[m], meltCol.water[m] * frac);
                    const double cPart = std::min(remM.carbonMol[m], meltCol.carbonMol[m] * frac);
                    outMelt[o].enthalpy[m] = ePart;
                    outMelt[o].water[m] = wPart;
                    outMelt[o].carbonMol[m] = cPart;
                    remM.enthalpy[m] -= ePart;
                    remM.water[m] -= wPart;
                    remM.carbonMol[m] -= cPart;
                }
                // Flush any 1-ULP enthalpy/water/carbon remainder when 100% of melt volume evacuated.
                if (remM.volume[m] == 0.0 && lastOut >= 0) {
                    outMelt[lastOut].enthalpy[m] += remM.enthalpy[m];
                    outMelt[lastOut].water[m] += remM.water[m];
                    outMelt[lastOut].carbonMol[m] += remM.carbonMol[m];
                    remM.enthalpy[m] = 0.0;
                    remM.water[m] = 0.0;
                    remM.carbonMol[m] = 0.0;
                }
            }
            ws.remMelt[idx] = remM;
            for (int o = 0; o < outCount; ++o) {
                const size_t eIdx = size_t(outEdge[o]);
                const bool shipped = outMelt[o].volume[0] > 0.0 || outMelt[o].volume[1] > 0.0 || outMelt[o].volume[2] > 0.0;
                ws.edgeHasMelt[eIdx] = shipped ? 1 : 0;
                if (shipped) ws.shippedMelt[eIdx] = outMelt[o];
            }
        }
    }
}

} // namespace

void moveSphereCrust(planet::Planet& planet, std::span<const double> flux, double dtYears, core::Workers* workers,
                     bool writeDivergence) {
    const grid::IcoGrid& mesh = *planet.grid;
    const size_t count = size_t(mesh.cells);
    const size_t edgeCount = flux.size();
    const bool hasLid = !planet.lid.solidLid.empty();
    const bool hasExchange = std::ranges::any_of(planet.hydrology.landformExchange, [](const hydrology::RiverExchange& exchange) {
        return exchange.removedM3 != std::array<double, 4>{} || exchange.depositedM3 != std::array<double, 2>{};
    });

    if (!planet.crustTransport || planet.crustTransport->grid != planet.grid)
        planet.crustTransport = makeGeometry(planet.grid, workers);
    const auto& geometry = *planet.crustTransport;

    auto& ws = transportWorkspace();
    ws.outflow.resize(count);
    constexpr int OutflowBlock = 512;
    const int blocks = (mesh.cells + OutflowBlock - 1) / OutflowBlock;
    ws.blockFastest.assign(size_t(blocks), 0.0);
    const auto computeOutflow = [&](int bBegin, int bEnd) {
        const uint8_t* __restrict leftMaskPtr = geometry.leftMask.data();
        const double* __restrict invAPtr = geometry.invArea.data();
        const double* __restrict fluxPtr = flux.data();
        for (int b = bBegin; b < bEnd; ++b) {
            const int first = b * OutflowBlock;
            const int last = std::min(first + OutflowBlock, mesh.cells);
            double localFast = 0.0;
            for (int i = first; i < last; ++i) {
                double net = 0.0, out = 0.0;
                const uint8_t deg = mesh.degree[size_t(i)];
                const auto& cEdges = mesh.cellEdges[size_t(i)];
                const uint8_t lMask = leftMaskPtr[i];
                for (int k = 0; k < deg; ++k) {
                    const double f = fluxPtr[cEdges[k]];
                    const double outward = (lMask & (1u << k)) ? f : -f;
                    net += outward;
                    if (outward > 0.0) out += outward;
                }
                const double invA = invAPtr[i];
                const double outFrac = out * invA;
                ws.outflow[size_t(i)] = outFrac;
                if (writeDivergence) planet.lid.divergence[size_t(i)] = float(net * invA);
                if (outFrac > localFast) localFast = outFrac;
            }
            ws.blockFastest[size_t(b)] = localFast;
        }
    };
    if (workers && mesh.cells >= 2048 && blocks > 1) workers->parallelFor(blocks, computeOutflow);
    else computeOutflow(0, blocks);
    const double fastest = ws.blockFastest.empty() ? 0.0
        : *std::max_element(ws.blockFastest.begin(), ws.blockFastest.end());

    if (fastest == 0.0 || dtYears == 0.0) {
        const bool hasFault = planet.tectonics.faultPlasticSlipM.size() == count;
        for (size_t i = 0; i < count; ++i) {
            planet.crust.crustAge[i] = planet.crust.basalt[i] > 0.0 ? float(planet.crust.crustAge[i] + dtYears) : 0.0f;
            const bool hasSupport = hasLid ? planet.lid.solidLid[i] > 0.0f : planet.crust.felsic[i] + planet.crust.basalt[i] > 0.0;
            if (!hasSupport) {
                planet.tectonics.damage[i] = 0.0f;
                if (hasFault) planet.tectonics.faultPlasticSlipM[i] = 0.0f;
            }
        }
        if (hasExchange) forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const std::array<double, 4> local{planet.crust.felsic[size_t(i)], planet.crust.basalt[size_t(i)],
                                                  planet.crust.sediment.empty() ? 0.0 : planet.crust.sediment[size_t(i)],
                                                  planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[size_t(i)]};
                hydrology::RiverExchange attached{};
                const auto& from = planet.hydrology.landformExchange[size_t(i)];
                for (size_t layer = 0; layer < 4; ++layer) {
                    if (local[layer] <= 0.0) continue;
                    attached.removedM3[layer] += from.removedM3[layer];
                    if (layer >= 2) attached.depositedM3[layer - 2] += from.depositedM3[layer - 2];
                }
                planet.hydrology.landformExchange[size_t(i)] = attached;
            }
        });
        return;
    }

    const bool hasAltered = !planet.crust.alteredCrust.empty();
    const bool hasMelt = !planet.crust.magmaticCrust.empty();
    const bool hasCraton = !planet.crust.cratonKeel.empty();
    const bool hasFaultSlip = planet.tectonics.faultPlasticSlipM.size() == count;

    std::array<size_t, CoreHostCount> activeCoreHosts{};
    size_t activeCoreCount = 0;
    activeCoreHosts[activeCoreCount++] = Felsic;
    activeCoreHosts[activeCoreCount++] = Basalt;
    activeCoreHosts[activeCoreCount++] = FelsicSediment;
    activeCoreHosts[activeCoreCount++] = BasaltSediment;
    if (hasAltered) activeCoreHosts[activeCoreCount++] = Residue;
    if (hasLid) activeCoreHosts[activeCoreCount++] = Lid;

    constexpr double MaxOutflow = 0.7;
    constexpr int MaxTransportSubsteps = 64;
    const double neededSteps = std::isfinite(fastest) ? std::ceil(dtYears * fastest / MaxOutflow) : double(MaxTransportSubsteps);
    const int steps = int(std::clamp(neededSteps, 1.0, double(MaxTransportSubsteps)));
    const bool limitOutflow = !std::isfinite(fastest) || (dtYears * fastest > double(steps) * MaxOutflow);
    profile::StepProfile* prof = profile::activeProfile();
    if (prof) prof->crustSubsteps.fetch_add(uint64_t(steps), std::memory_order_relaxed);
    const double step = dtYears / steps;
    {
    profile::ScopedTimer packTimer(prof ? &prof->ctPackUs : nullptr);

    ws.stateCore.resize(count);
    ws.stencil.resize(count);
    if (hasFaultSlip) ws.faultVal.resize(count);
    if (hasMelt) {
        ws.stateMelt.resize(count);
        ws.cellHasMelt.resize(count);
        ws.meltDens.resize(count);
        ws.remMelt.resize(count);
        ws.shippedMelt.resize(edgeCount);
        ws.edgeHasMelt.resize(edgeCount);
    }
    if (steps > 1) {
        ws.nextStateCore.resize(count);
        ws.nextStencil.resize(count);
        if (hasFaultSlip) ws.nextFaultVal.resize(count);
        if (hasMelt) {
            ws.nextStateMelt.resize(count);
            ws.nextCellHasMelt.resize(count);
            ws.nextMeltDens.resize(count);
        }
    }
    ws.remCore.resize(count);
    ws.shippedCore.resize(edgeCount);

    // Parallel pack into 96 B ColumnCore + 64 B double CellStencil + sparse melt arrays.
    forCells(mesh, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const size_t idx = size_t(i);
            const double invA = geometry.invArea[idx];
            ColumnCore col{};
            CellStencil st{};
            const double felsic = planet.crust.felsic[idx];
            const double basalt = planet.crust.basalt[idx];
            const double sed = planet.crust.sediment[idx];
            const double bSed = planet.crust.basaltSediment[idx];
            col.stock[Felsic] = felsic;
            st.v[Felsic] = felsic * invA;
            col.stock[Basalt] = basalt;
            st.v[Basalt] = basalt * invA;
            col.stock[FelsicSediment] = sed;
            st.v[FelsicSediment] = sed * invA;
            col.stock[BasaltSediment] = bSed;
            st.v[BasaltSediment] = bSed * invA;
            if (hasAltered) {
                const auto& alt = planet.crust.alteredCrust[idx];
                col.stock[Residue] = alt.residue;
                st.v[Residue] = alt.residue * invA;
                col.tracers.shallowWater = alt.shallowWater;
                col.tracers.buriedWater = alt.buriedWater;
            }
            const double lidVol = hasLid ? mesh.area[idx] * planet.lid.solidLid[idx] : 0.0;
            if (hasLid) {
                col.stock[Lid] = lidVol;
                st.v[Lid] = lidVol * invA;
            }
            col.tracers.ageMoment = basalt * (planet.crust.crustAge[idx] + dtYears);
            const double support = hasLid ? lidVol : (felsic + basalt);
            const double dmg = std::clamp(double(planet.tectonics.damage[idx]), 0.0, 1.0);
            col.tracers.damageMoment = support * dmg;
            st.v[6] = support > 0.0 ? dmg : 0.0;
            if (hasCraton) {
                const double crat = std::clamp(double(planet.crust.cratonKeel[idx]), 0.0, 1.0);
                col.tracers.cratonMoment = support * crat;
                st.v[7] = support > 0.0 ? crat : 0.0;
            }
            if (hasFaultSlip) {
                const double slipNorm = std::clamp(
                    double(planet.tectonics.faultPlasticSlipM[idx]) / SlabFaultWeakeningSlipM, 0.0, 1.0);
                col.tracers.faultSlipMoment = support * slipNorm;
                ws.faultVal[idx] = support > 0.0 ? slipNorm : 0.0;
            }
            if (hasMelt) {
                const auto& magma = planet.crust.magmaticCrust[idx];
                const double v0 = magma.intrusion.volume, v1 = magma.lava.volume, v2 = magma.felsic.volume;
                const bool present = v0 > 0.0 || v1 > 0.0 || v2 > 0.0
                    || magma.intrusion.enthalpy != 0.0 || magma.lava.enthalpy != 0.0 || magma.felsic.enthalpy != 0.0
                    || magma.intrusion.water > 0.0 || magma.lava.water > 0.0 || magma.felsic.water > 0.0
                    || magma.intrusion.carbonMol > 0.0 || magma.lava.carbonMol > 0.0 || magma.felsic.carbonMol > 0.0;
                ws.cellHasMelt[idx] = present ? 1 : 0;
                if (present) {
                    ws.stateMelt[idx] = {
                        {v0, v1, v2},
                        {magma.intrusion.enthalpy, magma.lava.enthalpy, magma.felsic.enthalpy},
                        {magma.intrusion.water, magma.lava.water, magma.felsic.water},
                        {magma.intrusion.carbonMol, magma.lava.carbonMol, magma.felsic.carbonMol}
                    };
                    ws.meltDens[idx] = {v0 * invA, v1 * invA, v2 * invA};
                } else {
                    ws.meltDens[idx] = {0.0, 0.0, 0.0};
                }
            }
            ws.stateCore[idx] = col;
            ws.stencil[idx] = st;
            ws.outflow[idx] *= step;
        }
    });

    ws.sweeps.resize(edgeCount);
    const auto buildSweeps = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const auto& edge = mesh.edges[size_t(e)];
            const double f = flux[size_t(e)];
            const int32_t donor = f >= 0.0 ? edge.left : edge.right;
            const double rawOut = ws.outflow[size_t(donor)];
            // Enforce strict invariant: sw.area > 0 ==> ws.outflow[donor] > 0 so gather never reads
            // stale thread_local edge buffers when out * invArea underflows to 0.0. When the inner
            // substep budget cap is active on extreme transient fluxes, proportionally limit donor
            // sweeps to MaxOutflow so Barth-Jespersen monotonicity and exact <1e-12 mass conservation
            // hold simultaneously without unbounded substep loops.
            const double limitScale = (limitOutflow && rawOut > MaxOutflow) ? (MaxOutflow / rawOut) : 1.0;
            const double area = (rawOut > 0.0 && std::isfinite(f)) ? std::abs(f) * step * limitScale : 0.0;
            ws.sweeps[size_t(e)] = {donor, area, area * geometry.invArea[size_t(donor)], area / (2.0 * edge.length)};
        }
    };
    if (workers && edgeCount >= 4096) workers->parallelFor(int(edgeCount), buildSweeps, 2048);
    else buildSweeps(0, int(edgeCount));
    if (limitOutflow) {
        forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                if (ws.outflow[size_t(i)] > MaxOutflow) ws.outflow[size_t(i)] = MaxOutflow;
            }
        });
    }
    }

    if (hasExchange) ws.nextExchange.resize(count);

    const auto gather = [&]<bool WithExchange, bool FinalStep>(
            std::bool_constant<WithExchange>, std::bool_constant<FinalStep>) {
        forCells(mesh, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const size_t idx = size_t(i);
                const double invA = geometry.invArea[idx];
                const bool stationary = ws.outflow[idx] == 0.0;
                ColumnCore acc = stationary ? ws.stateCore[idx] : ws.remCore[idx];
                ColumnMelt accMelt{};
                bool anyMelt = false;
                if (hasMelt && ws.cellHasMelt[idx]) {
                    accMelt = stationary ? ws.stateMelt[idx] : ws.remMelt[idx];
                    anyMelt = true;
                }
                hydrology::RiverExchange ex{};
                if constexpr (WithExchange) {
                    const ColumnCore& dState = ws.stateCore[idx];
                    const auto& fromEx = planet.hydrology.landformExchange[idx];
                    constexpr std::array<size_t, 4> exHosts{Felsic, Basalt, FelsicSediment, BasaltSediment};
                    for (size_t layer = 0; layer < 4; ++layer) {
                        const size_t h = exHosts[layer];
                        const double p = acc.stock[h];
                        if (p <= 0.0) continue;
                        const double frac = p / dState.stock[h];
                        ex.removedM3[layer] += fromEx.removedM3[layer] * frac;
                        if (layer >= 2) ex.depositedM3[layer - 2] += fromEx.depositedM3[layer - 2] * frac;
                    }
                }

                const uint8_t deg = mesh.degree[idx];
                const auto& cEdges = mesh.cellEdges[idx];
                for (int k = 0; k < deg; ++k) {
                    const size_t e = size_t(cEdges[k]);
                    const Sweep& sw = ws.sweeps[e];
                    if (sw.area > 0.0 && sw.donor != i) {
                        const ColumnCore& se = ws.shippedCore[e];
                        for (size_t hi = 0; hi < activeCoreCount; ++hi) {
                            const size_t h = activeCoreHosts[hi];
                            acc.stock[h] += se.stock[h];
                        }
                        acc.tracers.ageMoment += se.tracers.ageMoment;
                        acc.tracers.damageMoment += se.tracers.damageMoment;
                        if (hasFaultSlip) acc.tracers.faultSlipMoment += se.tracers.faultSlipMoment;
                        if (hasCraton) acc.tracers.cratonMoment += se.tracers.cratonMoment;
                        if (hasAltered) {
                            acc.tracers.shallowWater += se.tracers.shallowWater;
                            acc.tracers.buriedWater += se.tracers.buriedWater;
                        }
                        if (hasMelt && ws.edgeHasMelt[e]) {
                            const ColumnMelt& sm = ws.shippedMelt[e];
                            for (size_t m = 0; m < 3; ++m) {
                                accMelt.volume[m] += sm.volume[m];
                                accMelt.enthalpy[m] += sm.enthalpy[m];
                                accMelt.water[m] += sm.water[m];
                                accMelt.carbonMol[m] += sm.carbonMol[m];
                            }
                            anyMelt = true;
                        }
                        if constexpr (WithExchange) {
                            const size_t donor = size_t(sw.donor);
                            const ColumnCore& dState = ws.stateCore[donor];
                            const auto& fromEx = planet.hydrology.landformExchange[donor];
                            constexpr std::array<size_t, 4> exHosts{Felsic, Basalt, FelsicSediment, BasaltSediment};
                            for (size_t layer = 0; layer < 4; ++layer) {
                                const size_t h = exHosts[layer];
                                const double p = se.stock[h];
                                if (p <= 0.0) continue;
                                const double frac = p / dState.stock[h];
                                ex.removedM3[layer] += fromEx.removedM3[layer] * frac;
                                if (layer >= 2) ex.depositedM3[layer - 2] += fromEx.depositedM3[layer - 2] * frac;
                            }
                        }
                    }
                }

                if constexpr (FinalStep) {
                    const double felsic = acc.stock[Felsic];
                    const double basalt = acc.stock[Basalt];
                    planet.crust.felsic[idx] = felsic;
                    planet.crust.basalt[idx] = basalt;
                    planet.crust.sediment[idx] = acc.stock[FelsicSediment];
                    planet.crust.basaltSediment[idx] = acc.stock[BasaltSediment];
                    if (hasLid) planet.lid.solidLid[idx] = float(acc.stock[Lid] * invA);
                    if (hasAltered) planet.crust.alteredCrust[idx] = {acc.tracers.shallowWater, acc.tracers.buriedWater, acc.stock[Residue]};
                    planet.crust.crustAge[idx] = basalt > 0.0 ? float(acc.tracers.ageMoment / basalt) : 0.0f;
                    const double support = hasLid ? acc.stock[Lid] : (felsic + basalt);
                    planet.tectonics.damage[idx] = support > 0.0
                        ? float(std::clamp(acc.tracers.damageMoment / support, 0.0, 1.0)) : 0.0f;
                    if (hasFaultSlip) {
                        planet.tectonics.faultPlasticSlipM[idx] = support > 0.0
                            ? float(std::clamp(acc.tracers.faultSlipMoment / support, 0.0, 1.0) * SlabFaultWeakeningSlipM)
                            : 0.0f;
                    }
                    if (hasCraton) {
                        planet.crust.cratonKeel[idx] = support > 0.0
                            ? float(std::clamp(acc.tracers.cratonMoment / support, 0.0, 1.0)) : 0.0f;
                    }
                    if (hasMelt) {
                        auto& magma = planet.crust.magmaticCrust[idx];
                        if (anyMelt) {
                            magma.intrusion = {accMelt.volume[0], accMelt.enthalpy[0], accMelt.water[0], accMelt.carbonMol[0]};
                            magma.lava = {accMelt.volume[1], accMelt.enthalpy[1], accMelt.water[1], accMelt.carbonMol[1]};
                            magma.felsic = {accMelt.volume[2], accMelt.enthalpy[2], accMelt.water[2], accMelt.carbonMol[2]};
                        } else {
                            magma = {};
                        }
                    }
                } else {
                    CellStencil nextSt{};
                    for (size_t hi = 0; hi < activeCoreCount; ++hi) {
                        const size_t h = activeCoreHosts[hi];
                        nextSt.v[h] = acc.stock[h] * invA;
                    }
                    const double nextSup = hasLid ? acc.stock[Lid] : (acc.stock[Felsic] + acc.stock[Basalt]);
                    nextSt.v[6] = nextSup > 0.0 ? std::clamp(acc.tracers.damageMoment / nextSup, 0.0, 1.0) : 0.0;
                    nextSt.v[7] = (hasCraton && nextSup > 0.0)
                        ? std::clamp(acc.tracers.cratonMoment / nextSup, 0.0, 1.0) : 0.0;
                    ws.nextStateCore[idx] = acc;
                    ws.nextStencil[idx] = nextSt;
                    if (hasFaultSlip) {
                        ws.nextFaultVal[idx] = nextSup > 0.0
                            ? std::clamp(acc.tracers.faultSlipMoment / nextSup, 0.0, 1.0) : 0.0;
                    }
                    if (hasMelt) {
                        const bool meltAlive = anyMelt && (
                            accMelt.volume[0] > 0.0 || accMelt.volume[1] > 0.0 || accMelt.volume[2] > 0.0 ||
                            accMelt.enthalpy[0] != 0.0 || accMelt.enthalpy[1] != 0.0 || accMelt.enthalpy[2] != 0.0 ||
                            accMelt.water[0] > 0.0 || accMelt.water[1] > 0.0 || accMelt.water[2] > 0.0 ||
                            accMelt.carbonMol[0] > 0.0 || accMelt.carbonMol[1] > 0.0 || accMelt.carbonMol[2] > 0.0);
                        ws.nextCellHasMelt[idx] = meltAlive ? 1 : 0;
                        if (meltAlive) {
                            ws.nextStateMelt[idx] = accMelt;
                            ws.nextMeltDens[idx] = {accMelt.volume[0] * invA, accMelt.volume[1] * invA,
                                                    accMelt.volume[2] * invA};
                        } else {
                            ws.nextMeltDens[idx] = {0.0, 0.0, 0.0};
                        }
                    }
                }
                if constexpr (WithExchange) ws.nextExchange[idx] = ex;
            }
        });
        if constexpr (WithExchange) planet.hydrology.landformExchange.swap(ws.nextExchange);
    };

    for (int s = 0; s < steps; ++s) {
        {
            profile::ScopedTimer shipTimer(prof ? &prof->ctShipUs : nullptr);
            forCells(mesh, workers, [&](int begin, int end) {
                for (int i = begin; i < end; ++i)
                    shipColumn(mesh, geometry, i, ws, activeCoreHosts.data(), activeCoreCount,
                               hasLid, hasAltered, hasMelt, hasCraton, hasFaultSlip);
            });
        }
        const bool isFinal = (s + 1 == steps);
        {
            profile::ScopedTimer gatherTimer(prof ? &prof->ctGatherUs : nullptr);
            if (isFinal) {
                if (hasExchange) gather(std::true_type{}, std::true_type{});
                else gather(std::false_type{}, std::true_type{});
            } else {
                if (hasExchange) gather(std::true_type{}, std::false_type{});
                else gather(std::false_type{}, std::false_type{});
                ws.stateCore.swap(ws.nextStateCore);
                ws.stencil.swap(ws.nextStencil);
                if (hasFaultSlip) ws.faultVal.swap(ws.nextFaultVal);
                if (hasMelt) {
                    ws.stateMelt.swap(ws.nextStateMelt);
                    ws.cellHasMelt.swap(ws.nextCellHasMelt);
                    ws.meltDens.swap(ws.nextMeltDens);
                }
            }
        }
    }
}

} // namespace derivean::sim
