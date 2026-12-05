// Exact spherical Voronoi polygon clipping for Jones (1999) conservative area-overlap remapping.
#include "grid/fn/GridRemapInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "grid/fn/IcoGrid.hpp"

#include <algorithm>
#include <array>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::grid::detail {
namespace {

struct SphericalPoly {
    std::array<geometry::Vec3, 16> v{};
    int count{};
};

SphericalPoly voronoiPolygon(const IcoGrid& grid, int32_t cell) {
    SphericalPoly poly{};
    const uint8_t deg = grid.degree[std::size_t(cell)];
    const geometry::Vec3 c = grid.centre[std::size_t(cell)];
    poly.count = int(deg);
    for (uint8_t k = 0; k < deg; ++k) {
        const auto& edge = grid.edges[std::size_t(grid.cellEdges[std::size_t(cell)][k])];
        const int32_t nb = grid.neighbors[std::size_t(cell)][k];
        const geometry::Vec3 ccw = cross(c, grid.centre[std::size_t(nb)]);
        const geometry::Vec3 pa = grid.triangles[std::size_t(edge.triA)].circumcentre;
        const geometry::Vec3 pb = grid.triangles[std::size_t(edge.triB)].circumcentre;
        poly.v[std::size_t(k)] = dot(ccw, pa) <= dot(ccw, pb) ? pa : pb;
    }
    if (poly.count >= 3 && dot(cross(poly.v[0], poly.v[1]), c) < 0.0)
        std::reverse(poly.v.begin(), poly.v.begin() + poly.count);
    return poly;
}

double sphericalPolyAreaM2(const SphericalPoly& poly) {
    if (poly.count < 3) return 0.0;
    double steradians = 0.0;
    for (int i = 1; i + 1 < poly.count; ++i)
        steradians += geometry::sphericalExcess(poly.v[0], poly.v[std::size_t(i)], poly.v[std::size_t(i + 1)]);
    return steradians * (geometry::PlanetRadius * geometry::PlanetRadius);
}

// Sutherland-Hodgman spherical great-circle clipping (Jones 1999, docs/credits/astronomy-geometry.md).
double sphericalOverlapAreaM2(const SphericalPoly& subject, const SphericalPoly& clip) {
    SphericalPoly cur = subject;
    SphericalPoly next{};
    for (int e = 0; e < clip.count && cur.count >= 3; ++e) {
        const geometry::Vec3 a = clip.v[std::size_t(e)];
        const geometry::Vec3 b = clip.v[std::size_t((e + 1) % clip.count)];
        const geometry::Vec3 nRaw = cross(a, b);
        const double nLen = length(nRaw);
        if (!(nLen > 1.0e-15)) continue;
        const geometry::Vec3 n = nRaw * (1.0 / nLen);

        next.count = 0;
        geometry::Vec3 prev = cur.v[std::size_t(cur.count - 1)];
        double dPrev = dot(n, prev);
        for (int i = 0; i < cur.count; ++i) {
            const geometry::Vec3 pt = cur.v[std::size_t(i)];
            const double dCur = dot(n, pt);
            const bool prevIn = dPrev >= -1.0e-15;
            const bool curIn = dCur >= -1.0e-15;
            if (prevIn != curIn) {
                const geometry::Vec3 mix = prev * std::abs(dCur) + pt * std::abs(dPrev);
                const double mLen = length(mix);
                if (mLen > 1.0e-15 && next.count < int(next.v.size()))
                    next.v[std::size_t(next.count++)] = mix * (1.0 / mLen);
            }
            if (curIn && next.count < int(next.v.size()))
                next.v[std::size_t(next.count++)] = pt;
            prev = pt;
            dPrev = dCur;
        }
        cur = next;
    }
    return sphericalPolyAreaM2(cur);
}

bool sameGridGeometry(const IcoGrid& a, const IcoGrid& b) noexcept {
    if (&a == &b) return true;
    if (a.level != b.level || a.cells != b.cells
        || a.centre.size() != b.centre.size()
        || a.triangles.size() != b.triangles.size()) return false;
    for (std::size_t i = 0; i < a.centre.size(); ++i) {
        if (a.centre[i].x != b.centre[i].x || a.centre[i].y != b.centre[i].y || a.centre[i].z != b.centre[i].z)
            return false;
    }
    for (std::size_t i = 0; i < a.triangles.size(); ++i) {
        const auto& ta = a.triangles[i].circumcentre;
        const auto& tb = b.triangles[i].circumcentre;
        if (ta.x != tb.x || ta.y != tb.y || ta.z != tb.z) return false;
    }
    return true;
}

} // namespace

void buildOverlapPair(const IcoGrid& src, const IcoGrid& dst,
                      RemapOverlapCsr& srcToDst, RemapOverlapCsr& dstToSrc) {
    srcToDst.srcCells = src.cells;
    srcToDst.dstCells = dst.cells;
    srcToDst.srcAreaM2 = src.area;
    srcToDst.dstAreaM2 = dst.area;

    dstToSrc.srcCells = dst.cells;
    dstToSrc.dstCells = src.cells;
    dstToSrc.srcAreaM2 = dst.area;
    dstToSrc.dstAreaM2 = src.area;

    if (sameGridGeometry(src, dst)) {
        const auto buildIdentity = [&](RemapOverlapCsr& csr) {
            csr.rowOffsets.resize(std::size_t(src.cells) + 1);
            csr.srcCols.resize(std::size_t(src.cells));
            csr.overlapAreaM2.resize(std::size_t(src.cells));
            for (int32_t i = 0; i < src.cells; ++i) {
                csr.rowOffsets[std::size_t(i)] = i;
                csr.srcCols[std::size_t(i)] = i;
                csr.overlapAreaM2[std::size_t(i)] = src.area[std::size_t(i)];
            }
            csr.rowOffsets[std::size_t(src.cells)] = src.cells;
        };
        buildIdentity(srcToDst);
        buildIdentity(dstToSrc);
        return;
    }

    std::vector<SphericalPoly> srcPolys(std::size_t(src.cells));
    double maxSrcAng = 0.0;
    for (int32_t i = 0; i < src.cells; ++i) {
        srcPolys[std::size_t(i)] = voronoiPolygon(src, i);
        const geometry::Vec3 c = src.centre[std::size_t(i)];
        for (int k = 0; k < srcPolys[std::size_t(i)].count; ++k)
            maxSrcAng = std::max(maxSrcAng, core::exact::acos(std::clamp(dot(c, srcPolys[std::size_t(i)].v[std::size_t(k)]), -1.0, 1.0)));
    }
    double maxDstAng = 0.0;
    std::vector<SphericalPoly> dstPolys(std::size_t(dst.cells));
    for (int32_t j = 0; j < dst.cells; ++j) {
        dstPolys[std::size_t(j)] = voronoiPolygon(dst, j);
        const geometry::Vec3 c = dst.centre[std::size_t(j)];
        for (int k = 0; k < dstPolys[std::size_t(j)].count; ++k)
            maxDstAng = std::max(maxDstAng, core::exact::acos(std::clamp(dot(c, dstPolys[std::size_t(j)].v[std::size_t(k)]), -1.0, 1.0)));
    }
    const double minCandDot = core::exact::cos(std::min(std::numbers::pi, maxSrcAng + maxDstAng + 1.0e-4));

    srcToDst.rowOffsets.assign(std::size_t(dst.cells) + 1, 0);
    std::vector<int32_t> srcCounts(std::size_t(src.cells), 0);
    std::vector<uint32_t> visited(std::size_t(src.cells), 0);
    uint32_t stamp = 0;
    std::vector<int32_t> queue;
    std::vector<std::pair<int32_t, double>> hits;
    int32_t hint = 0;

    for (int32_t j = 0; j < dst.cells; ++j) {
        const geometry::Vec3 cDst = dst.centre[std::size_t(j)];
        hint = locateCell(src, cDst, hint);
        queue.clear();
        hits.clear();
        ++stamp;
        visited[std::size_t(hint)] = stamp;
        queue.push_back(hint);
        for (std::size_t head = 0; head < queue.size(); ++head) {
            const int32_t i = queue[head];
            const double area = sphericalOverlapAreaM2(dstPolys[std::size_t(j)], srcPolys[std::size_t(i)]);
            if (area > 1.0e-6) hits.emplace_back(i, area);
            for (uint8_t k = 0; k < src.degree[std::size_t(i)]; ++k) {
                const int32_t nb = src.neighbors[std::size_t(i)][k];
                if (visited[std::size_t(nb)] == stamp) continue;
                if (dot(src.centre[std::size_t(nb)], cDst) >= minCandDot) {
                    visited[std::size_t(nb)] = stamp;
                    queue.push_back(nb);
                }
            }
        }
        std::sort(hits.begin(), hits.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        srcToDst.rowOffsets[std::size_t(j)] = int32_t(srcToDst.srcCols.size());
        for (const auto& [i, area] : hits) {
            srcToDst.srcCols.push_back(i);
            srcToDst.overlapAreaM2.push_back(area);
            ++srcCounts[std::size_t(i)];
        }
    }
    srcToDst.rowOffsets[std::size_t(dst.cells)] = int32_t(srcToDst.srcCols.size());

    // Build exact bit-identical transpose dst -> src CSR from the same overlap pairs.
    dstToSrc.rowOffsets.assign(std::size_t(src.cells) + 1, 0);
    for (int32_t i = 0; i < src.cells; ++i)
        dstToSrc.rowOffsets[std::size_t(i + 1)] = dstToSrc.rowOffsets[std::size_t(i)] + srcCounts[std::size_t(i)];
    dstToSrc.srcCols.resize(srcToDst.srcCols.size());
    dstToSrc.overlapAreaM2.resize(srcToDst.overlapAreaM2.size());
    auto cursor = dstToSrc.rowOffsets;
    for (int32_t j = 0; j < dst.cells; ++j) {
        for (int32_t k = srcToDst.rowOffsets[std::size_t(j)]; k < srcToDst.rowOffsets[std::size_t(j + 1)]; ++k) {
            const int32_t i = srcToDst.srcCols[std::size_t(k)];
            const int32_t pos = cursor[std::size_t(i)]++;
            dstToSrc.srcCols[std::size_t(pos)] = j;
            dstToSrc.overlapAreaM2[std::size_t(pos)] = srcToDst.overlapAreaM2[std::size_t(k)];
        }
    }
}

} // namespace derivean::grid::detail
