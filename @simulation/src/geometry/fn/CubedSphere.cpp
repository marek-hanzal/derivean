// Equiangular cubed-sphere projection and quadtree addressing (Ronchi, Iacono & Paolucci 1996,
// doi:10.1006/jcph.1996.0047; S2 face orientation, Sphere.hpp GeometryVersion = 1).
#include "geometry/fn/CubedSphere.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/fn/Metric.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::geometry {
namespace {

inline constexpr double QuarterPi = std::numbers::pi * 0.25;
inline constexpr double FourOverPi = 4.0 / std::numbers::pi;

inline Vec3 faceComponents(uint8_t face, double w, double u, double v) noexcept {
    switch (face) {
        case 0: return { w,  u,  v};
        case 1: return {-u,  w,  v};
        case 2: return {-u, -v,  w};
        case 3: return {-w, -v, -u};
        case 4: return { v, -w, -u};
        case 5: return { v,  u, -w};
        default: return {0.0, 0.0, 0.0};
    }
}

inline void extractFaceComponents(uint8_t face, Vec3 d, double& w, double& pu, double& pv) noexcept {
    switch (face) {
        case 0: w =  d.x; pu =  d.y; pv =  d.z; break;
        case 1: w =  d.y; pu = -d.x; pv =  d.z; break;
        case 2: w =  d.z; pu = -d.x; pv = -d.y; break;
        case 3: w = -d.x; pu = -d.z; pv = -d.y; break;
        case 4: w = -d.y; pu = -d.z; pv =  d.x; break;
        case 5: w = -d.z; pu =  d.y; pv =  d.x; break;
        default: w = 0.0; pu = 0.0; pv = 0.0; break;
    }
}

} // namespace

double equiangularToTangent(double coord) noexcept {
    return core::exact::tan(QuarterPi * coord);
}

double tangentToEquiangular(double tangent) noexcept {
    return FourOverPi * core::exact::atan(tangent);
}

Vec3 faceUVToUnit(uint8_t face, double u, double v) noexcept {
    return normalized(faceComponents(face, 1.0, u, v));
}

Vec3 faceXiEtaToUnit(uint8_t face, double xi, double eta) noexcept {
    if (std::abs(xi) <= 1.0 && std::abs(eta) <= 1.0) {
        return faceUVToUnit(face, equiangularToTangent(xi), equiangularToTangent(eta));
    }
    // Singularity-free extended gnomonic projection for cross-face and corner aprons.
    const double cxi = std::clamp(xi, -1.95, 1.95);
    const double ceta = std::clamp(eta, -1.95, 1.95);
    double sa{}, ca{}, sb{}, cb{};
    core::exact::sincos(QuarterPi * cxi, sa, ca);
    core::exact::sincos(QuarterPi * ceta, sb, cb);
    return normalized(faceComponents(face, ca * cb, sa * cb, ca * sb));
}

FaceXiEta unitToFaceXiEta(Vec3 unitDir) noexcept {
    const double ax = std::abs(unitDir.x);
    const double ay = std::abs(unitDir.y);
    const double az = std::abs(unitDir.z);
    uint8_t face = 0u;
    double u = 0.0;
    double v = 0.0;
    if (ax >= ay && ax >= az) {
        if (unitDir.x >= 0.0) {
            face = 0u;
            const double inv = (ax > 0.0) ? (1.0 / unitDir.x) : 0.0;
            u = unitDir.y * inv;
            v = unitDir.z * inv;
        } else {
            face = 3u;
            const double inv = 1.0 / unitDir.x;
            u = unitDir.z * inv;
            v = unitDir.y * inv;
        }
    } else if (ay >= az) {
        if (unitDir.y >= 0.0) {
            face = 1u;
            const double inv = 1.0 / unitDir.y;
            u = -unitDir.x * inv;
            v = unitDir.z * inv;
        } else {
            face = 4u;
            const double inv = 1.0 / unitDir.y;
            u = unitDir.z * inv;
            v = -unitDir.x * inv;
        }
    } else {
        if (unitDir.z >= 0.0) {
            face = 2u;
            const double inv = 1.0 / unitDir.z;
            u = -unitDir.x * inv;
            v = -unitDir.y * inv;
        } else {
            face = 5u;
            const double inv = 1.0 / unitDir.z;
            u = -unitDir.y * inv;
            v = -unitDir.x * inv;
        }
    }
    return {face, tangentToEquiangular(u), tangentToEquiangular(v)};
}

FaceXiEta projectUnitToFace(Vec3 unitDir, uint8_t face) noexcept {
    if (face >= uint8_t(FaceCount)) return {uint8_t(FaceCount), 0.0, 0.0};
    double w{}, pu{}, pv{};
    extractFaceComponents(face, unitDir, w, pu, pv);
    if (!(w > 1.0e-12)) return {uint8_t(FaceCount), 0.0, 0.0};
    return {face, FourOverPi * core::exact::atan2(pu, w), FourOverPi * core::exact::atan2(pv, w)};
}

TileKey tileParent(TileKey key) noexcept {
    if (!isValidTileKey(key) || key.level == 0u) return key;
    return {key.face, uint8_t(key.level - 1u), key.ix >> 1, key.iz >> 1};
}

TileKey tileChild(TileKey key, uint8_t quadrant) noexcept {
    if (!isValidTileKey(key) || key.level >= uint8_t(MaxLevel)) return key;
    const uint32_t cx = (quadrant >> 1) & 1u;
    const uint32_t cz = quadrant & 1u;
    return {key.face, uint8_t(key.level + 1u), (key.ix << 1) | cx, (key.iz << 1) | cz};
}

std::array<TileKey, 4> tileChildren(TileKey key) noexcept {
    return {tileChild(key, 0u), tileChild(key, 1u), tileChild(key, 2u), tileChild(key, 3u)};
}

TileKey tileAncestor(TileKey key, uint8_t targetLevel) noexcept {
    if (!isValidTileKey(key) || targetLevel >= key.level) return key;
    const uint8_t shift = uint8_t(key.level - targetLevel);
    return {key.face, targetLevel, key.ix >> shift, key.iz >> shift};
}

bool isTileAncestor(TileKey ancestor, TileKey descendant) noexcept {
    if (!isValidTileKey(ancestor) || !isValidTileKey(descendant)) return false;
    if (ancestor.face != descendant.face || ancestor.level > descendant.level) return false;
    const uint8_t shift = uint8_t(descendant.level - ancestor.level);
    return (descendant.ix >> shift) == ancestor.ix && (descendant.iz >> shift) == ancestor.iz;
}

TileKey tileKeyForUnitDir(Vec3 unitDir, uint8_t targetLevel) noexcept {
    const uint8_t clampedLevel = std::min(targetLevel, uint8_t(MaxLevel));
    const FaceXiEta fx = unitToFaceXiEta(unitDir);
    const double side = double(1u << clampedLevel);
    const double s = std::clamp(0.5 * (fx.xi + 1.0), 0.0, 1.0);
    const double t = std::clamp(0.5 * (fx.eta + 1.0), 0.0, 1.0);
    const uint32_t maxIdx = (1u << clampedLevel) - 1u;
    const uint32_t ix = std::min(maxIdx, uint32_t(s * side));
    const uint32_t iz = std::min(maxIdx, uint32_t(t * side));
    return {fx.face, clampedLevel, ix, iz};
}

TileBounds tileBounds(TileKey key) noexcept {
    if (!isValidTileKey(key)) return {};
    const double step = 2.0 / double(1u << key.level);
    const double xiMin = -1.0 + double(key.ix) * step;
    const double etaMin = -1.0 + double(key.iz) * step;
    return {xiMin, xiMin + step, etaMin, etaMin + step};
}

Vec3 tileCenterUnit(TileKey key) noexcept {
    const TileBounds b = tileBounds(key);
    return faceXiEtaToUnit(key.face, 0.5 * (b.xiMin + b.xiMax), 0.5 * (b.etaMin + b.etaMax));
}

std::array<Vec3, 4> tileCornerUnits(TileKey key) noexcept {
    const TileBounds b = tileBounds(key);
    return {
        faceXiEtaToUnit(key.face, b.xiMin, b.etaMin),
        faceXiEtaToUnit(key.face, b.xiMax, b.etaMin),
        faceXiEtaToUnit(key.face, b.xiMax, b.etaMax),
        faceXiEtaToUnit(key.face, b.xiMin, b.etaMax),
    };
}

Vec3 tileGridNodeUnit(TileKey key, int ix, int iz, int intervals) noexcept {
    const TileBounds b = tileBounds(key);
    const double inv = (intervals > 0) ? (1.0 / double(intervals)) : 0.0;
    const double xi = b.xiMin + (b.xiMax - b.xiMin) * (double(ix) * inv);
    const double eta = b.etaMin + (b.etaMax - b.etaMin) * (double(iz) * inv);
    return faceXiEtaToUnit(key.face, xi, eta);
}

double tileSphericalArea(TileKey key) noexcept {
    const auto c = tileCornerUnits(key);
    return sphericalExcess(c[0], c[1], c[2]) + sphericalExcess(c[0], c[2], c[3]);
}

double tileChordRadiusM(TileKey key) noexcept {
    const Vec3 center = tileCenterUnit(key);
    const auto corners = tileCornerUnits(key);
    double maxDist = 0.0;
    for (const Vec3& corner : corners) maxDist = std::max(maxDist, distanceBetween(center, corner));
    return maxDist;
}

std::vector<TileKey> tileAdjacentKeys(TileKey key) {
    std::vector<TileKey> out;
    if (!isValidTileKey(key)) return out;
    const TileBounds b = tileBounds(key);
    const double step = b.xiMax - b.xiMin;
    const double cx = 0.5 * (b.xiMin + b.xiMax);
    const double cz = 0.5 * (b.etaMin + b.etaMax);
    out.reserve(8);
    for (int dz = -1; dz <= 1; ++dz) {
        for (int dx = -1; dx <= 1; ++dx) {
            if (dx == 0 && dz == 0) continue;
            const Vec3 probe = faceXiEtaToUnit(key.face, cx + double(dx) * step, cz + double(dz) * step);
            const TileKey nb = tileKeyForUnitDir(probe, key.level);
            if (nb == key) continue;
            if (std::find(out.begin(), out.end(), nb) == out.end()) out.push_back(nb);
        }
    }
    return out;
}

} // namespace derivean::geometry
