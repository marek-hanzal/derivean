// Cohesive authoritative concentric clipmap horizon mesh builder (Losasso & Hoppe 2004): exact ECEF curvature
// projection, T-junction-free 2:1 ring stitching, inner/outer skirts, and material/water/ice/thermal encoding (426 lines).
#include "terrain/fn/BuildHorizonMesh.hpp"

#include "geometry/fn/TangentAnchor.hpp"
#include "horizon/type/CubeChunk.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "terrain/fn/Terrain.hpp"
#include "voxel/constant/Materials.hpp"
#include "voxel/type/Cover.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace derivean {
namespace {

constexpr uint32_t InvalidIndex = std::numeric_limits<uint32_t>::max();

float srgbToLinear(float c) noexcept {
    return c <= 0.04045f ? c / 12.92f : std::pow((c + 0.055f) / 1.055f, 2.4f);
}

std::array<float, 3> materialLinearRgb(Material m) noexcept {
    const uint32_t hex = materialInfo(m).color;
    return {
        srgbToLinear(float((hex >> 16) & 0xFFu) / 255.0f),
        srgbToLinear(float((hex >> 8) & 0xFFu) / 255.0f),
        srgbToLinear(float(hex & 0xFFu) / 255.0f),
    };
}

std::array<float, 3> lerpRgb(const std::array<float, 3>& a, const std::array<float, 3>& b, float t) noexcept {
    const float w = std::clamp(t, 0.0f, 1.0f);
    return {
        a[0] + (b[0] - a[0]) * w,
        a[1] + (b[1] - a[1]) * w,
        a[2] + (b[2] - a[2]) * w,
    };
}

// 90-degree proper rotations in the XZ plane (determinant +1, preserves CCW winding).
std::pair<int, int> rotateGrid(int ix, int iz, int dir) noexcept {
    switch (dir & 3) {
        case 1: return {-iz, ix};
        case 2: return {-ix, -iz};
        case 3: return {iz, -ix};
        default: return {ix, iz};
    }
}

HorizonVertex sampleHorizonVertex(const planet::Planet& planet,
                                  const geometry::TangentAnchor& anchor,
                                  const geometry::TangentAnchor& localAnchor,
                                  double centerX,
                                  double centerZ,
                                  double dx,
                                  double dz,
                                  double filterMeters,
                                  double innerHalfM,
                                  double outerHalfM,
                                  double bulkLavaK,
                                  planet::QueryHint& hint,
                                  const geomorphology::CascadeSampleProvider* cascade) {
    const double R = localAnchor.radius;
    const double wx = centerX + dx;
    const double wz = centerZ + dz;
    const geometry::Vec3 u = geometry::normalized(anchor.up * R + anchor.east * wx + anchor.south * wz);
    const terrain::TerrainColumn col = planet::samplePlanetTerrain(planet, u, &hint, filterMeters, cascade);

    const double solidRaw = terrain::solidSurface(col);
    const double waterRaw = terrain::waterSurface(col);
    const double solidH = std::isfinite(solidRaw) ? solidRaw : 0.0;
    const bool hasWater = std::isfinite(waterRaw) && waterRaw > ocean::DryWaterLevel * 0.5 && waterRaw > solidH + 0.02;
    const double elevH = hasWater ? waterRaw : solidH;

    // Cancellation-free exact ECEF projection into `localAnchor` minus `localAnchor.up * R`:
    // worldPos = u * (R + elevH), 1 - dot(u, up) = 0.5 * |u - up|^2 => y_drop = -0.5 * R * |u - up|^2.
    const geometry::Vec3 du = u - localAnchor.up;
    const double halfChordSq = 0.5 * geometry::dot(du, du);
    const double cosTheta = 1.0 - halfChordSq;
    const double px = (R + elevH) * geometry::dot(u, localAnchor.east);
    const double py = elevH * cosTheta - R * halfChordSq;
    const double pz = (R + elevH) * geometry::dot(u, localAnchor.south);

    // Exact radial sphere-up normal in local tangent frame (used directly for water and as fallback for land).
    const geometry::Vec3 radialN = geometry::ecefVectorToLocal(localAnchor, u);
    const double radialLen = geometry::length(radialN);
    const std::array<float, 3> sphereUp = radialLen > 1e-6
        ? std::array<float, 3>{float(radialN.x / radialLen), float(radialN.y / radialLen), float(radialN.z / radialLen)}
        : std::array<float, 3>{0.0f, 1.0f, 0.0f};

    HorizonVertex v{};
    v.pos = {float(px), float(py), float(pz)};
    v.normal = sphereUp;
    const double radialDist = std::max(std::abs(dx), std::abs(dz));
    v.distanceFade = float(std::clamp((radialDist - innerHalfM) / std::max(outerHalfM - innerHalfM, 1.0), 0.0, 1.0));

    if (hasWater) {
        v.flags |= HorizonFlagWater;
        const double depthM = std::max(0.0, waterRaw - (std::isfinite(col.ground) ? col.ground : 0.0));
        const bool marine = col.oceanConnected || col.marinePool;
        // Beer-Lambert spectral water absorption (Pope & Fry 1997) blending seabed into deep water scatter.
        const std::array<float, 3> absCoeff = marine
            ? std::array<float, 3>{0.36f, 0.055f, 0.018f}
            : std::array<float, 3>{0.37f, 0.09f, 0.09f};
        const std::array<float, 3> deepCol = marine
            ? std::array<float, 3>{0.008f, 0.036f, 0.068f}
            : std::array<float, 3>{0.014f, 0.044f, 0.052f};
        const std::array<float, 3> bedCol = materialLinearRgb(col.surface);
        // Round-trip optical depth (downwelling + upwelling = 2 * depth) in water column.
        const float opticalDepthM = float(std::min(depthM * 2.0, 120.0));
        std::array<float, 3> wCol{};
        for (int c = 0; c < 3; ++c) {
            const float trans = std::exp(-absCoeff[c] * opticalDepthM);
            wCol[c] = bedCol[c] * trans + deepCol[c] * (1.0f - trans);
        }
        v.color = wCol;
        v.roughness = 0.06f;
        // Blend unconsolidated drift sea-ice floes onto open marine surface.
        if (marine && col.seaIceFraction > 0.02) {
            const float iceW = float(std::clamp(col.seaIceFraction, 0.0, 0.88));
            v.color = lerpRgb(v.color, {0.76f, 0.84f, 0.90f}, iceW);
            v.roughness = 0.06f + 0.30f * iceW;
            if (iceW > 0.45f) v.flags |= HorizonFlagIce;
        }
        return v;
    }

    Material surfMat = terrain::surfaceMaterial(col);
    if (col.geologicalLavaM > 0.0 && material::voxelIsMolten(surfMat)
        && col.volcanicDeposit.lavaM + col.volcanicDeposit.pyroclastM <= 0.0) {
        // Match FarCubes (CubeChunk.cpp) and local voxel sampling: trace sub-slab geologicalLavaM
        // averages do not turn dry rock/sediment continents into glowing molten sheets.
        surfMat = terrain::solidAt(col, u, col.ground - 0.5 * yEdgeOf(CoarsestCubes));
    }
    const bool surfMolten = material::voxelIsMolten(surfMat);
    const bool primordialCrust = !surfMolten && col.primordialMeltFraction > 0.35;
    const bool isMolten = surfMolten || primordialCrust;
    bool isIce = (surfMat == Material::Ice || surfMat == Material::Snow
                  || col.seaIceThicknessM > 0.0 || col.iceThicknessM > 0.15);

    std::array<float, 3> albedo = materialLinearRgb(surfMat);
    if (!isMolten && surfMat != Material::VolcanicAsh) {
        const double aboveSea = solidH - col.seaLevel;
        const double snowFrac = (surfMat == Material::Snow || surfMat == Material::Ice)
            ? 1.0
            : terrain::snowCover(col.temperatureK, aboveSea, col.slope, col.precipitation);
        if (snowFrac > 0.01) {
            albedo = lerpRgb(albedo, {0.84f, 0.88f, 0.93f}, float(snowFrac));
            if (snowFrac > 0.50) isIce = true;
        }
    }

    if (isMolten) {
        v.flags |= HorizonFlagMolten;
        const geometry::Vec3 ecef = u * (R + solidH);
        double skinK = 1420.0;
        if (col.volcanicDeposit.lavaM > 0.0 && col.volcanicDeposit.contactTemperatureK > 600.0) {
            skinK = std::clamp(col.volcanicDeposit.contactTemperatureK, 700.0, 1580.0);
        } else if (surfMolten) {
            skinK = convectiveLavaKelvin(
                ecef.x, ecef.y, ecef.z, bulkLavaK, moltenSolidusKelvin(surfMat),
                filterMeters, 1, col.primordialExposure);
            const double coarseW = std::clamp((filterMeters - 32.0) / 160.0, 0.0, 1.0);
            const double avgK = 700.0 + 340.0 * std::clamp(col.primordialExposure, 0.0, 1.0);
            skinK = skinK * (1.0 - coarseW) + avgK * coarseW;
        } else {
            skinK = thinCrustOverLavaKelvin(
                ecef.x, ecef.y, ecef.z, bulkLavaK, moltenSolidusKelvin(surfMat),
                filterMeters, 1, col.primordialExposure);
            const double coarseW = std::clamp((filterMeters - 32.0) / 160.0, 0.0, 1.0);
            const double avgK = 570.0 + 180.0 * std::clamp(col.primordialExposure, 0.0, 1.0);
            skinK = skinK * (1.0 - coarseW) + avgK * coarseW;
        }
        const std::array<float, 3> darkCrust{
            0.036f * 0.70f + albedo[0] * 0.42f * 0.30f,
            0.031f * 0.70f + albedo[1] * 0.42f * 0.30f,
            0.030f * 0.70f + albedo[2] * 0.42f * 0.30f,
        };
        const float crustBlend = surfMolten ? 1.0f : std::clamp(float((skinK - 540.0) / 240.0), 0.0f, 1.0f);
        v.color = lerpRgb(albedo, darkCrust, crustBlend);
        v.roughness = std::clamp(float((skinK - 500.0) / 1302.0), 0.0f, 1.0f);
    } else if (isIce) {
        v.flags |= HorizonFlagIce;
        v.color = albedo;
        v.roughness = (surfMat == Material::Ice || col.seaIceThicknessM > 0.0) ? 0.25f : 0.65f;
    } else {
        v.color = albedo;
        v.roughness = std::clamp(materialInfo(surfMat).roughness, 0.40f, 0.98f);
    }
    return v;
}

void emitSkirtLoop(std::vector<HorizonVertex>& vertices,
                   std::vector<uint32_t>& indices,
                   const std::vector<uint32_t>& topLoop,
                   double dropMeters) {
    if (topLoop.size() < 4 || dropMeters <= 0.0) return;
    const size_t n = topLoop.size();
    const uint32_t baseBot = uint32_t(vertices.size());
    vertices.reserve(vertices.size() + n);
    for (uint32_t topIdx : topLoop) {
        HorizonVertex bot = vertices[topIdx];
        bot.pos[1] -= float(dropMeters);
        bot.flags |= HorizonFlagSkirt;
        vertices.push_back(bot);
    }
    indices.reserve(indices.size() + n * 6);
    for (size_t i = 0; i < n; ++i) {
        const size_t next = (i + 1) % n;
        const uint32_t tA = topLoop[i];
        const uint32_t tB = topLoop[next];
        const uint32_t bA = baseBot + uint32_t(i);
        const uint32_t bB = baseBot + uint32_t(next);
        // Wound inward toward the player (tangent x down points inward along the perimeter loop).
        indices.push_back(tA);
        indices.push_back(tB);
        indices.push_back(bA);
        indices.push_back(tB);
        indices.push_back(bB);
        indices.push_back(bA);
    }
}

} // namespace

HorizonMeshData buildHorizonMesh(const planet::Planet& planet,
                                 const geometry::TangentAnchor& anchor,
                                 double centerX,
                                 double centerZ,
                                 const HorizonMeshConfig& config,
                                 const geomorphology::CascadeSampleProvider* cascade) {
    const auto startTime = std::chrono::steady_clock::now();

    const int M = (std::max(2, config.cellsPerHalfRing) + 1) & ~1; // even >= 2
    const int rings = std::clamp(config.ringCount, 1, 14);
    const double innerHalfM = std::max(16.0, config.innerHalfExtentM);
    const double outerHalfM = innerHalfM * double(1 << rings);
    const double R = anchor.radius > 1000.0 ? anchor.radius : geometry::PlanetRadius;

    const geometry::Vec3 centerDir = geometry::normalized(anchor.up * R + anchor.east * centerX + anchor.south * centerZ);
    const geometry::TangentAnchor localAnchor = (centerX == 0.0 && centerZ == 0.0)
        ? geometry::TangentAnchor{anchor.up, anchor.east, anchor.south, R}
        : geometry::transportAnchor(anchor, centerDir, R);

    const planet::PlanetSummary meta = planet::planetMeta(planet);
    const double bulkLavaK = std::clamp(meta.surfaceKelvin, 1320.0, 1780.0);

    HorizonMeshData out{};
    out.origin = {centerX, 0.0, centerZ};
    out.innerHalfExtentM = innerHalfM;
    out.outerHalfExtentM = outerHalfM;
    out.planetRadiusM = R;
    out.seaLevelM = meta.seaLevel;
    out.ringCount = rings;

    const int S = 4 * M + 1;
    const auto gridPos = [M, S](int ix, int iz) noexcept -> size_t {
        return size_t((iz + 2 * M) * S + (ix + 2 * M));
    };

    std::vector<std::vector<uint32_t>> ringGrid(size_t(rings), std::vector<uint32_t>(size_t(S * S), InvalidIndex));
    const size_t approxVerts = size_t(rings) * size_t(12 * M * M + 12 * M) + size_t(24 * M);
    out.vertices.reserve(approxVerts);
    out.indices.reserve(size_t(rings) * size_t(12 * M * M) * 6u + size_t(24 * M) * 6u);

    planet::QueryHint hint{};

    // 1. Sample vertices across concentric power-of-2 rings, sharing exact boundary vertex indices between ring r and r+1.
    for (int r = 0; r < rings; ++r) {
        const double ringInner = innerHalfM * double(1 << r);
        const double step = ringInner / double(M);
        const bool isOuterMost = (r == rings - 1);
        auto& cur = ringGrid[size_t(r)];

        for (int iz = -2 * M; iz <= 2 * M; ++iz) {
            for (int ix = -2 * M; ix <= 2 * M; ++ix) {
                const int ringDist = std::max(std::abs(ix), std::abs(iz));
                if (ringDist < M) continue; // inside inner cutout
                if (r > 0 && ringDist == M) {
                    // Reuse the exact even outer vertex from ring r-1 for bit-identical watertight stitching.
                    cur[gridPos(ix, iz)] = ringGrid[size_t(r - 1)][gridPos(2 * ix, 2 * iz)];
                    continue;
                }
                if (!isOuterMost && ringDist == 2 * M && (((ix & 1) != 0) || ((iz & 1) != 0))) {
                    // Odd outer vertices are omitted; 2:1 stitching connects directly to even shared vertices.
                    continue;
                }
                const double filterM = (!isOuterMost && ringDist == 2 * M) ? (step * 1.5) : step;
                const uint32_t vIdx = uint32_t(out.vertices.size());
                out.vertices.push_back(sampleHorizonVertex(
                    planet, anchor, localAnchor, centerX, centerZ,
                    double(ix) * step, double(iz) * step,
                    filterM, innerHalfM, outerHalfM, bulkLavaK, hint, cascade));
                cur[gridPos(ix, iz)] = vIdx;
            }
        }
    }

    // 2. Emit CCW (+Y normal) triangles with T-junction-free 2:1 stitching along every inter-ring boundary.
    const auto emitTri = [&](uint32_t a, uint32_t b, uint32_t c) {
        out.indices.push_back(a);
        out.indices.push_back(b);
        out.indices.push_back(c);
    };
    const auto emitQuad = [&](const std::vector<uint32_t>& g, int ix, int iz) {
        const uint32_t v00 = g[gridPos(ix, iz)];
        const uint32_t v10 = g[gridPos(ix + 1, iz)];
        const uint32_t v01 = g[gridPos(ix, iz + 1)];
        const uint32_t v11 = g[gridPos(ix + 1, iz + 1)];
        emitTri(v00, v01, v10);
        emitTri(v10, v01, v11);
    };

    for (int r = 0; r < rings; ++r) {
        const auto& g = ringGrid[size_t(r)];
        const bool isOuterMost = (r == rings - 1);
        const int minCell = isOuterMost ? -2 * M : (-2 * M + 1);
        const int maxCell = isOuterMost ? (2 * M - 1) : (2 * M - 2);

        for (int iz = minCell; iz <= maxCell; ++iz) {
            for (int ix = minCell; ix <= maxCell; ++ix) {
                if (ix >= -M && ix < M && iz >= -M && iz < M) continue;
                emitQuad(g, ix, iz);
            }
        }

        if (!isOuterMost) {
            const auto atRot = [&](int ix, int iz, int dir) -> uint32_t {
                const auto [rx, rz] = rotateGrid(ix, iz, dir);
                return g[gridPos(rx, rz)];
            };
            for (int dir = 0; dir < 4; ++dir) {
                // Side stitching strip: 2 inner cells -> 1 outer edge (3 triangles, zero T-junctions).
                for (int k = -M + 1; k <= M - 2; ++k) {
                    const int x0 = 2 * k;
                    const uint32_t A = atRot(x0,     2 * M - 1, dir);
                    const uint32_t B = atRot(x0 + 1, 2 * M - 1, dir);
                    const uint32_t C = atRot(x0 + 2, 2 * M - 1, dir);
                    const uint32_t P = atRot(x0,     2 * M,     dir);
                    const uint32_t Q = atRot(x0 + 2, 2 * M,     dir);
                    emitTri(A, P, B);
                    emitTri(B, P, Q);
                    emitTri(B, Q, C);
                }
                // Corner L-region fan around Ic = (2M-1, 2M-1): 4 triangles matching both outer edges exactly.
                const uint32_t Iz     = atRot(2 * M - 2, 2 * M - 1, dir);
                const uint32_t Ic     = atRot(2 * M - 1, 2 * M - 1, dir);
                const uint32_t Ix     = atRot(2 * M - 1, 2 * M - 2, dir);
                const uint32_t Pz     = atRot(2 * M - 2, 2 * M,     dir);
                const uint32_t Corner = atRot(2 * M,     2 * M,     dir);
                const uint32_t Px     = atRot(2 * M,     2 * M - 2, dir);
                emitTri(Iz, Pz, Ic);
                emitTri(Ic, Pz, Corner);
                emitTri(Ic, Corner, Px);
                emitTri(Ic, Px, Ix);
            }
        }
    }

    out.terrainIndexCount = uint32_t(out.indices.size());

    // 3. Smooth area-weighted surface normals from incident terrain triangles (preserving exact radial normals on water).
    std::vector<std::array<double, 3>> accumN(out.vertices.size(), {0.0, 0.0, 0.0});
    for (size_t t = 0; t + 2 < out.terrainIndexCount; t += 3) {
        const uint32_t i0 = out.indices[t + 0];
        const uint32_t i1 = out.indices[t + 1];
        const uint32_t i2 = out.indices[t + 2];
        const auto& p0 = out.vertices[i0].pos;
        const auto& p1 = out.vertices[i1].pos;
        const auto& p2 = out.vertices[i2].pos;
        const double e1x = double(p1[0]) - double(p0[0]);
        const double e1y = double(p1[1]) - double(p0[1]);
        const double e1z = double(p1[2]) - double(p0[2]);
        const double e2x = double(p2[0]) - double(p0[0]);
        const double e2y = double(p2[1]) - double(p0[1]);
        const double e2z = double(p2[2]) - double(p0[2]);
        const double nx = e1y * e2z - e1z * e2y;
        const double ny = e1z * e2x - e1x * e2z;
        const double nz = e1x * e2y - e1y * e2x;
        for (uint32_t idx : {i0, i1, i2}) {
            accumN[idx][0] += nx;
            accumN[idx][1] += ny;
            accumN[idx][2] += nz;
        }
    }
    for (size_t i = 0; i < out.vertices.size(); ++i) {
        if ((out.vertices[i].flags & HorizonFlagWater) != 0u) continue;
        const double nx = accumN[i][0];
        const double ny = accumN[i][1];
        const double nz = accumN[i][2];
        const double len = std::sqrt(nx * nx + ny * ny + nz * nz);
        if (len > 1e-6) {
            out.vertices[i].normal = {float(nx / len), float(ny / len), float(nz / len)};
        }
    }

    // 4. Downward overlap skirts at inner cutout (ring 0, radius M) and outer horizon rim (ring N-1, radius 2M).
    const auto collectPerimeter = [&](const std::vector<uint32_t>& g, int rad) {
        std::vector<uint32_t> loop;
        loop.reserve(size_t(8 * rad));
        for (int ix = -rad; ix < rad; ++ix) loop.push_back(g[gridPos(ix, rad)]);     // +Z edge (-rad -> +rad)
        for (int iz = rad; iz > -rad; --iz) loop.push_back(g[gridPos(rad, iz)]);     // +X edge (+rad -> -rad)
        for (int ix = rad; ix > -rad; --ix) loop.push_back(g[gridPos(ix, -rad)]);    // -Z edge (+rad -> -rad)
        for (int iz = -rad; iz < rad; ++iz) loop.push_back(g[gridPos(-rad, iz)]);    // -X edge (-rad -> +rad)
        return loop;
    };
    const double step0 = innerHalfM / double(M);
    emitSkirtLoop(out.vertices, out.indices, collectPerimeter(ringGrid[0], M),
                  std::max(config.innerSkirtDepthM, step0 * 4.0));
    emitSkirtLoop(out.vertices, out.indices, collectPerimeter(ringGrid[size_t(rings - 1)], 2 * M),
                  config.outerSkirtDepthM);

    out.buildMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startTime).count();
    return out;
}

} // namespace derivean
