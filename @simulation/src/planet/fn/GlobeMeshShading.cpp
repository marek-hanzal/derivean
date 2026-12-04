#include "planet/fn/GlobeMeshInternal.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::planet {

void computeGlobeNormalsAndTpi(GlobeMeshData& mesh, const GlobeTopology& topo,
                               std::span<const float> fineValley, std::span<const float> fineRidge,
                               core::Workers* workers) {
    const auto& verts = topo.verts;
    const auto& tris = topo.tris;
    const size_t n = verts.size();
    const auto parallel = [&](int count, const auto& fn, int grain = 2048) {
        if (workers && count >= grain) workers->parallelFor(count, fn, grain);
        else fn(0, count);
    };

    // Compute smooth area-weighted displaced surface normals AND multi-ring Topographic Position Index
    // (TPI = elev - 4-pass smoothed regional reference) so the globe inspector exposes every real hole,
    // canyon, rift graben, trench, and mountain crest without artificial 1-ring coarse midpoint hexagons.
    std::vector<geometry::Vec3> disp(n);
    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const double elev = double(mesh.elevations[i]);
            // Match the exaggerated globe projection used by GlobeMesh.vert.slang.
            const double relElev = std::max(elev, double(mesh.waterLevel[i])) + 4000.0;
            const double r = 1.0 + std::clamp(relElev / geometry::PlanetRadius, -0.002, 0.0028) * 5.0;
            disp[i] = verts[i] * r;
        }
    });

    const size_t faceCount = tris.size();
    std::vector<geometry::Vec3> faceNorm(faceCount);
    parallel(int(faceCount), [&](int begin, int end) {
        for (int fi = begin; fi < end; ++fi) {
            const size_t f = size_t(fi);
            const auto& t = tris[f];
            const geometry::Vec3 a = disp[t[0]], b = disp[t[1]], c = disp[t[2]];
            geometry::Vec3 fn = cross(b - a, c - a);
            if (dot(fn, a) < 0.0) fn = fn * -1.0;
            faceNorm[f] = fn;
        }
    });

    std::vector<geometry::Vec3> normAcc(n);
    std::vector<float> nbSlopeMax(n, 0.0f);
    std::vector<float> refElev(n);
    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const float hi = mesh.elevations[i];
            refElev[i] = hi;
            geometry::Vec3 na{};
            const uint32_t tb = topo.triHead[i], te = topo.triHead[i + 1];
            for (uint32_t p = tb; p < te; ++p) na = na + faceNorm[topo.triList[p]];
            normAcc[i] = na;
            const uint8_t deg = topo.nbDeg[i];
            const auto& nbs = topo.nbVert[i];
            const auto& invD = topo.nbInvDist[i];
            float sMax = 0.0f;
            for (uint8_t j = 0; j < deg; ++j) {
                const float dh = std::abs(hi - mesh.elevations[nbs[j]]);
                sMax = std::max(sMax, dh * invD[j]);
            }
            nbSlopeMax[i] = sMax;
        }
    });

    // 4-pass Jacobi smoothing builds a ~180 km regional reference elevation on the ~55 km subdivided mesh.
    std::vector<float> refNext(n);
    for (int pass = 0; pass < 4; ++pass) {
        parallel(int(n), [&](int begin, int end) {
            for (int idx = begin; idx < end; ++idx) {
                const size_t i = size_t(idx);
                const uint8_t deg = topo.nbDeg[i];
                if (deg == 0) { refNext[i] = refElev[i]; continue; }
                float sum = 0.0f;
                const auto& nbs = topo.nbVert[i];
                for (uint8_t j = 0; j < deg; ++j) sum += refElev[nbs[j]];
                refNext[i] = std::fma(0.75f, sum / float(deg), 0.25f * refElev[i]);
            }
        });
        refElev.swap(refNext);
    }

    // 1-pass gentle vertex TPI smoothing removes residual single-vertex triangulation spikes while keeping canyons crisp.
    std::vector<float> rawTpi(n);
    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            rawTpi[i] = (mesh.elevations[i] - refElev[i])
                      - 240.0f * fineValley[i] + 115.0f * fineRidge[i];
        }
    });

    parallel(int(n), [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const geometry::Vec3 sn = length(normAcc[i]) > 1e-12 ? normalized(normAcc[i]) : verts[i];
            mesh.normals[i * 3 + 0] = float(sn.x);
            mesh.normals[i * 3 + 1] = float(sn.y);
            mesh.normals[i * 3 + 2] = float(sn.z);

            const float regionalSlope = nbSlopeMax[i] * 8.5f;
            mesh.diagnostics[i * 4 + 0] = std::max(mesh.diagnostics[i * 4 + 0], regionalSlope);
            const uint8_t deg = topo.nbDeg[i];
            float smoothTpi = rawTpi[i];
            if (deg > 0) {
                float sum = 0.0f;
                const auto& nbs = topo.nbVert[i];
                for (uint8_t j = 0; j < deg; ++j) sum += rawTpi[nbs[j]];
                smoothTpi = std::fma(0.38f, sum / float(deg), 0.62f * rawTpi[i]);
            }
            mesh.diagnostics[i * 4 + 1] = smoothTpi;
        }
    });
}

} // namespace derivean::planet
