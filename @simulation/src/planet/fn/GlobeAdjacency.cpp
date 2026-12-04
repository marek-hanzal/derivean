#include "planet/fn/GlobeMeshInternal.hpp"

#include "geometry/constant/Sphere.hpp"

#include <algorithm>

namespace derivean::planet {

void buildGlobeAdjacency(GlobeTopology& topo) {
    const size_t n = topo.verts.size();
    const size_t faceCount = topo.tris.size();
    topo.indices.resize(faceCount * 3);
    topo.triHead.assign(n + 1, 0);
    for (size_t f = 0; f < faceCount; ++f) {
        const auto& t = topo.tris[f];
        topo.indices[f * 3 + 0] = t[0];
        topo.indices[f * 3 + 1] = t[1];
        topo.indices[f * 3 + 2] = t[2];
        ++topo.triHead[t[0] + 1];
        ++topo.triHead[t[1] + 1];
        ++topo.triHead[t[2] + 1];
    }
    for (size_t i = 0; i < n; ++i) topo.triHead[i + 1] += topo.triHead[i];
    std::vector<uint32_t> triCursor(topo.triHead.begin(), topo.triHead.begin() + ptrdiff_t(n));
    topo.triList.resize(faceCount * 3);
    for (size_t f = 0; f < faceCount; ++f) {
        const auto& t = topo.tris[f];
        topo.triList[triCursor[t[0]]++] = uint32_t(f);
        topo.triList[triCursor[t[1]]++] = uint32_t(f);
        topo.triList[triCursor[t[2]]++] = uint32_t(f);
    }

    topo.nbVert.resize(n);
    topo.nbInvDist.resize(n);
    topo.nbDeg.assign(n, 0);
    for (size_t i = 0; i < n; ++i) {
        uint8_t deg = 0;
        std::array<uint32_t, 6> nbs{};
        const uint32_t tb = topo.triHead[i], te = topo.triHead[i + 1];
        for (uint32_t p = tb; p < te; ++p) {
            const auto& t = topo.tris[topo.triList[p]];
            for (int k = 0; k < 3; ++k) {
                const uint32_t v = t[k];
                if (v == uint32_t(i)) continue;
                bool seen = false;
                for (uint8_t j = 0; j < deg; ++j) {
                    if (nbs[j] == v) { seen = true; break; }
                }
                if (!seen && deg < 6) nbs[deg++] = v;
            }
        }
        topo.nbVert[i] = nbs;
        topo.nbDeg[i] = deg;
        const geometry::Vec3 vi = topo.verts[i];
        std::array<float, 6> invD{};
        for (uint8_t j = 0; j < deg; ++j) {
            const double dist = std::max(1000.0, length(vi - topo.verts[nbs[j]]) * geometry::PlanetRadius);
            invD[j] = float(1.0 / dist);
        }
        topo.nbInvDist[i] = invD;
    }
}

} // namespace derivean::planet
