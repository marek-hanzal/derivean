#include "landform/fn/LandformCoastline.hpp"

#include "grid/type/DetailGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::landform {
namespace {

struct CoastalScratch {
    std::vector<std::array<double, 4>> h, base, cap, trial, proposal, best, cand;
    std::vector<double> z0, area;
    std::vector<uint8_t> movable, oceanConn, seed, wet, reached, isWet, connWet;
    std::vector<size_t> q;
};
CoastalScratch& coastalScratch() { static thread_local CoastalScratch tls; return tls; }
const LandformColumn& columnFor(std::span<const LandformColumn> cols, size_t idx, int32_t v, size_t nVerts) {
    return cols[cols.size() == nVerts ? size_t(v) : idx];
}
double sum4(const std::array<double, 4>& h) { return h[0] + h[1] + h[2] + h[3]; }
double sum4(const LandformLayers& h) { return double(h[0]) + double(h[1]) + double(h[2]) + double(h[3]); }

void balanceLayers(std::span<std::array<double, 4>> h, std::span<const std::array<double, 4>> base,
                   std::span<const double> area, std::span<const uint8_t> movable,
                   double guard, const std::array<double, 4>& targetNet) {
    const size_t m = h.size();
    double moveArea = 0.0;
    std::array<double, 4> pos{}, neg{};
    for (size_t k = 0; k < m; ++k) {
        if (!movable[k]) { h[k] = {}; continue; }
        moveArea += area[k];
        for (size_t l = 0; l < 4; ++l) {
            h[k][l] = std::max(h[k][l], -base[k][l] * guard);
            const double vol = h[k][l] * area[k];
            pos[l] += std::max(0.0, vol);
            neg[l] += std::max(0.0, -vol);
        }
    }
    if (!(moveArea > 0.0)) return;
    for (size_t l = 0; l < 4; ++l) {
        const double t = targetNet[l], net = pos[l] - neg[l];
        if (std::abs(net - t) <= 8.0 * std::numeric_limits<float>::epsilon() * (pos[l] + neg[l] + std::abs(t))) continue;
        if (net > t && pos[l] > 0.0) {
            const double s = std::clamp((t + neg[l]) / pos[l], 0.0, 1.0);
            for (size_t k = 0; k < m; ++k) if (movable[k] && h[k][l] > 0.0) h[k][l] *= s;
        } else if (net < t && pos[l] >= t && neg[l] > 0.0) {
            const double s = std::clamp((pos[l] - t) / neg[l], 0.0, 1.0);
            for (size_t k = 0; k < m; ++k) if (movable[k] && h[k][l] < 0.0) h[k][l] *= s;
        } else if (net < t) {
            for (size_t k = 0; k < m; ++k) if (movable[k] && h[k][l] < 0.0) h[k][l] = 0.0;
            const double shift = (t - pos[l]) / moveArea;
            for (size_t k = 0; k < m; ++k) if (movable[k]) h[k][l] += shift;
        }
    }
}

void findOceanSeeds(const grid::DetailGrid& detail, std::span<const int32_t> verts,
                    std::span<const LandformColumn> cols, double seaLevel,
                    std::span<const uint8_t> coarseOceanWet, std::vector<uint8_t>& seed) {
    const size_t m = verts.size(), nVerts = detail.centre.size();
    const bool globalCols = cols.size() == nVerts;
    seed.assign(m, 0);
    for (size_t k = 0; k < m; ++k) {
        const int32_t v = verts[k];
        const auto& col = columnFor(cols, k, v, nVerts);
        if (isMarineWetVertex(col, double(col.ground), seaLevel)) { seed[k] = 1; continue; }
        for (int32_t nb : detail.neighbors[size_t(v)]) {
            if (nb < 0) continue;
            const bool nbGlobal = globalCols && cols[size_t(nb)].oceanConnected && cols[size_t(nb)].submerged
                && std::abs(double(cols[size_t(nb)].head) - seaLevel) <= 1.0;
            const int32_t nbOwner = detail.anchors[size_t(nb)].owner;
            const bool nbCoarse = !coarseOceanWet.empty() && nbOwner >= 0 && size_t(nbOwner) < coarseOceanWet.size() && coarseOceanWet[size_t(nbOwner)] != 0;
            if (nbGlobal || nbCoarse) { seed[k] = 1; break; }
        }
    }
}

bool bfsAllConnected(const grid::DetailGrid& detail, std::span<const int32_t> verts,
                     std::span<const uint8_t> seed, std::span<const uint8_t> wet,
                     std::vector<uint8_t>& reached, std::vector<size_t>& q) {
    const size_t m = verts.size();
    reached.assign(m, 0);
    q.clear();
    for (size_t k = 0; k < m; ++k) if (seed[k] && wet[k]) { reached[k] = 1; q.push_back(k); }
    for (size_t head = 0; head < q.size(); ++head)
        for (int32_t nb : detail.neighbors[size_t(verts[q[head]])])
            for (size_t j = 0; nb >= 0 && j < m; ++j)
                if (!reached[j] && wet[j] && verts[j] == nb) { reached[j] = 1; q.push_back(j); break; }
    for (size_t k = 0; k < m; ++k) if (wet[k] && !reached[k]) return false;
    return true;
}

bool solveWetDryTransfer(const grid::DetailGrid& detail, std::span<const int32_t> verts,
                         std::span<const uint8_t> seed, std::vector<std::array<double, 4>>& st,
                         std::span<const std::array<double, 4>> base, std::span<const double> z0,
                         std::span<const double> area, std::span<const uint8_t> movable,
                         double seaLevel, double vAlloc, double guard, double tol, CoastalScratch& sc) {
    const size_t m = st.size();
    const auto waterVol = [&](const std::vector<std::array<double, 4>>& s) {
        double vol = 0.0;
        for (size_t k = 0; k < m; ++k) if (movable[k] && sc.oceanConn[k] && z0[k] + sum4(s[k]) < seaLevel) vol += area[k] * (seaLevel - (z0[k] + sum4(s[k])));
        return vol;
    };
    const auto checkConn = [&](const std::vector<std::array<double, 4>>& s) {
        sc.connWet.resize(m);
        for (size_t k = 0; k < m; ++k) sc.connWet[k] = (movable[k] && sc.oceanConn[k] && z0[k] + double(float(s[k][0])) + double(float(s[k][1])) + double(float(s[k][2])) + double(float(s[k][3])) < seaLevel) ? 1 : 0;
        return bfsAllConnected(detail, verts, seed, sc.connWet, sc.reached, sc.q);
    };
    const double vCur = waterVol(st);
    const double floatTol = 16.0 * std::numeric_limits<float>::epsilon() * std::max({1.0, vAlloc, vCur});
    if (std::abs(vCur - vAlloc) <= std::max(tol, floatTol)) return checkConn(st);
    double areaW = 0.0, areaD = 0.0;
    sc.isWet.assign(m, 0);
    for (size_t k = 0; k < m; ++k) if (movable[k]) {
        if (sc.oceanConn[k] && z0[k] + sum4(st[k]) < seaLevel) { sc.isWet[k] = 1; areaW += area[k]; } else areaD += area[k];
    }
    if (!(areaW > 0.0 && areaD > 0.0)) return false;
    const bool tooWet = vCur > vAlloc;
    sc.cap.assign(m, std::array<double, 4>{});
    double totalCap = 0.0;
    for (size_t k = 0; k < m; ++k) {
        if (!movable[k] || (tooWet ? sc.isWet[k] : !sc.isWet[k])) continue;
        double avail = 0.0;
        for (size_t l = 0; l < 4; ++l) avail += std::max(0.0, base[k][l] * guard + st[k][l]);
        const double maxDrop = tooWet ? std::min(std::max(0.0, (z0[k] + sum4(st[k]) - seaLevel) * guard), avail) : avail;
        if (!(maxDrop > 0.0 && avail > 0.0)) continue;
        const double r = maxDrop / avail;
        for (size_t l = 0; l < 4; ++l) sc.cap[k][l] = std::max(0.0, base[k][l] * guard + st[k][l]) * r;
        totalCap += area[k] * maxDrop;
    }
    if (!(totalCap > 0.0)) return false;
    const auto eval = [&](double frac, std::vector<std::array<double, 4>>& out) {
        out = st; std::array<double, 4> taken{};
        for (size_t k = 0; k < m; ++k) if (movable[k] && !(tooWet ? sc.isWet[k] : !sc.isWet[k]))
            for (size_t l = 0; l < 4; ++l) { const double d = frac * sc.cap[k][l]; out[k][l] -= d; taken[l] += d * area[k]; }
        const double recvA = tooWet ? areaW : areaD;
        for (size_t k = 0; k < m; ++k) if (movable[k] && (tooWet ? sc.isWet[k] : !sc.isWet[k]))
            for (size_t l = 0; l < 4; ++l) out[k][l] += taken[l] / recvA;
        return waterVol(out);
    };
    if (tooWet ? (eval(1.0, sc.trial) > vAlloc + tol) : (eval(1.0, sc.trial) < vAlloc - tol)) return false;
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 48; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (tooWet ? (eval(mid, sc.trial) > vAlloc) : (eval(mid, sc.trial) < vAlloc)) lo = mid; else hi = mid;
    }
    eval(tooWet && vAlloc == 0.0 ? hi : 0.5 * (lo + hi), sc.trial);
    if (std::abs(waterVol(sc.trial) - vAlloc) > tol * 16.0 || !checkConn(sc.trial)) return false;
    st = sc.trial;
    return true;
}

} // namespace

double volumetricMarineWaterM3(const grid::DetailGrid& detail, std::span<const int32_t> vertices,
                               std::span<const LandformColumn> columns, std::span<const LandformLayers> relief, double seaLevel) {
    if (seaLevel == ocean::DryWaterLevel) return 0.0;
    const size_t nVerts = detail.centre.size();
    double vol = 0.0;
    for (size_t k = 0; k < vertices.size(); ++k) {
        const auto& col = columnFor(columns, k, vertices[k], nVerts);
        const double z = double(col.ground) + sum4(relief[size_t(vertices[k])]);
        if (isMarineWetVertex(col, z, seaLevel)) vol += detail.area[size_t(vertices[k])] * (seaLevel - z);
    }
    return vol;
}

bool marineSubmergedConnected(const grid::DetailGrid& detail, std::span<const int32_t> vertices,
                              std::span<const LandformColumn> columns, std::span<const LandformLayers> relief,
                              double seaLevel, std::span<const uint8_t> coarseOceanWet) {
    if (seaLevel == ocean::DryWaterLevel) return true;
    const size_t m = vertices.size(), nVerts = detail.centre.size();
    auto& sc = coastalScratch();
    findOceanSeeds(detail, vertices, columns, seaLevel, coarseOceanWet, sc.seed);
    sc.wet.resize(m);
    for (size_t k = 0; k < m; ++k) {
        const auto& col = columnFor(columns, k, vertices[k], nVerts);
        sc.wet[k] = isMarineWetVertex(col, double(col.ground) + sum4(relief[size_t(vertices[k])]), seaLevel) ? 1 : 0;
    }
    return bfsAllConnected(detail, vertices, sc.seed, sc.wet, sc.reached, sc.q);
}

void projectCoastalVolumetricEquilibrium(const grid::DetailGrid& detail, int owner, double seaLevel,
                                         std::span<const LandformColumn> columns, std::span<LandformLayers> relief,
                                         const std::array<double, 4>& targetNetBulkM3,
                                         std::span<const uint8_t> coarseOceanWet, double allocatedMarineM3) {
    const auto verts = ownedVertices(detail, owner);
    const size_t m = verts.size();
    if (m == 0 || seaLevel == ocean::DryWaterLevel) return;
    const size_t nVerts = detail.centre.size();
    const double guard = detail.layerGuard * LayerFloatGuard;
    auto& sc = coastalScratch();
    sc.h.resize(m); sc.base.resize(m); sc.z0.resize(m); sc.area.resize(m);
    sc.movable.assign(m, 0); sc.oceanConn.assign(m, 0); sc.wet.assign(m, 0);
    double vPre = 0.0, nonMovableWet = 0.0, vOwnerAlloc = -1.0, moveArea = 0.0;
    for (size_t k = 0; k < m; ++k) {
        const int32_t v = verts[k]; const auto& col = columnFor(columns, k, v, nVerts);
        sc.z0[k] = double(col.ground); sc.area[k] = detail.area[size_t(v)]; sc.oceanConn[k] = col.oceanConnected ? 1 : 0;
        if (vOwnerAlloc < 0.0 && col.allocatedMarineM3 >= 0.0) vOwnerAlloc = col.allocatedMarineM3;
        for (size_t l = 0; l < 4; ++l) { sc.base[k][l] = double(col.base[l]); sc.h[k][l] = double(relief[size_t(v)][l]); }
        sc.movable[k] = (col.solid && (col.stableBasin || col.coastalMarine)) ? 1 : 0;
        const double w0 = (sc.oceanConn[k] && sc.z0[k] < seaLevel) ? sc.area[k] * (seaLevel - sc.z0[k]) : 0.0;
        if (sc.movable[k]) { moveArea += sc.area[k]; vPre += w0; } else { nonMovableWet += w0; sc.h[k] = {}; }
    }
    if (!(moveArea > 0.0)) return;
    const double rawAlloc = allocatedMarineM3 >= 0.0 ? allocatedMarineM3 : vOwnerAlloc;
    const double vAlloc = rawAlloc >= 0.0 ? std::max(0.0, rawAlloc - nonMovableWet) : vPre;
    findOceanSeeds(detail, verts, columns, seaLevel, coarseOceanWet, sc.seed);
    const auto fixConnectivity = [&](std::vector<std::array<double, 4>>& st) {
        balanceLayers(st, sc.base, sc.area, sc.movable, guard, targetNetBulkM3);
        const size_t maxIter = std::max<size_t>(4, m);
        for (size_t iter = 0; iter < maxIter; ++iter) {
            for (size_t k = 0; k < m; ++k) sc.wet[k] = (sc.movable[k] && sc.oceanConn[k] && sc.z0[k] + sum4(st[k]) < seaLevel) ? 1 : 0;
            if (bfsAllConnected(detail, verts, sc.seed, sc.wet, sc.reached, sc.q)) break;
            for (size_t k = 0; k < m; ++k) {
                if (!sc.wet[k] || sc.reached[k]) continue;
                double negSum = 0.0;
                for (size_t l = 0; l < 4; ++l) if (st[k][l] < 0.0) negSum -= st[k][l];
                const double s = negSum > 0.0 ? std::clamp(std::max(0.0, (sc.z0[k] - seaLevel) * guard) / negSum, 0.0, 1.0) : 0.0;
                for (size_t l = 0; l < 4; ++l) if (st[k][l] < 0.0) st[k][l] *= s;
            }
            balanceLayers(st, sc.base, sc.area, sc.movable, guard, targetNetBulkM3);
        }
    };
    const double tol = 1e-11 * std::max({1.0, vAlloc, moveArea});
    fixConnectivity(sc.h);
    if (!solveWetDryTransfer(detail, verts, sc.seed, sc.h, sc.base, sc.z0, sc.area, sc.movable, seaLevel, vAlloc, guard, tol, sc)) {
        sc.proposal = sc.h; double lo = 0.0, hi = 1.0;
        sc.best.assign(m, std::array<double, 4>{});
        balanceLayers(sc.best, sc.base, sc.area, sc.movable, guard, targetNetBulkM3);
        solveWetDryTransfer(detail, verts, sc.seed, sc.best, sc.base, sc.z0, sc.area, sc.movable, seaLevel, vAlloc, guard, tol, sc);
        for (int it = 0; it < 24; ++it) {
            const double mid = 0.5 * (lo + hi); sc.cand = sc.proposal;
            for (size_t k = 0; k < m; ++k) for (size_t l = 0; l < 4; ++l) sc.cand[k][l] *= mid;
            fixConnectivity(sc.cand);
            if (solveWetDryTransfer(detail, verts, sc.seed, sc.cand, sc.base, sc.z0, sc.area, sc.movable, seaLevel, vAlloc, guard, tol, sc)) { sc.best = sc.cand; lo = mid; }
            else hi = mid;
        }
        sc.h = sc.best;
    }
    for (size_t k = 0; k < m; ++k) for (size_t l = 0; l < 4; ++l) relief[size_t(verts[k])][l] = float(sc.h[k][l]);
}

} // namespace derivean::landform
