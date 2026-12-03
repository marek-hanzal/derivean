#include "mantle/fn/MantleInternal.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::mantle {

MantleInterpolation mantleInterpolationLatLon(const spectral::SpectralBasis& b, double lat, double lon) {
    const int nLat = b.nLat, nLon = b.nLon;
    double l = std::fmod(lon, 2.0 * std::numbers::pi);
    if (l < 0.0) l += 2.0 * std::numbers::pi;
    const double fi = l / (2.0 * std::numbers::pi) * double(nLon);
    const int i0 = int(std::floor(fi)) % nLon;
    const int i1 = (i0 + 1) % nLon;
    const double wi = fi - std::floor(fi);

    int j0 = 0;
    while (j0 + 1 < nLat && b.lat[size_t(j0 + 1)] > lat) ++j0;
    const int j1 = std::min(j0 + 1, nLat - 1);
    const double dLat = b.lat[size_t(j0)] - b.lat[size_t(j1)];
    const double wj = dLat > 1e-12 ? std::clamp((b.lat[size_t(j0)] - lat) / dLat, 0.0, 1.0) : 0.0;
    return {{j0 * nLon + i0, j0 * nLon + i1, j1 * nLon + i0, j1 * nLon + i1}, wi, wj};
}

geometry::Vec3 nodeVelocityEcef(const spectral::SpectralBasis& b, std::span<const double> eastField,
                                std::span<const double> northField, int idx) {
    const int j = idx / b.nLon;
    const int i = idx - j * b.nLon;
    const double sinLat = b.mu[size_t(j)], cosLat = b.cosLat[size_t(j)];
    const double sinLon = b.sinLon[size_t(i)], cosLon = b.cosLon[size_t(i)];
    const geometry::Vec3 east{-sinLon, cosLon, 0.0};
    const geometry::Vec3 north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
    return east * eastField[size_t(idx)] + north * northField[size_t(idx)];
}

MantleSampleCache prepareMantleSampleCache(const MantleState& m) {
    MantleSampleCache cache;
    const spectral::SpectralBasis& b = m.spectralBasis();
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);
    cache.velEcef.resize(total);
    for (int j = 0; j < nLat; ++j) {
        const double sinLat = b.mu[size_t(j)], cosLat = b.cosLat[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            const double sinLon = b.sinLon[size_t(i)], cosLon = b.cosLon[size_t(i)];
            const geometry::Vec3 east{-sinLon, cosLon, 0.0};
            const geometry::Vec3 north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
            cache.velEcef[idx] = east * m.velEast[idx] + north * m.velNorth[idx];
        }
    }
    const double invLon = nLon > 0 ? 1.0 / double(nLon) : 0.0;
    const int southBase = (nLat - 1) * nLon;
    for (int i = 0; i < nLon; ++i) {
        cache.northTemp += m.temp[size_t(i)];
        cache.northDiv += m.divergence[size_t(i)];
        cache.northVel = cache.northVel + cache.velEcef[size_t(i)];
        cache.southTemp += m.temp[size_t(southBase + i)];
        cache.southDiv += m.divergence[size_t(southBase + i)];
        cache.southVel = cache.southVel + cache.velEcef[size_t(southBase + i)];
    }
    cache.northTemp *= invLon; cache.northDiv *= invLon; cache.northVel = cache.northVel * invLon;
    cache.southTemp *= invLon; cache.southDiv *= invLon; cache.southVel = cache.southVel * invLon;
    return cache;
}

MantleInterpolation mantleInterpolation(const spectral::SpectralBasis& b, geometry::Vec3 unitDir) {
    const geometry::Vec3 u = normalized(unitDir);
    const double lat = core::exact::asin(std::clamp(u.z, -1.0, 1.0));
    const double lon = core::exact::atan2(u.y, u.x);
    return mantleInterpolationLatLon(b, lat, lon);
}

double interpolateMantle(const MantleInterpolation& sample, std::span<const double> field) {
    const auto [a, b, c, d] = sample.nodes;
    const double x = sample.longitude, y = sample.latitude;
    const double north = field[size_t(a)] * (1.0 - x) + field[size_t(b)] * x;
    const double south = field[size_t(c)] * (1.0 - x) + field[size_t(d)] * x;
    return north * (1.0 - y) + south * y;
}

MantleSample sampleMantleAt(const MantleState& m, geometry::Vec3 unitDir, const MantleInterpolation& sample,
                            const MantleSampleCache& cache) {
    const geometry::Vec3 u = normalized(unitDir);
    const spectral::SpectralBasis& b = m.spectralBasis();
    const auto [na, nb, nc, nd] = sample.nodes;
    const double x = sample.longitude, y = sample.latitude;
    geometry::Vec3 vel3 = (cache.velEcef[size_t(na)] * (1.0 - x) + cache.velEcef[size_t(nb)] * x) * (1.0 - y)
                        + (cache.velEcef[size_t(nc)] * (1.0 - x) + cache.velEcef[size_t(nd)] * x) * y;
    double temp = interpolateMantle(sample, m.temp);
    double div = interpolateMantle(sample, m.divergence);

    if (!b.mu.empty() && (u.z > b.mu.front() || u.z < b.mu.back())) {
        const bool north = u.z > 0.0;
        const double cosRing = b.cosLat[size_t(north ? 0 : b.nLat - 1)];
        const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
        const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
        if (poleWeight > 0.0) {
            temp = std::lerp(temp, north ? cache.northTemp : cache.southTemp, poleWeight);
            div = std::lerp(div, north ? cache.northDiv : cache.southDiv, poleWeight);
            vel3 = vel3 * (1.0 - poleWeight) + (north ? cache.northVel : cache.southVel) * poleWeight;
        }
    }
    return {temp, vel3 - u * dot(vel3, u), div};
}

MantleSample sampleMantleAt(const MantleState& m, geometry::Vec3 unitDir, const MantleInterpolation& sample) {
    const geometry::Vec3 u = normalized(unitDir);
    const spectral::SpectralBasis& b = m.spectralBasis();
    const auto [na, nb, nc, nd] = sample.nodes;
    const double x = sample.longitude, y = sample.latitude;
    const geometry::Vec3 va = nodeVelocityEcef(b, m.velEast, m.velNorth, na);
    const geometry::Vec3 vb = nodeVelocityEcef(b, m.velEast, m.velNorth, nb);
    const geometry::Vec3 vc = nodeVelocityEcef(b, m.velEast, m.velNorth, nc);
    const geometry::Vec3 vd = nodeVelocityEcef(b, m.velEast, m.velNorth, nd);
    geometry::Vec3 vel3 = (va * (1.0 - x) + vb * x) * (1.0 - y) + (vc * (1.0 - x) + vd * x) * y;
    double temp = interpolateMantle(sample, m.temp);
    double div = interpolateMantle(sample, m.divergence);

    if (!b.mu.empty() && (u.z > b.mu.front() || u.z < b.mu.back())) {
        const int ring = u.z > 0.0 ? 0 : b.nLat - 1;
        const double cosRing = b.cosLat[size_t(ring)];
        const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
        const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
        if (poleWeight > 0.0) {
            double ringTemp = 0.0, ringDiv = 0.0;
            geometry::Vec3 ringVel{};
            const int base = ring * b.nLon;
            for (int i = 0; i < b.nLon; ++i) {
                const int idx = base + i;
                ringTemp += m.temp[size_t(idx)];
                ringDiv += m.divergence[size_t(idx)];
                ringVel = ringVel + nodeVelocityEcef(b, m.velEast, m.velNorth, idx);
            }
            const double invLon = 1.0 / double(b.nLon);
            temp = std::lerp(temp, ringTemp * invLon, poleWeight);
            div = std::lerp(div, ringDiv * invLon, poleWeight);
            vel3 = vel3 * (1.0 - poleWeight) + ringVel * (poleWeight * invLon);
        }
    }
    return {temp, vel3 - u * dot(vel3, u), div};
}

MantleSample sampleMantleAt(const MantleState& m, geometry::Vec3 unitDir) {
    return sampleMantleAt(m, unitDir, mantleInterpolation(m.spectralBasis(), unitDir));
}

} // namespace derivean::mantle
