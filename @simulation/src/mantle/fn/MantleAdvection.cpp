#include "mantle/fn/MantleInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "petrology/constant/Silicate.hpp"
#include "spectral/fn/SpectralBasis.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::mantle {
namespace {

geometry::Vec3 sampleCachedVelocityEcef(const spectral::SpectralBasis& b, std::span<const geometry::Vec3> velEcef,
                                        geometry::Vec3 northPoleVel, geometry::Vec3 southPoleVel, geometry::Vec3 unitDir) {
    const geometry::Vec3 u = normalized(unitDir);
    const MantleInterpolation sample = mantleInterpolation(b, u);
    const auto [na, nb, nc, nd] = sample.nodes;
    const double x = sample.longitude, y = sample.latitude;
    geometry::Vec3 vel3 = (velEcef[size_t(na)] * (1.0 - x) + velEcef[size_t(nb)] * x) * (1.0 - y)
                        + (velEcef[size_t(nc)] * (1.0 - x) + velEcef[size_t(nd)] * x) * y;
    if (!b.mu.empty() && (u.z > b.mu.front() || u.z < b.mu.back())) {
        const bool north = u.z > 0.0;
        const double cosRing = b.cosLat[size_t(north ? 0 : b.nLat - 1)];
        const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
        const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
        if (poleWeight > 0.0)
            vel3 = vel3 * (1.0 - poleWeight) + (north ? northPoleVel : southPoleVel) * poleWeight;
    }
    return vel3 - u * dot(vel3, u);
}

// Bermejo & Staniforth (1992) quasi-monotone transpolar bicubic Lagrange interpolation.
double interpolateMantleCubic(const spectral::SpectralBasis& b, double lat, double lon, std::span<const double> field) {
    const int nLat = b.nLat, nLon = b.nLon;
    double l = std::fmod(lon, 2.0 * std::numbers::pi);
    if (l < 0.0) l += 2.0 * std::numbers::pi;
    const double fi = l / (2.0 * std::numbers::pi) * double(nLon);
    const int i1 = int(std::floor(fi)) % nLon;
    const double t = fi - std::floor(fi);
    const std::array<int, 4> cols{(i1 + nLon - 1) % nLon, i1, (i1 + 1) % nLon, (i1 + 2) % nLon};
    const std::array<double, 4> uW{
        -t * (t - 1.0) * (t - 2.0) / 6.0,
        (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0,
        -(t + 1.0) * t * (t - 2.0) / 2.0,
        (t + 1.0) * t * (t - 1.0) / 6.0,
    };

    int j1 = -1;
    if (lat <= b.lat[size_t(nLat - 1)]) j1 = nLat - 1;
    else if (lat < b.lat[0]) {
        // b.lat is strictly descending: find largest j1 in [0, nLat-2] with b.lat[j1] > lat >= b.lat[j1+1].
        int lo = 0, hi = nLat - 2;
        while (lo < hi) {
            const int mid = (lo + hi + 1) >> 1;
            if (b.lat[size_t(mid)] > lat) lo = mid;
            else hi = mid - 1;
        }
        j1 = lo;
    }

    const int halfLon = nLon / 2;
    const auto rowInfo = [&](int r, double& yOut, int& colShiftOut) -> int {
        if (r < 0) {
            const int rr = -1 - r;
            yOut = std::numbers::pi - b.lat[size_t(rr)];
            colShiftOut = halfLon;
            return rr;
        }
        if (r >= nLat) {
            const int rr = 2 * nLat - 1 - r;
            yOut = -std::numbers::pi - b.lat[size_t(rr)];
            colShiftOut = halfLon;
            return rr;
        }
        yOut = b.lat[size_t(r)];
        colShiftOut = 0;
        return r;
    };

    std::array<double, 4> yRow{};
    std::array<int, 4> physRow{}, shiftRow{};
    for (int k = 0; k < 4; ++k)
        physRow[size_t(k)] = rowInfo(j1 - 1 + k, yRow[size_t(k)], shiftRow[size_t(k)]);

    std::array<double, 4> vW{};
    for (int k = 0; k < 4; ++k) {
        double num = 1.0, den = 1.0;
        for (int m = 0; m < 4; ++m) {
            if (m == k) continue;
            num *= lat - yRow[size_t(m)];
            den *= yRow[size_t(k)] - yRow[size_t(m)];
        }
        vW[size_t(k)] = den != 0.0 ? num / den : 0.0;
    }

    double cubic = 0.0;
    for (int k = 0; k < 4; ++k) {
        double rowVal = 0.0;
        const int base = physRow[size_t(k)] * nLon;
        const int sh = shiftRow[size_t(k)];
        for (int c = 0; c < 4; ++c)
            rowVal += uW[size_t(c)] * field[size_t(base + (cols[size_t(c)] + sh) % nLon)];
        cubic += vW[size_t(k)] * rowVal;
    }

    double min4 = 0.0, max4 = 0.0;
    bool first = true;
    for (int r = 1; r <= 2; ++r) {
        const int base = physRow[size_t(r)] * nLon;
        const int sh = shiftRow[size_t(r)];
        for (int c = 1; c <= 2; ++c) {
            const double val = field[size_t(base + (cols[size_t(c)] + sh) % nLon)];
            if (first) { min4 = max4 = val; first = false; }
            else { min4 = std::min(min4, val); max4 = std::max(max4, val); }
        }
    }
    return std::clamp(cubic, min4, max4);
}

} // namespace

bool advectMantleTemperature(const MantleState& m, const std::vector<double>& slabCooling,
                             double dtYears, std::span<const double> plateVelEast,
                             std::span<const double> plateVelNorth,
                             std::vector<double>& nextTemp,
                             spectral::SpectralWorkspace* ws, core::Workers* workers) {
    const spectral::SpectralBasis& b = m.spectralBasis();
    const int nLat = b.nLat, nLon = b.nLon;
    const size_t total = size_t(nLat) * size_t(nLon);
    struct AdvectionScratch {
        std::vector<double> torEast, torNorth;
        std::vector<geometry::Vec3> torEcef;
    };
    static thread_local AdvectionScratch scratch;

    const bool hasPlateInput = plateVelEast.size() == total && plateVelNorth.size() == total
        && (std::any_of(plateVelEast.begin(), plateVelEast.end(), [](double v) { return v != 0.0; })
            || std::any_of(plateVelNorth.begin(), plateVelNorth.end(), [](double v) { return v != 0.0; }));
    auto& torEast = scratch.torEast;
    auto& torNorth = scratch.torNorth;
    auto& torEcef = scratch.torEcef;
    geometry::Vec3 torNorthPole{}, torSouthPole{};
    bool hasToroidalPlate = false;
    if (hasPlateInput) {
        spectral::helmholtzToroidal(b, plateVelEast, plateVelNorth, torEast, torNorth, ws);
        hasToroidalPlate = std::any_of(torEast.begin(), torEast.end(), [](double v) { return v != 0.0; })
                        || std::any_of(torNorth.begin(), torNorth.end(), [](double v) { return v != 0.0; });
        if (hasToroidalPlate) {
            torEcef.resize(total);
            for (int j = 0; j < nLat; ++j) {
                const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
                for (int i = 0; i < nLon; ++i) {
                    const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
                    const double sinP = b.sinLon[size_t(i)], cosP = b.cosLon[size_t(i)];
                    const geometry::Vec3 east{-sinP, cosP, 0.0};
                    const geometry::Vec3 north{-sinL * cosP, -sinL * sinP, cosL};
                    torEcef[idx] = east * torEast[idx] + north * torNorth[idx];
                }
            }
            const double invLon = 1.0 / double(nLon);
            const int southBase = (nLat - 1) * nLon;
            for (int i = 0; i < nLon; ++i) {
                torNorthPole = torNorthPole + torEcef[size_t(i)];
                torSouthPole = torSouthPole + torEcef[size_t(southBase + i)];
            }
            torNorthPole = torNorthPole * invLon;
            torSouthPole = torSouthPole * invLon;
        }
    }

    nextTemp.resize(total);
    constexpr double heatCapacity = petrology::MantleDensity * petrology::SilicateHeatCapacity * MantleBlanketingDepthM;
    const double slabScale = dtYears * astronomy::JulianYear / heatCapacity;
    const auto advectRows = [&](int jBegin, int jEnd) {
        for (int j = jBegin; j < jEnd; ++j) {
            const double sinL = b.mu[size_t(j)], cosL = b.cosLat[size_t(j)];
            for (int i = 0; i < nLon; ++i) {
                const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
                double theta = m.temp[idx];
                if (hasToroidalPlate) {
                    const double sinP = b.sinLon[size_t(i)], cosP = b.cosLon[size_t(i)];
                    const geometry::Vec3 pos{cosL * cosP, cosL * sinP, sinL};
                    const geometry::Vec3 vel0 = torEcef[idx] * 0.5;
                    const geometry::Vec3 midPos = normalized(pos - vel0 * (0.5 * dtYears / geometry::PlanetRadius));
                    const geometry::Vec3 velMid = sampleCachedVelocityEcef(b, torEcef, torNorthPole, torSouthPole, midPos) * 0.5;
                    const geometry::Vec3 dep = normalized(pos - velMid * (dtYears / geometry::PlanetRadius));
                    const double dLat = core::approx::asin(std::clamp(dep.z, -1.0, 1.0));
                    const double dLon = core::approx::atan2(dep.y, dep.x);
                    theta = interpolateMantleCubic(b, dLat, dLon, m.temp);
                }
                const double slab = idx < slabCooling.size() ? slabCooling[idx] : 0.0;
                nextTemp[idx] = theta - slab * slabScale;
            }
        }
    };
    if (workers && hasToroidalPlate && nLat >= 16) workers->parallelFor(nLat, advectRows, 4);
    else advectRows(0, nLat);
    return hasToroidalPlate;
}

} // namespace derivean::mantle
