#pragma once

#include "core/fn/Exact.hpp"
#include "weather/type/SpectralAir.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <numeric>

namespace derivean::weather {

struct WeatherRows {
    size_t north, south;
    double southWeight;
    double poleWeight;
};

struct WeatherColumns {
    size_t west, east;
    double eastWeight;
};

inline WeatherRows weatherRows(const spectral::SpectralBasis& b, double lat) {
    if (lat > b.lat.front())
        return {0, 0, 0.0, std::clamp(1.0 - core::exact::cos(lat) / b.cosLat.front(), 0.0, 1.0)};
    const size_t last = size_t(b.nLat - 1);
    if (lat < b.lat.back())
        return {last, last, 0.0, std::clamp(1.0 - core::exact::cos(lat) / b.cosLat.back(), 0.0, 1.0)};
    const auto south = std::lower_bound(b.lat.begin() + 1, b.lat.end(), lat, std::greater<double>{});
    const size_t j = size_t(south - b.lat.begin());
    return {j - 1, j, (b.lat[j - 1] - lat) / (b.lat[j - 1] - b.lat[j]), 0.0};
}

inline WeatherColumns weatherColumns(const spectral::SpectralBasis& b, double lon) {
    constexpr double Circle = 2.0 * std::numbers::pi;
    double wrapped = std::fmod(lon, Circle);
    if (wrapped < 0.0) wrapped += Circle;
    const double x = wrapped * double(b.nLon) / Circle;
    const size_t west = size_t(x) % size_t(b.nLon);
    return {west, (west + 1) % size_t(b.nLon), x - std::floor(x)};
}

inline double weatherRowMean(const spectral::SpectralBasis& b, const std::vector<double>& values, size_t row) {
    const auto first = values.begin() + row * size_t(b.nLon);
    return std::accumulate(first, first + b.nLon, 0.0) / b.nLon;
}

inline double sampleWeatherGrid(const spectral::SpectralBasis& b, const std::vector<double>& values,
                                WeatherRows rows, WeatherColumns columns, double pole) {
    const size_t n = rows.north * size_t(b.nLon), s = rows.south * size_t(b.nLon);
    const double north = std::lerp(values[n + columns.west], values[n + columns.east], columns.eastWeight);
    const double south = std::lerp(values[s + columns.west], values[s + columns.east], columns.eastWeight);
    return std::lerp(std::lerp(north, south, rows.southWeight), pole, rows.poleWeight);
}

inline double sampleWeatherGrid(const spectral::SpectralBasis& b, const std::vector<double>& values,
                                WeatherRows rows, WeatherColumns columns) {
    const double pole = rows.poleWeight > 0.0 ? weatherRowMean(b, values, rows.north) : 0.0;
    return sampleWeatherGrid(b, values, rows, columns, pole);
}

inline WeatherRows weatherRowsHint(const spectral::SpectralBasis& b, double lat, double depZ,
                                   const double* __restrict invDLatBand, int hintJ) {
    if (lat > b.lat.front()) {
        const double cosDepLat = std::sqrt(std::max(0.0, 1.0 - depZ * depZ));
        return {0, 0, 0.0, std::clamp(1.0 - cosDepLat / b.cosLat.front(), 0.0, 1.0)};
    }
    const size_t last = size_t(b.nLat - 1);
    if (lat < b.lat.back()) {
        const double cosDepLat = std::sqrt(std::max(0.0, 1.0 - depZ * depZ));
        return {last, last, 0.0, std::clamp(1.0 - cosDepLat / b.cosLat.back(), 0.0, 1.0)};
    }
    int j = std::clamp(hintJ, 1, b.nLat - 1);
    while (j < b.nLat - 1 && b.lat[size_t(j)] > lat) ++j;
    while (j > 1 && b.lat[size_t(j - 1)] < lat) --j;
    const size_t sj = size_t(j);
    return {sj - 1, sj, (b.lat[sj - 1] - lat) * invDLatBand[sj], 0.0};
}

inline WeatherColumns weatherColumnsFromIndex(size_t nLon, double x) {
    const double nLonD = double(nLon);
    if (x < 0.0) {
        x += nLonD;
        if (x < 0.0) {
            x = std::fmod(x, nLonD);
            if (x < 0.0) x += nLonD;
        }
        if (x >= nLonD) x = 0.0;
    } else if (x >= nLonD) {
        x -= nLonD;
        if (x >= nLonD) x = std::fmod(x, nLonD);
        if (x >= nLonD) x = 0.0;
    }
    size_t west = size_t(x);
    if (west >= nLon) {
        west = 0;
        x = 0.0;
    }
    const size_t east = west + 1 < nLon ? west + 1 : 0;
    return {west, east, x - double(west)};
}

struct WeatherStencil {
    size_t nw, ne, sw, se;
    double wNW, wNE, wSW, wSE;
    double poleWeight;
    bool northPole;
};

inline WeatherStencil makeWeatherStencil(size_t nLon, WeatherRows rows, WeatherColumns cols) {
    const size_t n = rows.north * nLon, s = rows.south * nLon;
    const double ew = cols.eastWeight, ww = 1.0 - ew;
    if (rows.poleWeight > 0.0) {
        const double keep = 1.0 - rows.poleWeight;
        return {n + cols.west, n + cols.east, n + cols.west, n + cols.east,
                keep * ww, keep * ew, 0.0, 0.0, rows.poleWeight, rows.north == 0};
    }
    const double sw = rows.southWeight, nw = 1.0 - sw;
    return {n + cols.west, n + cols.east, s + cols.west, s + cols.east,
            nw * ww, nw * ew, sw * ww, sw * ew, 0.0, false};
}

inline double sampleWeatherStencil(const double* __restrict values, const WeatherStencil& st,
                                   double northPoleMean, double southPoleMean) {
    const double v = std::fma(st.wNW, values[st.nw],
                     std::fma(st.wNE, values[st.ne],
                     std::fma(st.wSW, values[st.sw], st.wSE * values[st.se])));
    return st.poleWeight > 0.0 ? std::fma(st.poleWeight, st.northPole ? northPoleMean : southPoleMean, v) : v;
}

// Gauss–Legendre quadrature areas form contiguous latitude bands in sin(latitude).
inline std::vector<double> weatherBandEdges(const spectral::SpectralBasis& b) {
    std::vector<double> edges(size_t(b.nLat) + 1);
    edges.front() = 1.0;
    for (int j = 0; j < b.nLat; ++j) edges[size_t(j + 1)] = edges[size_t(j)] - b.weight[size_t(j)];
    edges.back() = -1.0;
    return edges;
}

} // namespace derivean::weather
