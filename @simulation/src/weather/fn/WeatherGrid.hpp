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

// Gauss–Legendre quadrature areas form contiguous latitude bands in sin(latitude).
inline std::vector<double> weatherBandEdges(const spectral::SpectralBasis& b) {
    std::vector<double> edges(size_t(b.nLat) + 1);
    edges.front() = 1.0;
    for (int j = 0; j < b.nLat; ++j) edges[size_t(j + 1)] = edges[size_t(j)] - b.weight[size_t(j)];
    edges.back() = -1.0;
    return edges;
}

} // namespace derivean::weather
