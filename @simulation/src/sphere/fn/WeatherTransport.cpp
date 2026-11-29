#include "sphere/fn/WeatherTransport.hpp"
#include "core/fn/Exact.hpp"

#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/WeatherGrid.hpp"

namespace derivean::sim {
namespace {

struct FaceFlux {
    double east{}, south{}; // m²/s, positive towards the named neighbour
};

} // namespace

std::vector<double> transportVapour(const SpectralAir& air, double seconds) {
    const auto& b = air.basis;
    const size_t nLat = size_t(b.nLat), nLon = size_t(b.nLon);
    const size_t cells = nLat * nLon;
    if (seconds <= 0.0) return air.moisture;
    const double radians = 2.0 * std::numbers::pi / double(nLon);
    const double stripArea = radians * PlanetRadius * PlanetRadius;
    const auto edges = weatherBandEdges(b);
    std::vector<double> corners((nLat + 1) * nLon);
    const auto index = [nLon](size_t j, size_t i) { return j * nLon + i; };
    for (size_t j = 0; j <= nLat; ++j) {
        const auto rows = weatherRows(b, exact::asin(std::clamp(edges[j], -1.0, 1.0)));
        const double mean = rows.poleWeight > 0.0 ? weatherRowMean(b, air.stream, rows.north) : 0.0;
        for (size_t i = 0; i < nLon; ++i) {
            // Each pole has one physical position and no flux across its collapsed face.
            corners[index(j, i)] = j == 0 || j == nLat ? mean
                : sampleWeatherGrid(b, air.stream, rows, {(i + nLon - 1) % nLon, i, 0.5}, mean);
        }
    }

    std::vector<FaceFlux> flux(cells);
    for (size_t j = 0; j < nLat; ++j) {
        for (size_t i = 0; i < nLon; ++i) {
            const size_t east = (i + 1) % nLon;
            // With u = k × ∇ψ the face-integrated rates are differences of the same corner ψ.
            // The four signed fluxes of a cell telescope, so uniform concentration stays uniform.
            flux[index(j, i)] = {
                corners[index(j + 1, east)] - corners[index(j, east)],
                corners[index(j + 1, i)] - corners[index(j + 1, east)],
            };
        }
    }

    double maxRate = 0.0;
    for (size_t j = 0; j < nLat; ++j) {
        const double area = b.weight[j] * stripArea;
        for (size_t i = 0; i < nLon; ++i) {
            const auto& f = flux[index(j, i)];
            const double west = flux[index(j, (i + nLon - 1) % nLon)].east;
            const double north = j > 0 ? flux[index(j - 1, i)].south : 0.0;
            const double outgoing = std::max(0.0, f.east) + std::max(0.0, -west)
                + std::max(0.0, f.south) + std::max(0.0, -north);
            maxRate = std::max(maxRate, outgoing / area);
        }
    }
    if (maxRate == 0.0) return air.moisture;

    // First-order donor flux. Substeps limit the exported fraction even in narrow polar cells.
    // See docs/credits/atmosphere.md#locally-conservative-vapour-transport.
    const size_t steps = size_t(std::max(1.0, std::ceil(seconds * maxRate / 0.8)));
    const double dt = seconds / double(steps);
    std::vector<double> water = air.moisture;
    std::vector<double> mass(cells);
    for (size_t step = 0; step < steps; ++step) {
        for (size_t j = 0; j < nLat; ++j) {
            const double area = b.weight[j] * stripArea;
            for (size_t i = 0; i < nLon; ++i) mass[index(j, i)] = water[index(j, i)] * area;
        }
        const auto transfer = [&](size_t a, size_t b, double rate) {
            const double moved = dt * rate * water[rate >= 0.0 ? a : b];
            mass[a] -= moved;
            mass[b] += moved;
        };
        for (size_t j = 0; j < nLat; ++j) {
            for (size_t i = 0; i < nLon; ++i) {
                const size_t cell = index(j, i);
                const auto& f = flux[cell];
                transfer(cell, index(j, (i + 1) % nLon), f.east);
                if (j + 1 < nLat) transfer(cell, index(j + 1, i), f.south);
            }
        }
        for (size_t j = 0; j < nLat; ++j) {
            const double area = b.weight[j] * stripArea;
            for (size_t i = 0; i < nLon; ++i) water[index(j, i)] = mass[index(j, i)] / area;
        }
    }
    return water;
}

} // namespace derivean::sim
