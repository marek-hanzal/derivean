#include "weather/fn/WeatherTransport.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "weather/fn/WeatherGrid.hpp"

namespace derivean::weather {
namespace {

struct FaceFlux {
    double east{}, south{}; // m²/s, positive towards the named neighbour
};

struct VapourTransportWorkspace {
    int cachedTruncation{-1};
    size_t cachedNLat{0};
    size_t cachedNLon{0};
    std::vector<WeatherRows> cornerRows;
    std::vector<double> corners;
    std::vector<FaceFlux> flux;
    std::vector<double> mass;
    std::vector<double> bandArea;
    std::vector<double> invBandArea;
};

} // namespace

void transportVapourInto(const SpectralAir& air, double seconds, std::vector<double>& water) {
    const auto& b = air.basis;
    const size_t nLat = size_t(b.nLat), nLon = size_t(b.nLon);
    const size_t cells = nLat * nLon;
    if (&water != &air.moisture) water.assign(air.moisture.begin(), air.moisture.end());
    if (seconds <= 0.0 || cells == 0) return;

    static thread_local VapourTransportWorkspace tlsVtWs;
    auto& ws = tlsVtWs;
    const double radians = 2.0 * std::numbers::pi / double(nLon);
    const double stripArea = radians * geometry::PlanetRadius * geometry::PlanetRadius;
    if (ws.cachedTruncation != b.truncation || ws.cachedNLat != nLat || ws.cachedNLon != nLon) {
        ws.cachedTruncation = b.truncation;
        ws.cachedNLat = nLat;
        ws.cachedNLon = nLon;
        const auto edges = weatherBandEdges(b);
        ws.cornerRows.resize(nLat + 1);
        for (size_t j = 0; j <= nLat; ++j)
            ws.cornerRows[j] = weatherRows(b, core::exact::asin(std::clamp(edges[j], -1.0, 1.0)));
        ws.bandArea.resize(nLat);
        ws.invBandArea.resize(nLat);
        for (size_t j = 0; j < nLat; ++j) {
            const double area = b.weight[j] * stripArea;
            ws.bandArea[j] = area;
            ws.invBandArea[j] = 1.0 / area;
        }
    }

    ws.corners.resize((nLat + 1) * nLon);
    const auto index = [nLon](size_t j, size_t i) { return j * nLon + i; };
    const double* __restrict streamPtr = air.stream.data();
    for (size_t j = 0; j <= nLat; ++j) {
        const auto& rows = ws.cornerRows[j];
        const double mean = rows.poleWeight > 0.0 ? weatherRowMean(b, air.stream, rows.north) : 0.0;
        double* __restrict dstRow = ws.corners.data() + j * nLon;
        if (j == 0 || j == nLat) {
            std::fill_n(dstRow, nLon, mean);
        } else {
            const double* __restrict northRow = streamPtr + rows.north * nLon;
            const double* __restrict southRow = streamPtr + rows.south * nLon;
            const double sw = rows.southWeight;
            const double pw = rows.poleWeight;
            for (size_t i = 0; i < nLon; ++i) {
                const size_t w = i > 0 ? i - 1 : nLon - 1;
                const double nVal = 0.5 * (northRow[w] + northRow[i]);
                const double sVal = 0.5 * (southRow[w] + southRow[i]);
                const double v = std::fma(sw, sVal - nVal, nVal);
                dstRow[i] = pw > 0.0 ? std::fma(pw, mean - v, v) : v;
            }
        }
    }

    ws.flux.resize(cells);
    for (size_t j = 0; j < nLat; ++j) {
        const double* __restrict cTop = ws.corners.data() + j * nLon;
        const double* __restrict cBot = ws.corners.data() + (j + 1) * nLon;
        FaceFlux* __restrict fRow = ws.flux.data() + j * nLon;
        for (size_t i = 0; i < nLon; ++i) {
            const size_t east = i + 1 < nLon ? i + 1 : 0;
            // With u = k × ∇ψ the face-integrated rates are differences of the same corner ψ.
            // The four signed fluxes of a cell telescope, so uniform concentration stays uniform.
            fRow[i] = {cBot[east] - cTop[east], cBot[i] - cBot[east]};
        }
    }

    double maxRate = 0.0;
    for (size_t j = 0; j < nLat; ++j) {
        const double invA = ws.invBandArea[j];
        const FaceFlux* __restrict fRow = ws.flux.data() + j * nLon;
        const FaceFlux* __restrict fPrev = j > 0 ? (ws.flux.data() + (j - 1) * nLon) : nullptr;
        for (size_t i = 0; i < nLon; ++i) {
            const auto& f = fRow[i];
            const double west = fRow[i > 0 ? i - 1 : nLon - 1].east;
            const double north = fPrev ? fPrev[i].south : 0.0;
            const double outgoing = std::max(0.0, f.east) + std::max(0.0, -west)
                + std::max(0.0, f.south) + std::max(0.0, -north);
            maxRate = std::max(maxRate, outgoing * invA);
        }
    }
    if (maxRate == 0.0) return;

    // First-order donor flux. Substeps limit the exported fraction even in narrow polar cells.
    // See docs/credits/atmosphere.md#locally-conservative-vapour-transport.
    const size_t steps = size_t(std::max(1.0, std::ceil(seconds * maxRate / 0.8)));
    const double dt = seconds / double(steps);
    ws.mass.resize(cells);
    for (size_t j = 0; j < nLat; ++j) {
        const double area = ws.bandArea[j];
        const size_t row = j * nLon;
        for (size_t i = 0; i < nLon; ++i) ws.mass[row + i] = water[row + i] * area;
    }
    double* __restrict massPtr = ws.mass.data();
    double* __restrict waterPtr = water.data();
    const FaceFlux* __restrict fluxPtr = ws.flux.data();
    for (size_t step = 0; step < steps; ++step) {
        const auto transfer = [&](size_t a, size_t bIdx, double rate) {
            const double moved = dt * rate * waterPtr[rate >= 0.0 ? a : bIdx];
            massPtr[a] -= moved;
            massPtr[bIdx] += moved;
        };
        for (size_t j = 0; j < nLat; ++j) {
            const size_t row = j * nLon;
            const bool hasSouth = (j + 1 < nLat);
            for (size_t i = 0; i < nLon; ++i) {
                const size_t cell = row + i;
                const auto& f = fluxPtr[cell];
                transfer(cell, row + (i + 1 < nLon ? i + 1 : 0), f.east);
                if (hasSouth) transfer(cell, cell + nLon, f.south);
            }
        }
        for (size_t j = 0; j < nLat; ++j) {
            const double invA = ws.invBandArea[j];
            const size_t row = j * nLon;
            for (size_t i = 0; i < nLon; ++i) waterPtr[row + i] = massPtr[row + i] * invA;
        }
    }
}

std::vector<double> transportVapour(const SpectralAir& air, double seconds) {
    std::vector<double> water;
    transportVapourInto(air, seconds, water);
    return water;
}

} // namespace derivean::weather
