#include "atmosphere/fn/SphereSun.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Sky.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace derivean::sim {

void fillSphereSun(SphereSun& sun, const SphereGrid& grid, const Sky& sky) {
    const size_t cells = size_t(grid.cells);
    sun.declination = sunDeclination(sky);
    sun.irradiance = irradiance(sky);
    sun.daily.resize(cells);
    sun.hour.resize(cells);
    sun.noon.resize(cells);
    const double sinDeclination = sunDirection(sky).z;
    const double cosDeclination = std::sqrt(std::max(0.0, 1 - sinDeclination * sinDeclination));
    for (size_t c = 0; c < cells; ++c) {
        const Vec3 up = grid.centre[c];
        sun.daily[c] = dailyMeanInsolation(sky, up);
        sun.hour[c] = solarTime(sky, up);
        // Each product its own statement (docs/windows.md, Determinism).
        const double alongX = up.x * up.x, alongY = up.y * up.y;
        const double cosLatitude = std::sqrt(alongX + alongY);
        const double steady = up.z * sinDeclination;
        const double swing = cosLatitude * cosDeclination;
        sun.noon[c] = std::max(0.0, steady + swing);
    }
}

std::vector<double> annualInsolation(const SphereGrid& grid, const Instant& start, int samples) {
    if (samples < 1) throw std::invalid_argument("an annual insolation needs at least one sample");
    const size_t cells = size_t(grid.cells);
    std::vector<double> sum(cells, 0.0);
    for (int k = 0; k < samples; ++k) {
        Instant at = start;
        at.seconds = start.seconds + (k + 0.5) * TropicalYear / samples;
        const Sky sky = skyAt(at);
        for (size_t c = 0; c < cells; ++c) sum[c] += dailyMeanInsolation(sky, grid.centre[c]);
    }
    for (double& s : sum) s /= samples;
    return sum;
}

} // namespace derivean::sim
