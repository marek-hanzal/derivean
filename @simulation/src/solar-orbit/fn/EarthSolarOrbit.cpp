#include "solar-orbit/fn/EarthSolarOrbit.hpp"
#include "chronology/constant/JulianTime.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstring>

namespace derivean::simulation::astronomy {
namespace {
// IMCCE La2004, one row per Julian millennium, four guard rows on either side.
// See docs/credits.md and @simulation/tools/import_earth_orbit.py.
constexpr int earliestMillennium = -40'000;
constexpr int latestMillennium = 20'000;
constexpr int guardRows = 4;
constexpr unsigned char samples[] = {
#embed "../../../assets/EarthOrbitLa2004.bin"
};
using Sample = std::array<double, 3>;
static_assert(std::endian::native == std::endian::little && sizeof(Sample) == 24);
static_assert(sizeof(samples) == (latestMillennium - earliestMillennium + 1 + 2 * guardRows) * sizeof(Sample));

Sample readSample(int millennium) noexcept {
    const auto index = millennium - earliestMillennium + guardRows;
    Sample sample;
    std::memcpy(sample.data(), samples + static_cast<std::size_t>(index) * sizeof(Sample), sizeof(Sample));
    return sample;
}
} // namespace

SolarOrbitElements earthSolarOrbit(double secondsFromReference) noexcept {
    constexpr double intervalSeconds = 1000.0 * chronology::secondsPerJulianYear;
    const double epoch = secondsFromReference / intervalSeconds;
    if (!std::isfinite(epoch)) {
        return {epoch, epoch, epoch, true};
    }
    const double millennium =
        std::clamp(epoch, static_cast<double>(earliestMillennium), static_cast<double>(latestMillennium));
    const int center = static_cast<int>(std::floor(millennium));
    const double fraction = millennium - center;

    // Eight-point Lagrange interpolation in eccentricity-vector space. Interpolating
    // the angle directly would send perihelion around the long arc at a wrap.
    double eccentricityCosine = 0.0;
    double eccentricitySine = 0.0;
    double obliquity = 0.0;
    for (int offset = -3; offset <= 4; ++offset) {
        double weight = 1.0;
        for (int other = -3; other <= 4; ++other) {
            if (other != offset) {
                weight *= (fraction - other) / (offset - other);
            }
        }
        const auto [eccentricity, tilt, perihelion] = readSample(center + offset);
        eccentricityCosine += weight * eccentricity * std::cos(perihelion);
        eccentricitySine += weight * eccentricity * std::sin(perihelion);
        obliquity += weight * tilt;
    }
    return {std::hypot(eccentricityCosine, eccentricitySine), obliquity,
            std::atan2(eccentricitySine, eccentricityCosine), millennium != epoch};
}

} // namespace derivean::simulation::astronomy
