#include "solar-orbit/fn/EarthSolarOrbit.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "double-double/fn/DoubleDoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstring>

namespace derivean::simulation::astronomy {
namespace {
// IMCCE La2004 orbital solution sampled at 1 kyr intervals over [-40 Myr, +20 Myr] from J2000 (with 4 guard rows
// on each side). Beyond this chaotic inner-Solar-System predictability horizon (Laskar et al. 2004, Table 8 and
// Figs. 20-22), epochs clamp to the nearest tabulated boundary endpoint and explicitly tag the output provenance
// with SolarOrbitElements::Source::Boundary so downstream diagnostics never confuse clamped epochs with La2004 data.
// See docs/credits.md and @simulation/tools/import_earth_orbit.py.
constexpr int earliestMillennium = -40'000;
constexpr int latestMillennium = 20'000;
constexpr int guardRows = 4;
#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wc23-extensions"
#endif
constexpr unsigned char samples[] = {
#embed "../../../assets/EarthOrbitLa2004.bin"
};
#if defined(__clang__)
#pragma clang diagnostic pop
#endif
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

SolarOrbitElements earthSolarOrbit(doubleDouble::DoubleDoubleValue secondsFromReference) noexcept {
    using namespace doubleDouble;
    constexpr double intervalSeconds = 1000.0 * chronology::secondsPerJulianYear;
    // A single pulse can be shorter than a binary64 second spacing at either edge.
    // Choose provenance on the split clock before rounding the interpolation coordinate.
    const bool outside =
        compareDoubleDouble(secondsFromReference, makeDoubleDouble(earliestMillennium * intervalSeconds)) < 0 ||
        compareDoubleDouble(secondsFromReference, makeDoubleDouble(latestMillennium * intervalSeconds)) > 0;
    const double epoch = toDoubleValue(secondsFromReference) / intervalSeconds;
    if (!std::isfinite(epoch)) {
        return {epoch, epoch, epoch, SolarOrbitElements::Source::Boundary};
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
            std::atan2(eccentricitySine, eccentricityCosine),
            outside ? SolarOrbitElements::Source::Boundary : SolarOrbitElements::Source::La2004};
}

} // namespace derivean::simulation::astronomy
