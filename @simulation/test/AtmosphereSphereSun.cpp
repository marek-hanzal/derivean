// The Sun over the sphere's cells (S4.4; fn/SphereSun): S2's sky wired per cell. S2 itself is
// checked against Horizons (test/Astronomy*.cpp); here the wiring, the calendar's epoch and the
// seasons, distances and local times the plan asks for (S4 plan, point 4, Tests).
#include "AtmosphereSphereFixture.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Sky.hpp"
#include "atmosphere/fn/SphereSun.hpp"
#include "chronology/fn/CalendarInstant.hpp"
#include "geometry/fn/SphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

using namespace derivean::sim;
using namespace derivean::sim::atmosphere_sphere_test;

namespace {

constexpr double Degree = std::numbers::pi / 180;

double latitudeOf(Vec3 up) { return std::asin(std::clamp(up.z, -1.0, 1.0)) / Degree; }

Sky skyOnDay(double day) { return skyAt(calendarInstant(Calendar{PresentAge, day * DaySeconds})); }

// The cell whose centre is `up` mirrored across the equator (the cube is symmetric under z → −z).
size_t mirrorOf(const SphereGrid& grid, size_t c) {
    const Vec3 p = grid.centre[c];
    size_t best = 0;
    double nearest = 1e30;
    for (size_t k = 0; k < size_t(grid.cells); ++k) {
        const Vec3 q = grid.centre[k];
        const double d = std::abs(q.x - p.x) + std::abs(q.y - p.y) + std::abs(q.z + p.z);
        if (d < nearest) nearest = d, best = k;
    }
    return best;
}

} // namespace

// Level 5. The fill is S2's calls per cell bit for bit and the noon height cos(φ − δ) to 1e-15. Second
// zero falls 9.7 d after the solstice at the calendar's midnight: the declination there is the flat
// calendar's day 0 to 0.05° (measured 0.018°; a day off moves it 0.06 to 0.09°) and the apparent solar time at
// Greenwich within 0.15 h of midnight (measured 0.071 h: ΔT and the equation of time; J2000 would be noon).
// Polar night at and past 70° N on 21 December (daily mean and noon height zero) with the south's
// polar day lit; at the March equinox (the declination's zero, bisected) every cell's daily mean
// equals its mirror's across the equator to 1e-9. Over a year the irradiance peaks within the first
// 10 days of January and bottoms out in early July, the ratio ((1 + e) / (1 − e))² (+6.9 %) to 1e-4
// (measured 8e-6).
// Local time runs 4 min a degree east: hour − λ / 15° is one value at every cell to 1e-9 h. The year's
// mean: zonal (cells of one latitude alike to 1e-12), the same north and south to 1e-4 (measured
// 1.3e-5; the faster passage at perihelion cancels its nearer Sun), and over the sphere
// S₀ / (4 √(1 − e²)) to 1e-5 (measured 5e-7; Nadeau & McGehee 2021), S₀ the luminosity over 4π a²;
// no samples is refused.
void derivean::sim::atmosphere_sphere_test::checkSun() {
    const SphereGrid grid = makeSphereGrid(5);
    const size_t cells = size_t(grid.cells);
    SphereSun sun;

    const Sky zero = skyOnDay(0);
    fillSphereSun(sun, grid, zero);
    expect(calendarInstant(Calendar{1e9, 5.0}).epoch == CalendarEpoch && calendarInstant(Calendar{1e9, 5.0}).seconds == 5.0 &&
               calendarInstant(Calendar{1e9, 5.0}).age == 1e9,
           "the calendar's instant is not its clock");
    expect(std::abs(sun.declination / Degree - declinationOn(0)) < 0.05, "second zero is not the flat calendar's day 0", sun.declination / Degree);
    const double greenwich = std::fmod(sun.hour[0] - std::atan2(grid.centre[0].y, grid.centre[0].x) / Degree / 15 + 48, 24.0);
    expect(std::min(greenwich, 24 - greenwich) < 0.15, "second zero is not the calendar's midnight", greenwich);
    for (size_t c = 0; c < cells; ++c) {
        const Vec3 up = grid.centre[c];
        const double noon = std::max(0.0, std::cos(std::atan2(up.z, std::hypot(up.x, up.y)) - sun.declination));
        expect(sun.daily[c] == dailyMeanInsolation(zero, up) && sun.hour[c] == solarTime(zero, up) && std::abs(sun.noon[c] - noon) < 1e-15,
               "the fill is not S2's per cell", sun.noon[c] - noon);
    }

    fillSphereSun(sun, grid, skyOnDay(355));   // 21 December 2000
    int dark = 0, lit = 0;
    for (size_t c = 0; c < cells; ++c) {
        const double latitude = latitudeOf(grid.centre[c]);
        if (latitude >= 70) dark += sun.daily[c] == 0 && sun.noon[c] == 0 ? 1 : -1000;
        if (latitude <= -70) lit += sun.daily[c] > 0 && sun.noon[c] > 0 ? 1 : -1000;
    }
    expect(dark > 0 && lit > 0, "no polar night in the north or no polar day in the south in December", dark);

    double early = 78, late = 81;   // the March equinox of 2000 lies between
    for (int k = 0; k < 50; ++k) {
        const double middle = 0.5 * (early + late);
        (sunDeclination(skyOnDay(middle)) < 0 ? early : late) = middle;
    }
    fillSphereSun(sun, grid, skyOnDay(early));
    double asymmetry = 0;
    for (size_t c = 0; c < cells; ++c) asymmetry = std::max(asymmetry, std::abs(sun.daily[c] - sun.daily[mirrorOf(grid, c)]) / sun.irradiance);
    expect(asymmetry < 1e-9, "the equinox is not symmetric between the halves", asymmetry);

    double most = 0, least = 1e30, mostDay = 0, leastDay = 0;
    for (int day = 0; day < 366; ++day) {
        const double s = irradiance(skyOnDay(day));
        if (s > most) most = s, mostDay = day;
        if (s < least) least = s, leastDay = day;
    }
    const double e = EarthOrbitEccentricity, swing = (1 + e) * (1 + e) / ((1 - e) * (1 - e));
    expect(mostDay <= 10 && leastDay >= 180 && leastDay <= 195 && std::abs(most / least / swing - 1) < 1e-4, "the year's irradiance is not the orbit's",
           most / least);

    fillSphereSun(sun, grid, skyOnDay(100.3));
    double low = 1e30, high = -1e30;
    for (size_t c = 0; c < cells; ++c) {
        const Vec3 up = grid.centre[c];
        const double offset = std::fmod(sun.hour[c] - std::atan2(up.y, up.x) / Degree / 15 + 48, 24.0);
        low = std::min(low, offset), high = std::max(high, offset);
    }
    expect(high - low < 1e-9, "local time does not run 4 min a degree", high - low);

    const std::vector<double> annual = annualInsolation(grid, calendarInstant(Calendar{PresentAge, 0}), 365);
    double global = 0, area = 0, zonal = 0, halves = 0;
    for (size_t c = 0; c < cells; ++c) {
        const double weighted = grid.area[c] * annual[c];
        global += weighted, area += grid.area[c];
        const Vec3 p = grid.centre[c];
        for (size_t k = 0; k < cells; ++k)
            if (grid.centre[k].z == p.z) zonal = std::max(zonal, std::abs(annual[k] - annual[c]) / annual[c]);
        halves = std::max(halves, std::abs(annual[mirrorOf(grid, c)] - annual[c]) / annual[c]);
    }
    const double luminosity = deepTimeAt(PresentAge).luminosity;
    const double expected = luminosity / (4 * std::numbers::pi * EarthOrbitAxis * EarthOrbitAxis) / (4 * std::sqrt(1 - e * e));
    expect(zonal < 1e-12 && halves < 1e-4, "the year's mean is not zonal or not the same north and south", std::max(zonal, halves));
    expect(std::abs(global / area / expected - 1) < 1e-5, "the year's mean over the sphere is not S0 / (4 sqrt(1 - e2))", global / area / expected);

    bool threw = false;
    try {
        (void)annualInsolation(grid, calendarInstant(Calendar{PresentAge, 0}), 0);
    } catch (const std::invalid_argument&) { threw = true; }
    expect(threw, "a year of no samples was taken");
}
