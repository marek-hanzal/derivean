#include "core/fn/Power.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

using namespace derivean::sim;

// The functions that stand in for the platform's maths library, against the exact function in
// double precision: how far each strays, so a change of them shows as a change of these numbers.

namespace {

void require(bool condition, const char* what, double value) {
    if (condition) return;
    std::fprintf(stderr, "tables: %s (%g)\n", what, value);
    std::exit(1);
}

// Units in the last place of `found` from the exact value rounded to float.
double ulpsFrom(float found, double exact) {
    const float rounded = float(exact);
    return std::abs(double(std::bit_cast<int32_t>(found)) - double(std::bit_cast<int32_t>(rounded)));
}

// The largest error in units in the last place over every 61st float from 2^-100 to 2^100.
template <class Found, class Exact>
double worstUlps(Found found, Exact exact) {
    double worst = 0;
    const uint32_t from = std::bit_cast<uint32_t>(0x1p-100f), to = std::bit_cast<uint32_t>(0x1p100f);
    for (uint32_t bits = from; bits < to; bits += 61) {
        const float x = std::bit_cast<float>(bits);
        worst = std::max(worst, ulpsFrom(found(x), exact(double(x))));
    }
    return worst;
}

} // namespace

void testTables() {
    const double quarter = worstUlps(quarterRoot, [](double x) { return std::pow(x, 0.25); });
    const double three = worstUlps(threeQuarterPower, [](double x) { return std::pow(x, 0.75); });
    const double five = worstUlps(fiveQuarterPower, [](double x) { return std::pow(x, 1.25); });
    std::printf("tables: quarter powers from square roots stray up to %.0f, %.0f and %.0f ulp (x^1/4, x^3/4, x^5/4)\n", quarter, three, five);
    require(quarter <= 1 && three <= 2 && five <= 2, "a quarter power strays more than two ulp", std::max({quarter, three, five}));
}
