#include "coast/fn/BedShare.hpp"
#include "core/fn/Power.hpp"
#include "core/fn/Tanh.hpp"
#include "landscape/fn/StreamPower.hpp"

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

// The share of bed friction of coast/fn/Waves.cpp in double precision, as tool/tables.mjs makes it.
double exactBedShare(double deep) {
    if (deep <= 0) return 1;
    const double kh = deep * std::pow(1 / std::tanh(std::pow(deep, 0.75)), 2.0 / 3.0);
    if (kh > 10) return 0;
    const double rising = std::tanh(kh), orbit = std::sqrt(kh * rising) / std::sinh(kh), part = 0.5 * (1 + 2 * kh / std::sinh(2 * kh));
    return orbit * orbit * orbit / (part * std::sqrt(rising / kh));
}

} // namespace

void testTables() {
    const double quarter = worstUlps(quarterRoot, [](double x) { return std::pow(x, 0.25); });
    const double three = worstUlps(threeQuarterPower, [](double x) { return std::pow(x, 0.75); });
    const double five = worstUlps(fiveQuarterPower, [](double x) { return std::pow(x, 1.25); });
    std::printf("tables: quarter powers from square roots stray up to %.0f, %.0f and %.0f ulp (x^1/4, x^3/4, x^5/4)\n", quarter, three, five);
    require(quarter <= 1 && three <= 2 && five <= 2, "a quarter power strays more than two ulp", std::max({quarter, three, five}));

    double bed = 0;
    for (int k = 0; k <= 1000000; ++k) {
        const float deep = float(10.0 * k / 1000000);
        bed = std::max(bed, std::abs(double(bedShareOf(deep)) - exactBedShare(double(deep))));
    }
    std::printf("tables: the bed share of a wind sea strays up to %.2g from the exact share\n", bed);
    require(bed < 1e-6, "the bed share strays more than 1e-6", bed);
    require(bedShareOf(10.5f) == 0 && bedShareOf(std::nanf("")) == 0 && bedShareOf(0) == 1, "the bed share is wrong in deep water, for a NaN or in shallow water", 0);

    double tanhWorst = 0;
    for (uint32_t bits = std::bit_cast<uint32_t>(0x1p-100f); bits < std::bit_cast<uint32_t>(12.0f); bits += 7) {
        const float x = std::bit_cast<float>(bits);
        tanhWorst = std::max({tanhWorst, ulpsFrom(tanhOf(x), std::tanh(double(x))), ulpsFrom(tanhOf(-x), -std::tanh(double(x)))});
    }
    std::printf("tables: tanh strays up to %.0f ulp\n", tanhWorst);
    require(tanhWorst <= 4, "tanh strays more than four ulp", tanhWorst);
    require(tanhOf(0) == 0 && tanhOf(30) == 1 && tanhOf(-30) == -1 && std::isnan(tanhOf(std::nanf(""))), "tanh is wrong at zero, far out or for a NaN", 0);

    const double power = worstUlps(streamPower, [](double x) { return std::pow(x, StreamExponent); });
    double rest = 0;
    for (int k = 1; k <= 1000000; ++k) {
        const float share = float(k) / 1000000.0f;
        rest = std::max(rest, ulpsFrom(streamPowerRest(share), std::pow(double(share), 1.0 - StreamExponent)));
    }
    std::printf("tables: stream power strays up to %.0f ulp, its rest on a share up to %.0f ulp\n", power, rest);
    require(power <= 4 && rest <= 6, "stream power strays more than four ulp, or its rest more than six", std::max(power, rest));
    require(streamPower(0) == 0 && streamPowerRest(0) == 0 && streamPower(1) == 1, "stream power is wrong at zero or one", 0);
}
