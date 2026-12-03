#include "petrology/fn/SedimentMelting.hpp"

#include "petrology/constant/Crust.hpp"
#include "physics/constant/Water.hpp"
#include "mantle/constant/Mantle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::petrology {
namespace {

constexpr double FirstPressurePa = 2.5e9;
constexpr double FirstSolidusK = 700.0 + 273.15, LastSolidusK = 725.0 + 273.15;
constexpr double LatentKelvin = mantle::SilicateFusionJkg / mantle::SilicateHeatCapacity;
constexpr double WaterVolumeScale = FelsicDensity / physics::LiquidEquivalentDensity;

struct MeltPoint {
    double aboveSolidusK;
    double dryFraction;
    double liquidWaterMassShare;
};

constexpr double dryFraction(double wholeMelt, double meltWater, double initialWater) {
    return wholeMelt * (1.0 - meltWater) / (1.0 - initialWater);
}

// Hermann & Spandler (2008), Tables 1–2 and Figs. 7d, 9, credits/planet.md.
// The 3.5 GPa reference interpolates between the largest measured wet melt
// fractions. Translate it by the solidus and cap at the measured dry yield.
// The measured water share still falls at the last, water-poor glass.
constexpr std::array Phase{
    MeltPoint{0.0, 0.0, 0.25},
    MeltPoint{25.0, dryFraction(0.23, 0.25, 0.068), 0.25},
    MeltPoint{75.0, dryFraction(0.30, 0.20, 0.068), 0.20},
    MeltPoint{175.0, dryFraction(0.55, 0.11, 0.061), 0.11},
    MeltPoint{225.0, dryFraction(0.55, 0.11, 0.061), 0.06},
};

double phaseFraction(double sensibleK, double extractedShare) {
    const double liveShare = 1.0 - extractedShare;
    if (extractedShare >= Phase.back().dryFraction) return 0.0;
    const auto freshShare = [&](MeltPoint point) { return (point.dryFraction - extractedShare) / liveShare; };
    for (std::size_t i = 1; i < Phase.size(); ++i) {
        const auto lo = Phase[i - 1], hi = Phase[i];
        const double upper = freshShare(hi);
        if (upper <= 0.0) continue;
        const double requiredK = hi.aboveSolidusK + LatentKelvin * upper;
        if (sensibleK > requiredK) continue;
        const double lower = freshShare(lo);
        const double lowerK = lo.aboveSolidusK + LatentKelvin * lower;
        return std::max(0.0, std::lerp(lower, upper, (sensibleK - lowerK) / (requiredK - lowerK)));
    }
    return freshShare(Phase.back());
}

double waterShare(double aboveSolidusK) {
    for (std::size_t i = 1; i < Phase.size(); ++i) {
        const auto lo = Phase[i - 1], hi = Phase[i];
        if (aboveSolidusK > hi.aboveSolidusK) continue;
        const double fraction = std::max(0.0, aboveSolidusK - lo.aboveSolidusK) /
                                (hi.aboveSolidusK - lo.aboveSolidusK);
        return std::lerp(lo.liquidWaterMassShare, hi.liquidWaterMassShare, fraction);
    }
    return Phase.back().liquidWaterMassShare;
}

double waterLimitedFraction(double initialK, double limit, double waterToRock) {
    const double cooledWater = waterShare(std::fma(-LatentKelvin, limit, initialK));
    if (limit * cooledWater <= waterToRock * (1.0 - cooledWater)) return limit;

    double from = 0.0, warmWater = waterShare(initialK);
    // As melting proceeds the contact cools and its saturation rises. Walk
    // the same fixed knots from warm to cold and solve the active segment.
    for (auto point = Phase.rbegin(); point != Phase.rend(); ++point) {
        const double to = std::min(limit, (initialK - point->aboveSolidusK) / LatentKelvin);
        if (to <= from) continue;
        const double coldWater = to == limit ? cooledWater : point->liquidWaterMassShare;
        if (to * coldWater > waterToRock * (1.0 - coldWater)) {
            const double slope = std::max(0.0, coldWater - warmWater) / (to - from);
            const double linear = warmWater + slope * (from + waterToRock);
            const double surplus = std::max(0.0, waterToRock * (1.0 - warmWater) - from * warmWater);
            const double growth = 2.0 * surplus / (linear + std::sqrt(linear * linear + 4.0 * slope * surplus));
            return std::min(to, from + growth);
        }
        from = to;
        warmWater = coldWater;
    }
    return from;
}

} // namespace

SedimentMelt sedimentMelt(double pressurePa, double kelvin, double felsicM3, double waterM3,
                          double previouslyExtractedM3) {
    const double originalM3 = felsicM3 + previouslyExtractedM3;
    if (!(pressurePa >= FirstPressurePa && pressurePa <= WetPeliteMaximumPressurePa &&
          felsicM3 > 0.0 && waterM3 > 0.0 && previouslyExtractedM3 >= 0.0) ||
        !std::isfinite(kelvin) || !std::isfinite(originalM3) || !std::isfinite(waterM3)) return {};

    const double solidusK = std::lerp(FirstSolidusK, LastSolidusK,
        (pressurePa - FirstPressurePa) / (WetPeliteMaximumPressurePa - FirstPressurePa));
    const double initialK = kelvin - solidusK;
    if (initialK <= 0.0) return {};
    const double limit = phaseFraction(initialK, previouslyExtractedM3 / originalM3);
    if (limit <= 0.0) return {};
    const double ratio = (waterM3 / felsicM3) / WaterVolumeScale;
    const double fraction = waterLimitedFraction(initialK, limit, ratio);
    double volume = felsicM3 * fraction;
    if (volume <= 0.0) return {};

    const auto waterPerRock = [&](double rockM3) {
        const double water = waterShare(std::fma(-LatentKelvin, rockM3 / felsicM3, initialK));
        return WaterVolumeScale * (water / (1.0 - water));
    };
    const double uptake = waterPerRock(volume);
    double waterLimit = waterM3 / uptake;
    if (std::fma(waterLimit, uptake, -waterM3) > 0.0) waterLimit = std::nextafter(waterLimit, 0.0);
    volume = std::min(volume, waterLimit);
    double remaining = felsicM3 - volume;
    if (felsicM3 - remaining > volume) remaining = std::nextafter(remaining, felsicM3);
    volume = felsicM3 - remaining;
    if (volume <= 0.0) return {};
    const double water = std::min(waterM3, volume * waterPerRock(volume));
    return {volume, water, std::fma(-LatentKelvin, volume / felsicM3, kelvin)};
}

} // namespace derivean::petrology
