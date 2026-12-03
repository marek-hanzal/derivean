#include "petrology/fn/MaficReaction.hpp"
#include "petrology/fn/MaficReactionInternal.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

namespace derivean::petrology {
namespace {

using detail::equilibriumContractionShare;
using detail::flerp;
using detail::PressureSamples;
using detail::PressureStepPa;
using detail::saturatedPressureShiftPa;
using detail::SaturatedShifts;
using detail::temperatureCoordinate;
using detail::TemperatureSamples;
using detail::TemperatureStartK;
using detail::TemperatureStepK;
using detail::WetActivationSpanK;
using detail::wetOnsetK;

double saturatedContraction(double shiftedPa, double kelvin, double onsetK) {
    const double gate = std::clamp((kelvin - onsetK) / WetActivationSpanK, 0.0, 1.0);
    if (gate <= 0.0) return 0.0;
    const double t = temperatureCoordinate(kelvin);
    const int column = std::min(int(t), TemperatureSamples - 2);
    return gate * equilibriumContractionShare(shiftedPa, column, t - column);
}

} // namespace

void blendHydratedMaficDepth(double topPa, double basePa, double topK, double baseK,
                            double hydratedFraction, bool shallowHydration, double nearBurialPa,
                            double burialStepPa, std::span<double> averages) {
    if (averages.empty() || !(hydratedFraction > 0.0) || !std::isfinite(hydratedFraction) ||
        !std::isfinite(topPa) || !std::isfinite(basePa) || !std::isfinite(topK) || !std::isfinite(baseK) ||
        !std::isfinite(nearBurialPa) || !std::isfinite(burialStepPa))
        return;
    const double hyd = std::min(1.0, hydratedFraction);
    const double onset = wetOnsetK(shallowHydration);
    constexpr std::size_t MaxTemperatureCuts = TemperatureSamples + SaturatedShifts.size() + 4;
    std::array<double, MaxTemperatureCuts> cuts{0.0, 1.0};
    std::size_t count = 2;
    const auto splitTemperature = [&](double kelvin) {
        if (std::min(topK, baseK) < kelvin && kelvin < std::max(topK, baseK))
            cuts[count++] = (kelvin - topK) / (baseK - topK);
    };
    splitTemperature(onset);
    splitTemperature(onset + WetActivationSpanK);
    for (const auto& shift : SaturatedShifts) splitTemperature(shift.kelvin);
    const int firstKnot = int(std::clamp(std::ceil((std::min(topK, baseK) - TemperatureStartK) / TemperatureStepK),
                                        0.0, double(TemperatureSamples)));
    const int lastKnot = int(std::clamp(std::floor((std::max(topK, baseK) - TemperatureStartK) / TemperatureStepK),
                                       -1.0, double(TemperatureSamples - 1)));
    for (int i = firstKnot; i <= lastKnot; ++i) splitTemperature(TemperatureStartK + i * TemperatureStepK);
    std::sort(cuts.begin(), cuts.begin() + count);

    struct Depth {
        double massShare, kelvin, pressurePa, shiftedPa;
    };
    std::array<Depth, MaxTemperatureCuts> points;
    for (std::size_t i = 0; i < count; ++i) {
        const double kelvin = flerp(topK, baseK, cuts[i]);
        const double pressure = flerp(topPa, basePa, cuts[i]);
        points[i] = {cuts[i], kelvin, pressure, pressure - saturatedPressureShiftPa(kelvin)};
    }

    // Inside a temperature segment the pressure shift is linear. Split at
    // every native pressure knot it crosses, including the table clamps.
    // Two-point Gauss–Legendre then integrates each smooth piece (Temme,
    // credits/numerics.md). The published axes bound the number of cuts.
    constexpr double GaussOffset = 0.5773502691896258;
    for (std::size_t j = 0; j < averages.size(); ++j) {
        const double burial = nearBurialPa + j * burialStepPa;
        double wet = 0.0;
        for (std::size_t i = 1; i < count; ++i) {
            const auto& a = points[i - 1];
            const auto& b = points[i];
            const double width = b.massShare - a.massShare;
            const double firstPa = a.pressurePa + burial, lastPa = b.pressurePa + burial;
            if (width <= 0.0 || std::max(a.kelvin, b.kelvin) <= onset ||
                std::max(firstPa, lastPa) <= MaficReactionOnsetPa) continue;
            const double firstWet = a.shiftedPa + burial, lastWet = b.shiftedPa + burial;
            std::array<double, PressureSamples + 4> pressureCuts;
            pressureCuts[0] = 0.0;
            pressureCuts[1] = 1.0;
            std::size_t spans = 2;
            const auto splitPressure = [&](double from, double to, double knot) {
                if (std::min(from, to) < knot && knot < std::max(from, to))
                    pressureCuts[spans++] = (knot - from) / (to - from);
            };
            splitPressure(firstPa, lastPa, MaficReactionOnsetPa);
            splitPressure(firstPa, lastPa, 2.0 * MaficReactionOnsetPa);
            const int first = int(std::clamp(std::ceil(std::min(firstWet, lastWet) / PressureStepPa),
                                             0.0, double(PressureSamples)));
            const int last = int(std::clamp(std::floor(std::max(firstWet, lastWet) / PressureStepPa),
                                            -1.0, double(PressureSamples - 1)));
            for (int p = first; p <= last; ++p) splitPressure(firstWet, lastWet, p * PressureStepPa);
            std::sort(pressureCuts.begin(), pressureCuts.begin() + spans);
            const auto sample = [&](double f) {
                const double excess = flerp(firstPa, lastPa, f) - MaficReactionOnsetPa;
                const double confinement = std::clamp(excess / MaficReactionOnsetPa, 0.0, 1.0);
                return confinement * saturatedContraction(flerp(firstWet, lastWet, f),
                                                           flerp(a.kelvin, b.kelvin, f), onset);
            };
            double integrated = 0.0;
            for (std::size_t p = 1; p < spans; ++p) {
                const double lo = pressureCuts[p - 1], hi = pressureCuts[p];
                const double mid = std::midpoint(lo, hi), half = 0.5 * (hi - lo);
                integrated += half * (sample(mid - half * GaussOffset) + sample(mid + half * GaussOffset));
            }
            wet += width * integrated;
        }
        wet = std::clamp(wet, 0.0, 1.0);
        averages[j] = hyd == 1.0 ? wet : flerp(averages[j], wet, hyd);
    }
}

} // namespace derivean::petrology
