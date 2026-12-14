#include "forsterite/constant/Reference.hpp"
#include "forsterite/fn/Melting.hpp"
#include "forsterite/schema/CondensedRange.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <utility>

namespace derivean::simulation::thermodynamics {
namespace {
using namespace forsterite;

std::unexpected<ThermodynamicError> error(ThermodynamicFailure failure, double pressurePascals, std::string reason) {
    return std::unexpected(ThermodynamicError{
        failure, std::format("Mg2SiO4 at {} Pa: {}", pressurePascals, reason), {forsteriteComponent}});
}

double vaporLimit(double pressurePascals) {
    // Stewart ANEOS v1.0.0, vapor pressures in Pa. Use twice the tabulated pressure as the
    // occupied-volume guard, not a flux or the vapor pressure of the Fe mixture.
    constexpr std::array temperatures{2163.,   2260.01, 2389.37, 2518.72, 2648.07, 2777.42, 3003.79,
                                      3262.50, 3456.53, 3715.23, 3973.94, 4232.64, 4491.35, 4750.05,
                                      5008.76, 5267.46, 5526.17, 5784.87, 6043.58};
    constexpr std::array pressures{5.2,       11.5499,   55.3708,   222.71,    766.639,   2301.18,  11931.,
                                   55478.3,   146093.,   441007.,   1131300.,  2566810.,  5302950., 10195100.,
                                   18552200., 32412600., 55108400., 92661300., 159304000.};
    static_assert(temperatures.size() == pressures.size() && 2. * pressures.front() == minimumPressurePascals);
    const double threshold = pressurePascals / 2.;
    if (threshold >= pressures.back()) {
        return maximumTemperatureKelvin;
    }
    const auto upper = static_cast<std::size_t>(std::ranges::upper_bound(pressures, threshold) - pressures.begin());
    const double fraction =
        std::log(threshold / pressures[upper - 1]) / std::log(pressures[upper] / pressures[upper - 1]);
    return 1. / std::lerp(1. / temperatures[upper - 1], 1. / temperatures[upper], fraction);
}

std::expected<CondensedRange, ThermodynamicError> temperatureLimit(double pressurePascals, EvaluationPurpose purpose) {
    if (!std::isfinite(pressurePascals) || pressurePascals < 0. ||
        (purpose != EvaluationPurpose::occupiedVolume && purpose != EvaluationPurpose::condensedReference)) {
        return error(ThermodynamicFailure::invalidInput, pressurePascals, "invalid pressure or evaluation purpose");
    }
    if (purpose == EvaluationPurpose::condensedReference) {
        if (pressurePascals != 0.) {
            return error(ThermodynamicFailure::invalidInput, pressurePascals, "condensed reference requires 0 Pa");
        }
        return CondensedRange{liquidIsobar(0.), 3000., "zero-pressure reference"};
    }
    if (pressurePascals < minimumPressurePascals) {
        return error(ThermodynamicFailure::unsupportedState, pressurePascals,
                     "below the 10.4 Pa condensed matter limit, vaporization is not modeled");
    }
    if (pressurePascals > maximumPressurePascals) {
        return error(ThermodynamicFailure::unsupportedState, pressurePascals, "pressure exceeds 170 GPa");
    }
    const auto isobar = liquidIsobar(pressurePascals);
    const double expansionLimit = referenceTemperatureKelvin + (58.4e-6 - isobar.volumeCubicMetersPerMole) /
                                                                   isobar.expansionCubicMetersPerMoleKelvin;
    const double evaporation = vaporLimit(pressurePascals);
    if (evaporation < maximumTemperatureKelvin && evaporation <= expansionLimit) {
        return CondensedRange{isobar, evaporation, "vaporization outside condensed coverage"};
    }
    if (expansionLimit < maximumTemperatureKelvin) {
        return CondensedRange{isobar, expansionLimit, "liquid expansion above 58.4 cubic centimeters per mole"};
    }
    return CondensedRange{isobar, maximumTemperatureKelvin, "upper temperature of the liquid fit"};
}

std::expected<TemperatureRange, ThermodynamicError> temperatureRange(double pressurePascals,
                                                                     EvaluationPurpose purpose) {
    const auto limit = temperatureLimit(pressurePascals, purpose);
    if (!limit) {
        return std::unexpected(limit.error());
    }
    const auto solids = solidEnvelope(pressurePascals);
    const auto onset = solidus(solids, limit->liquid, pressurePascals);
    if (!onset) {
        return error(ThermodynamicFailure::numericalFailure, pressurePascals,
                     "cannot locate the condensed solidus in 2163–6000 K");
    }
    TemperatureRange range{minimumTemperatureKelvin, limit->maximumKelvin};
    auto& transitions = range.transitionTemperaturesKelvin;
    for (std::size_t index = 1; index < solids.count; ++index) {
        const double temperature = solids.startsKelvin[index];
        if (temperature < minimumTemperatureKelvin || temperature > limit->maximumKelvin || temperature > *onset) {
            continue;
        }
        if (temperature == *onset && pressurePascals == solidusIntersectionPascals()) {
            continue; // One boundary on heating, with both solids and the minimized melt.
        }
        if (temperature == *onset || (!transitions.empty() && transitions.back() == temperature)) {
            return error(ThermodynamicFailure::unsupportedState, pressurePascals,
                         std::format("three coexisting states at {} K", temperature));
        }
        transitions.push_back(temperature);
    }
    if (*onset <= limit->maximumKelvin) {
        transitions.push_back(*onset);
        const double liquidus = periclaseLiquidus(pressurePascals);
        if (liquidus > *onset && liquidus <= limit->maximumKelvin) {
            transitions.push_back(liquidus);
        }
    }
    return range;
}

PhaseProperties properties(const MolarState& state, double pressurePascals, double temperatureKelvin, bool melting) {
    const double volume = state.volumeCubicMetersPerMole;
    const double entropy = state.entropyJoulesPerMoleKelvin;
    const double internalEnergy = state.gibbsJoulesPerMole + temperatureKelvin * entropy - pressurePascals * volume;
    const double solidVolume =
        melting ? state.periclaseMoles * periclaseVolume(pressurePascals, temperatureKelvin) : volume;
    return {melting ? 1. - state.periclaseMoles * periclaseMolarMassKilograms / molarMassKilograms : 0.,
            solidVolume / molarMassKilograms, (volume - solidVolume) / molarMassKilograms,
            internalEnergy / molarMassKilograms, entropy / molarMassKilograms};
}

std::expected<ComponentEquilibrium, ThermodynamicError> evaluate(double pressurePascals, double temperatureKelvin,
                                                                 EvaluationPurpose purpose) {
    if (!std::isfinite(temperatureKelvin) || temperatureKelvin <= 0.) {
        return error(ThermodynamicFailure::invalidInput, pressurePascals,
                     std::format("invalid temperature {} K", temperatureKelvin));
    }
    const auto limit = temperatureLimit(pressurePascals, purpose);
    if (!limit) {
        auto failure = limit.error();
        failure.reason += std::format(" ({} K)", temperatureKelvin);
        return std::unexpected(std::move(failure));
    }
    if (temperatureKelvin < minimumTemperatureKelvin || temperatureKelvin > limit->maximumKelvin) {
        return error(ThermodynamicFailure::unsupportedState, pressurePascals,
                     std::format("{} K outside 1000–{} K, {}", temperatureKelvin, limit->maximumKelvin,
                                 temperatureKelvin < minimumTemperatureKelvin ? "below solid fit" : limit->limitation));
    }
    const auto solids = solidEnvelope(pressurePascals);
    const std::size_t index = solidIndex(solids, temperatureKelvin);
    const auto frozen = solid(solids, index, temperatureKelvin);
    const bool mineralChange = index + 1 < solids.count && temperatureKelvin == solids.startsKelvin[index + 1];
    ComponentEquilibrium result{properties(frozen, pressurePascals, temperatureKelvin, false)};
    if (temperatureKelvin >= referenceTemperatureKelvin) {
        const auto& liquid = limit->liquid;
        const auto melting = melt(liquid, pressurePascals, temperatureKelvin);
        if (!melting) {
            return error(ThermodynamicFailure::numericalFailure, pressurePascals,
                         std::format("MgO partition failed at {} K", temperatureKelvin));
        }
        const double difference = melting->gibbsJoulesPerMole - frozen.gibbsJoulesPerMole;
        bool above = difference < 0.;
        bool coexistence = false;
        // Close to equality use exactly the same boundary as temperatureRange. This numerical
        // guard does not broaden coexistence, even one representable temperature away.
        if (std::abs(difference) < 1.e-6) {
            const auto onset = solidus(solids, liquid, pressurePascals);
            if (!onset) {
                return error(ThermodynamicFailure::numericalFailure, pressurePascals,
                             std::format("solidus unresolved at {} K", temperatureKelvin));
            }
            above = temperatureKelvin > *onset;
            coexistence = temperatureKelvin == *onset;
        }
        if (above || coexistence) {
            if (melting->periclaseMoles >= 1.) {
                return error(ThermodynamicFailure::unsupportedState, pressurePascals,
                             std::format("silica-rich residual liquid at {} K", temperatureKelvin));
            }
            const auto hot = properties(*melting, pressurePascals, temperatureKelvin, true);
            if (above) {
                return ComponentEquilibrium{hot};
            }
            result.upper = hot;
        }
    }
    if (mineralChange) {
        if (result.upper && pressurePascals == solidusIntersectionPascals()) {
            result.intermediateSolid =
                properties(solid(solids, index + 1, temperatureKelvin), pressurePascals, temperatureKelvin, false);
            return result;
        }
        if (result.upper || (index + 2 < solids.count && solids.startsKelvin[index + 2] == temperatureKelvin)) {
            return error(ThermodynamicFailure::unsupportedState, pressurePascals,
                         std::format("three coexisting states at {} K", temperatureKelvin));
        }
        result.upper =
            properties(solid(solids, index + 1, temperatureKelvin), pressurePascals, temperatureKelvin, false);
    }
    return result;
}

} // namespace

ComponentLaw forsteriteLaw() {
    return {forsteriteComponent,
            forsterite::minimumPressurePascals,
            forsterite::maximumPressurePascals,
            -2.e6,
            temperatureRange,
            evaluate,
            forsterite::solidusIntersectionPascals()};
}
} // namespace derivean::simulation::thermodynamics
