#include "isentropic/fn/EntropySection.hpp"
#include "isentropic/fn/EntropyResolution.hpp"
#include <format>

namespace derivean::simulation::thermodynamics::isentropic {
namespace {
using namespace mixture;
using enum ThermodynamicFailure;

// Benjelloun (2026), equations 41–44, applied twice at the same pressure and
// temperature. The edges through the intermediate solid and the direct
// solid-to-melt edge bound a section at fixed whole-mixture entropy.
Result<Balance> selectVolume(const Composition& composition, Equilibria& equilibria, double entropy, double volume) {
    auto& mineral = equilibria.back();
    const auto cold = mineral.lower;
    const auto middle = *mineral.intermediateSolid;
    const auto hot = *mineral.upper;
    const auto evaluate = [&](const PhaseProperties& phase) {
        mineral = {phase};
        return sumContributions(composition, equilibria);
    };
    const auto lower = evaluate(cold);
    const auto intermediate = evaluate(middle);
    const auto upper = evaluate(hot);
    if (!lower || !intermediate || !upper) {
        return std::unexpected(!lower ? lower.error() : !intermediate ? intermediate.error() : upper.error());
    }
    const double first = lower->entropyJoulesPerKelvin / composition.kilograms;
    const double second = intermediate->entropyJoulesPerKelvin / composition.kilograms;
    const double last = upper->entropyJoulesPerKelvin / composition.kilograms;
    // At an extreme the entropy alone fixes the vertex. Only accept an
    // isolated extreme, never pick a phase when two entropies round together.
    if (entropy == first && first < second && second <= last) {
        return evaluate(cold);
    }
    if (entropy == last && first <= second && second < last) {
        return evaluate(hot);
    }
    if (!(first < second && second < last && first < entropy && entropy < last)) {
        return std::unexpected(ThermodynamicError{ambiguousState, "Unresolved three-phase entropy interval"});
    }
    const auto direct = combineEndpoints(cold, hot, (entropy - first) / (last - first));
    const auto throughSolid = entropy <= second ? combineEndpoints(cold, middle, (entropy - first) / (second - first))
                                                : combineEndpoints(middle, hot, (entropy - second) / (last - second));
    const auto directBalance = evaluate(direct);
    const auto solidBalance = evaluate(throughSolid);
    if (!directBalance || !solidBalance) {
        return std::unexpected(!directBalance ? directBalance.error() : solidBalance.error());
    }
    const double start = directBalance->volumeCubicMeters;
    const double end = solidBalance->volumeCubicMeters;
    if (start == end) {
        return std::unexpected(ThermodynamicError{ambiguousState, "Unresolved three-phase volume interval"});
    }
    // Outside the section the nearest endpoint only supplies a signed pressure residual.
    const double share = std::clamp((volume - start) / (end - start), 0., 1.);
    return evaluate(combineEndpoints(direct, throughSolid, share));
}
} // namespace

Result<ThermodynamicState> entropySection(const Composition& composition, double pressurePascals, double entropy,
                                          double volumeCubicMeters) {
    constexpr auto occupied = EvaluationPurpose::occupiedVolume;
    const auto& law = *composition.constituents.back().law;
    const auto range = law.temperatureRange(pressurePascals, occupied);
    if (!range) {
        return std::unexpected(range.error());
    }
    for (double temperature : range->transitionTemperaturesKelvin) {
        auto equilibria = evaluateComponents(composition, pressurePascals, temperature, occupied);
        if (!equilibria) {
            return std::unexpected(equilibria.error());
        }
        if (!equilibria->back().intermediateSolid || (equilibria->size() == 2 && equilibria->front().upper)) {
            continue;
        }
        const auto balance = selectVolume(composition, *equilibria, entropy, volumeCubicMeters);
        if (!balance) {
            return std::unexpected(balance.error());
        }
        const double actual = balance->entropyJoulesPerKelvin / composition.kilograms;
        if (!(std::abs(actual - entropy) <= entropyTolerance(actual, entropy))) {
            return std::unexpected(ThermodynamicError{
                numericalFailure,
                std::format("Three-phase entropy {} J/(kg K), expected {} J/(kg K)", actual, entropy)});
        }
        return reportState(composition, pressurePascals, temperature, *equilibria, *balance, occupied);
    }
    return std::unexpected(ThermodynamicError{ambiguousState, "No isolated solidus intersection"});
}
} // namespace derivean::simulation::thermodynamics::isentropic
