#include "SimulationTestSupport.hpp"
#include "isentropic/fn/EntropySection.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "isentropic/fn/RecoverIsentrope.hpp"
#include "motion-material/AdiabaticChecks.hpp"
#include "motion-material/IsentropicVolumeChecks.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <cmath>
#include <format>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;

void checkCrossing(int& failures, std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws,
                   double entropy) {
    for (double target : {130.e9, 150.e9}) {
        const double hint = target == 130.e9 ? 150.e9 : 130.e9;
        const auto label = std::format("Crossing from {} Pa to {} Pa at {} J/(kg K)", hint, target, entropy);
        const auto state = evaluateAtPressureAndEntropy(components, laws, target, entropy).value();
        const auto solution = recoverIsentrope(components, state.volumeCubicMeters, entropy, hint);
        if (!solution) {
            requireSimulationCondition(failures, false, (label + " " + solution.error().reason).c_str());
            continue;
        }
        requireSimulationNear(failures, label.c_str(), solution->pressurePascals, target, .01, "Pa");
        requireSimulationNear(failures, label.c_str(), solution->internalEnergyJoules, state.internalEnergyJoules,
                              1.e-6, "J");
        requireSimulationCondition(failures, solution->bulkModulusPascals > 0, label.c_str());
    }
}

void checkEndpoints(int& failures, std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws,
                    double pressure, double temperature) {
    const auto composition = mixture::bindComposition(components, laws).value();
    const auto phases =
        mixture::evaluateComponents(composition, pressure, temperature, EvaluationPurpose::occupiedVolume).value();
    const auto cold = mixture::sumContributions(composition, phases).value();
    const auto hot = mixture::sumContributions(composition, phases, true).value();
    for (const auto* endpoint : {&cold, &hot}) {
        const double entropy = endpoint->entropyJoulesPerKelvin / composition.kilograms;
        const double volume = endpoint->volumeCubicMeters;
        const auto label = std::format("Unique vertex at {} J/(kg K), {} m³ and {} Pa", entropy, volume, pressure);
        const auto vertex = isentropic::entropySection(composition, pressure, entropy, volume);
        requireSimulationCondition(failures,
                                   vertex && vertex->volumeCubicMeters == volume &&
                                       vertex->internalEnergyJoules == endpoint->internalEnergyJoules,
                                   label.c_str());
        const auto solution = recoverIsentrope(components, volume, entropy, pressure);
        requireSimulationCondition(
            failures, solution && solution->pressurePascals == pressure && solution->bulkModulusPascals > 0,
            label.c_str());
        if (vertex && solution) {
            double stiffest = 0.;
            for (double strain : {-0x1p-21, 0x1p-21}) {
                const auto perturbed = adiabatic::displace(components, laws, *vertex, strain);
                if (!perturbed) {
                    requireSimulationCondition(failures, false, (label + " " + perturbed.error().reason).c_str());
                    continue;
                }
                const double modulus = (pressure - perturbed->pressurePascals) / strain;
                requireSimulationCondition(failures, modulus > 0, label.c_str());
                stiffest = std::max(stiffest, modulus);
            }
            requireSimulationNear(failures, label.c_str(), solution->bulkModulusPascals, stiffest, 1.e-5 * stiffest,
                                  "Pa");
        }
        const double other = (endpoint == &cold ? hot : cold).entropyJoulesPerKelvin / composition.kilograms;
        const double inside = std::nextafter(entropy, other);
        checkCrossing(failures, components, laws, inside);
        if (endpoint == &hot) {
            // Just below the hot vertex both section volumes round together.
            // Test this ambiguity separately from each regular crossing.
            const auto unresolved = recoverIsentrope(components, volume, inside, pressure);
            requireSimulationCondition(
                failures, !unresolved && unresolved.error().failure == ThermodynamicFailure::ambiguousState,
                std::format("Unresolved section at {} J/(kg K) and {} m³ stays ambiguous", inside, volume).c_str());
        }
    }
}

void checkMinimum(int& failures, const ComponentLaw& law, double temperature) {
    const std::array components{world::ComponentMass{law.component, 1.}};
    const double pressure = law.minimumPressurePascals;
    const auto state = evaluateAtPressureAndTemperature(components, std::span(&law, 1), pressure, temperature).value();
    const auto label = std::format("Minimum pressure {} Pa at {} K", pressure, temperature);
    const auto solution =
        recoverIsentrope(components, state.volumeCubicMeters, state.specificEntropyJoulesPerKilogramKelvin, 1.e9);
    if (!solution) {
        requireSimulationCondition(failures, false, (label + " " + solution.error().reason).c_str());
        return;
    }
    requireSimulationNear(failures, label.c_str(), solution->pressurePascals, pressure, .01, "Pa");
    requireSimulationCondition(failures, solution->bulkModulusPascals > 0 && solution->pressurePascals == pressure,
                               (label + " reaches the occupied endpoint").c_str());
    const auto compressed = recoverIsentrope(components, state.volumeCubicMeters * (1. - 1.e-6),
                                             state.specificEntropyJoulesPerKilogramKelvin, 1.e9);
    requireSimulationCondition(
        failures, compressed && compressed->pressurePascals > pressure && compressed->bulkModulusPascals > 0,
        (label + " permits compression").c_str());
    const auto beyond = recoverIsentrope(components, state.volumeCubicMeters * (1. + 1.e-6),
                                         state.specificEntropyJoulesPerKilogramKelvin, 1.e9);
    requireSimulationCondition(failures, !beyond && beyond.error().failure == ThermodynamicFailure::unsupportedState,
                               (label + " cannot expand beyond occupied coverage").c_str());
}
} // namespace

void checkIsentropicVertices(int& failures) {
    constexpr std::array mineral{world::ComponentMass{forsteriteComponent, 1.}};
    const std::array laws{ironLaw(), forsteriteLaw()};
    const double pressure = laws.back().solidusIntersectionPascals.value();
    constexpr auto occupied = EvaluationPurpose::occupiedVolume;
    const auto range = laws.back().temperatureRange(pressure, occupied).value();
    bool found = false;
    for (double temperature : range.transitionTemperaturesKelvin) {
        const auto limits = laws.back().evaluate(pressure, temperature, occupied).value();
        if (!limits.intermediateSolid) {
            continue;
        }
        found = true;
        // No composition or phase may be invented when even the extreme
        // entropy and volume sums coincide at the available precision.
        constexpr std::array trace{world::ComponentMass{ironComponent, 1.},
                                   world::ComponentMass{forsteriteComponent, 1.e-20}};
        const auto bound = mixture::bindComposition(trace, laws).value();
        const auto phases = mixture::evaluateComponents(bound, pressure, temperature, occupied).value();
        const auto lower = mixture::sumContributions(bound, phases).value();
        const auto upper = mixture::sumContributions(bound, phases, true).value();
        const auto unresolved =
            recoverIsentrope(trace, lower.volumeCubicMeters, lower.entropyJoulesPerKelvin, pressure);
        requireSimulationCondition(failures,
                                   lower.volumeCubicMeters == upper.volumeCubicMeters &&
                                       lower.entropyJoulesPerKelvin == upper.entropyJoulesPerKelvin && !unresolved &&
                                       unresolved.error().failure == ThermodynamicFailure::ambiguousState,
                                   "Unresolved trace mineral at the intersection must not receive an arbitrary phase");
        checkCrossing(failures, trace, laws, lower.entropyJoulesPerKelvin);
        constexpr std::array mixed{world::ComponentMass{ironComponent, .3},
                                   world::ComponentMass{forsteriteComponent, .7}};
        checkEndpoints(failures, mineral, laws, pressure, temperature);
        checkEndpoints(failures, mixed, laws, pressure, temperature);
    }
    requireSimulationCondition(failures, found, "Silicate solidus has an intermediate solid");
    const auto reference = evaluateAtPressureAndTemperature(mineral, laws, 0., 2397.2322053155085, {},
                                                            EvaluationPurpose::condensedReference)
                               .value();
    checkCrossing(failures, mineral, laws, reference.specificEntropyJoulesPerKilogramKelvin);
    checkMinimum(failures, laws.front(), 298.15);
    checkMinimum(failures, laws.back(), 1900.);
}
} // namespace derivean::simulation::test
