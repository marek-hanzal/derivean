#include "motion-material/IsentropicVolumeChecks.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "isentropic/fn/RecoverIsentrope.hpp"
#include "motion-material/AdiabaticChecks.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <numeric>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;
constexpr std::array masses{world::ComponentMass{ironComponent, .3}, world::ComponentMass{forsteriteComponent, .7}};

void checkPoint(int& failures, std::span<const ComponentLaw> laws, const ThermodynamicState& state) {
    const double entropy = state.specificEntropyJoulesPerKilogramKelvin;
    const auto label =
        std::format("Isentrope {} J/(kg K) at {} Pa and {} K", entropy, state.pressurePascals, state.temperatureKelvin);
    // Opposite-sided starts exercise bracketing even at the 170 GPa edge.
    const auto result = recoverIsentrope(masses, state.volumeCubicMeters, entropy, 80.e9);
    if (!result) {
        requireSimulationCondition(failures, false, (label + " " + result.error().reason).c_str());
        return;
    }
    requireSimulationNear(failures, label.c_str(), result->pressurePascals, state.pressurePascals, .01, "Pa");
    requireSimulationNear(failures, label.c_str(), result->internalEnergyJoules, state.internalEnergyJoules, 1.e-6,
                          "J");
    const auto replay = recoverFromVolumeAndEnergy(masses, laws, state.volumeCubicMeters, result->internalEnergyJoules);
    if (!replay) {
        requireSimulationCondition(failures, false, (label + " " + replay.error().reason).c_str());
        return;
    }
    adiabatic::checkState(failures, *replay, state);

    double maximum = 0;
    for (double sign : {-1., 1.}) {
        const double strain = sign * 0x1p-21;
        const double change = strain * state.volumeCubicMeters;
        const auto displaced =
            recoverIsentrope(masses, state.volumeCubicMeters + change, entropy, state.pressurePascals);
        if (state.pressurePascals == laws.back().maximumPressurePascals && sign < 0) {
            requireSimulationCondition(
                failures, !displaced && displaced.error().failure == ThermodynamicFailure::unsupportedState,
                "Isentropic compression exceeds 170 GPa");
            continue;
        }
        if (!displaced) {
            requireSimulationCondition(failures, false, (label + " " + displaced.error().reason).c_str());
            continue;
        }
        // Independent, reversible first-order work. The exact isentropic energy
        // also contains the positive second-order contribution K V strain²/2.
        const auto firstOrder = adiabatic::displace(masses, laws, state, strain).value();
        const double modulus = (state.pressurePascals - firstOrder.pressurePascals) / strain;
        maximum = std::max(maximum, modulus);
        const double actual = (result->pressurePascals - displaced->pressurePascals) / strain;
        requireSimulationNear(failures, label.c_str(), actual, modulus, 1.e-5 * modulus, "Pa");
        const double work =
            displaced->internalEnergyJoules - state.internalEnergyJoules + state.pressurePascals * change;
        const double secondOrder = .5 * modulus * strain * change;
        requireSimulationNear(failures, label.c_str(), work, secondOrder, 2.e-7, "J");
    }
    requireSimulationNear(failures, label.c_str(), result->bulkModulusPascals, maximum, 1.e-5 * maximum, "Pa");
}

void checkSection(int& failures, std::span<const ComponentLaw> laws, double entropy) {
    const double pressure = laws.back().solidusIntersectionPascals.value();
    const auto ambiguous = evaluateAtPressureAndEntropy(masses, laws, pressure, entropy);
    requireSimulationCondition(failures,
                               !ambiguous && ambiguous.error().failure == ThermodynamicFailure::ambiguousState,
                               "Pressure and entropy alone leave the two solids unresolved");
    // Interpolate between two regular S04 branches 1 Pa either side of the
    // intersection. Their deviation from constant-pressure work is quadratic.
    const auto left = evaluateAtPressureAndEntropy(masses, laws, pressure - 1., entropy).value();
    const auto right = evaluateAtPressureAndEntropy(masses, laws, pressure + 1., entropy).value();
    const double middle = std::midpoint(left.volumeCubicMeters, right.volumeCubicMeters);
    for (double strain : {-1.e-6, 0., 1.e-6}) {
        const double volume = middle * (1. + strain);
        const auto label =
            std::format("Three-phase isentrope with strain {} at {} Pa and {} J/(kg K)", strain, pressure, entropy);
        auto result = recoverIsentrope(masses, volume, entropy, strain < 0 ? 120.e9 : 160.e9);
        if (!result) {
            requireSimulationCondition(failures, false, (label + " " + result.error().reason).c_str());
            continue;
        }
        requireSimulationCondition(failures, result->pressurePascals == pressure && result->bulkModulusPascals == 0.,
                                   label.c_str());
        const double expected = left.internalEnergyJoules - pressure * (volume - left.volumeCubicMeters);
        requireSimulationNear(failures, label.c_str(), result->internalEnergyJoules, expected,
                              64 * std::numeric_limits<double>::epsilon() * expected, "J");
        const auto replay = recoverFromVolumeAndEnergy(masses, laws, volume, result->internalEnergyJoules);
        if (!replay) {
            requireSimulationCondition(failures, false, (label + " " + replay.error().reason).c_str());
            continue;
        }
        requireSimulationNear(failures, label.c_str(), replay->pressurePascals, pressure, .01, "Pa");
        requireSimulationNear(failures, label.c_str(), replay->specificEntropyJoulesPerKilogramKelvin, entropy, 1.e-9,
                              "J/(kg K)");
    }
    for (const auto* branch : {&left, &right}) {
        const auto result = recoverIsentrope(masses, branch->volumeCubicMeters, entropy, pressure);
        const auto label = std::format("Leaving the three-phase interval at {} Pa", branch->pressurePascals);
        if (!result) {
            requireSimulationCondition(failures, false, (label + " " + result.error().reason).c_str());
            continue;
        }
        requireSimulationCondition(failures, result->bulkModulusPascals > 0, label.c_str());
        requireSimulationNear(failures, label.c_str(), result->pressurePascals, branch->pressurePascals, .01, "Pa");
    }
}
} // namespace

void checkIsentropicVolumes(int& failures) {
    const std::array laws{ironLaw(), forsteriteLaw()};
    const auto reference =
        evaluateAtPressureAndTemperature(masses, laws, 0., 2400., {}, EvaluationPurpose::condensedReference).value();
    const auto entropy = reference.specificEntropyJoulesPerKilogramKelvin;
    for (double pressure : {15.520e9, 84.013e9, 148.54e9, 170.e9}) {
        checkPoint(failures, laws, evaluateAtPressureAndEntropy(masses, laws, pressure, entropy).value());
    }
    const double liquidus =
        laws.back().temperatureRange(24.e9, EvaluationPurpose::occupiedVolume)->transitionTemperaturesKelvin.back();
    for (double offset : {-.01, 0., .01}) {
        checkPoint(failures, laws, evaluateAtPressureAndTemperature(masses, laws, 24.e9, liquidus + offset).value());
    }
    checkSection(failures, laws, entropy);
    const auto surface = evaluateAtPressureAndEntropy(masses, laws, 1507., entropy).value();
    const auto recovered = recoverIsentrope(masses, surface.volumeCubicMeters, entropy, 0.);
    if (!recovered) {
        requireSimulationCondition(failures, false, recovered.error().reason.c_str());
    } else {
        requireSimulationNear(failures, "Recovering from a vacuum pressure hint at 2400 K reference",
                              recovered->pressurePascals, 1507., .01, "Pa");
        requireSimulationCondition(
            failures, recovered->bulkModulusPascals > 0 && !evaluateAtPressureAndEntropy(masses, laws, 1506., entropy),
            "Near the occupied limit only the compression slope is supported");
    }
    requireSimulationCondition(failures, !recoverIsentrope(masses, reference.volumeCubicMeters, entropy, 0.),
                               "A reference at 0 Pa cannot occupy the specified volume");
    requireSimulationCondition(failures,
                               !recoverIsentrope(masses, 0., entropy, 0.) &&
                                   !recoverIsentrope(masses, 1., std::numeric_limits<double>::quiet_NaN(), 0.) &&
                                   !recoverIsentrope(masses, 1., entropy, std::numeric_limits<double>::infinity()),
                               "Invalid isentrope volume, entropy and hint must fail");
}
} // namespace derivean::simulation::test
