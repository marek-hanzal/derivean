#include "motion-material/IsentropicVolumeChecks.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "isentropic/fn/RecoverIsentrope.hpp"
#include "motion-material/AdiabaticChecks.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>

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

void checkSection(int& failures, std::span<const ComponentLaw> laws) {
    // At fixed s the three-phase interval permits volume changes at constant p.
    constexpr std::array stocks{world::ComponentMass{ironComponent, 1.6527180092269252e20},
                                world::ComponentMass{forsteriteComponent, 3.8954765646839978e20}};
    const auto state = recoverFromVolumeAndEnergy(stocks, laws, 92261043008569520., 3.5326422144683074e27).value();
    const double entropy = state.specificEntropyJoulesPerKilogramKelvin;
    const auto ambiguous = evaluateAtPressureAndEntropy(stocks, laws, state.pressurePascals, entropy);
    requireSimulationCondition(failures,
                               !ambiguous && ambiguous.error().failure == ThermodynamicFailure::ambiguousState,
                               "Pressure and entropy alone leave the two solids unresolved");
    for (double strain : {-1.e-6, 0., 1.e-6}) {
        const double change = state.volumeCubicMeters * strain;
        const auto label = std::format("Three-phase isentrope with strain {}", strain);
        auto result = recoverIsentrope(stocks, state.volumeCubicMeters + change, entropy, strain < 0 ? 120.e9 : 160.e9);
        if (!result) {
            requireSimulationCondition(failures, false, (label + " " + result.error().reason).c_str());
            continue;
        }
        requireSimulationCondition(failures,
                                   result->pressurePascals == laws.back().solidusIntersectionPascals &&
                                       result->bulkModulusPascals == 0.,
                                   label.c_str());
        const double expected = state.internalEnergyJoules - state.pressurePascals * change;
        requireSimulationNear(failures, label.c_str(), result->internalEnergyJoules, expected,
                              64 * std::numeric_limits<double>::epsilon() * expected, "J");
        const auto replay =
            recoverFromVolumeAndEnergy(stocks, laws, state.volumeCubicMeters + change, result->internalEnergyJoules)
                .value();
        requireSimulationNear(failures, label.c_str(), replay.specificEntropyJoulesPerKilogramKelvin, entropy, 1.e-9,
                              "J/(kg K)");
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
    checkSection(failures, laws);
    requireSimulationCondition(failures, !recoverIsentrope(masses, reference.volumeCubicMeters, entropy, 0.),
                               "A reference at 0 Pa cannot occupy the specified volume");
    requireSimulationCondition(failures,
                               !recoverIsentrope(masses, 0., entropy, 0.) &&
                                   !recoverIsentrope(masses, 1., std::numeric_limits<double>::quiet_NaN(), 0.) &&
                                   !recoverIsentrope(masses, 1., entropy, std::numeric_limits<double>::infinity()),
                               "Invalid isentrope volume, entropy and hint must fail");
}
} // namespace derivean::simulation::test
