#include "mixture/Checks.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <limits>

namespace derivean::simulation::test::mixture {
namespace {
constexpr double intersectionPascals = 140179993053.603;
constexpr double intersectionKelvin = 4773.999073814;

void checkExchangedPoint(int& failures) {
    const std::array laws{ironLaw(), forsteriteLaw()};
    // S08 seed 42 + 2^56, eight shells, one refinement, 1% at 3000 km. See docs/initial-reference.md.
    constexpr double ironKilograms = 1.6527180092269252e20;
    constexpr double silicateKilograms = 3.8954765646839978e20;
    constexpr double volumeCubicMeters = 92261043008569520.;
    constexpr double internalEnergyJoules = 3.5326422144683074e27;
    const world::ComponentMass masses[]{{laws.front().component, ironKilograms},
                                        {laws.back().component, silicateKilograms}};
    const auto inputs = std::format("Point 353, {} kg Fe and {} kg silicate, {} m³ and {} J", ironKilograms,
                                    silicateKilograms, volumeCubicMeters, internalEnergyJoules);
    const auto state = recoverFromVolumeAndEnergy(masses, laws, volumeCubicMeters, internalEnergyJoules);
    if (!accepted(failures, state, inputs.c_str())) {
        return;
    }
    const auto& iron = state->components.front();
    const auto& silicate = state->components.back();
    const double fraction = silicate.liquidMassKilograms / silicateKilograms;
    requireSimulationNear(failures, inputs.c_str(), state->pressurePascals, intersectionPascals, .05, "Pa");
    requireSimulationNear(failures, inputs.c_str(), state->temperatureKelvin, intersectionKelvin, 1.e-6, "K");
    requireSimulationNear(failures, inputs.c_str(), fraction, .785622108665, 1.e-10, "kg/kg");
    requireSimulationCondition(failures,
                               iron.liquidMassKilograms == ironKilograms &&
                                   state->volumeCubicMeters == volumeCubicMeters &&
                                   state->internalEnergyJoules == internalEnergyJoules,
                               inputs.c_str());
    constexpr double rounding = std::numeric_limits<double>::epsilon();
    requireSimulationNear(failures, inputs.c_str(), silicate.solidMassKilograms + silicate.liquidMassKilograms,
                          silicateKilograms, 2 * rounding * silicateKilograms, "kg");
    requireSimulationNear(failures, inputs.c_str(),
                          iron.liquidVolumeCubicMeters + silicate.solidVolumeCubicMeters +
                              silicate.liquidVolumeCubicMeters,
                          volumeCubicMeters, 34 * rounding * volumeCubicMeters, "m³");
    requireSimulationNear(failures, inputs.c_str(),
                          ironKilograms * iron.specificInternalEnergyJoulesPerKilogram +
                              silicateKilograms * silicate.specificInternalEnergyJoulesPerKilogram,
                          internalEnergyJoules, 256 * rounding * state->pressurePascals * volumeCubicMeters, "J");
    const LiquidMassFraction fractions[]{{silicate.component, fraction}};
    const auto forward = evaluateAtPressureAndTemperature(masses, laws, state->pressurePascals,
                                                          state->temperatureKelvin, {fractions, internalEnergyJoules});
    if (accepted(failures, forward, inputs.c_str())) {
        requireSimulationNear(failures, inputs.c_str(), forward->volumeCubicMeters, volumeCubicMeters,
                              32 * rounding * volumeCubicMeters, "m³");
        requireSimulationNear(failures, inputs.c_str(), forward->specificEntropyJoulesPerKilogramKelvin,
                              state->specificEntropyJoulesPerKilogramKelvin, 1.e-9, "J/(kg K)");
    }
}

void checkEdges(int& failures) {
    const std::array laws{forsteriteLaw()};
    const auto& law = laws.front();
    const world::ComponentMass masses[]{{law.component, 1}};
    constexpr auto occupied = EvaluationPurpose::occupiedVolume;
    const auto crossing = law.solidusIntersectionPascals;
    requireSimulationCondition(failures, crossing.has_value(),
                               "Expected an intersection of the deep solid transition and solidus");
    if (!crossing) {
        return;
    }
    const double pressure = *crossing;
    const double temperature = law.temperatureRange(pressure, occupied).value().transitionTemperaturesKelvin.front();
    const auto phases = law.evaluate(pressure, temperature, occupied).value();
    const auto& hot = phases.upper.value();
    const auto& middle = phases.intermediateSolid.value();
    const auto inputs = std::format("1 kg Mg2SiO4 at {} Pa and {} K", pressure, temperature);
    const auto volume = [](const PhaseProperties& phase) {
        return phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram;
    };
    for (const auto& solid : {phases.lower, middle}) {
        const double latent =
            hot.specificInternalEnergyJoulesPerKilogram - solid.specificInternalEnergyJoulesPerKilogram;
        const double entropy =
            hot.specificEntropyJoulesPerKilogramKelvin - solid.specificEntropyJoulesPerKilogramKelvin;
        requireSimulationNear(failures, inputs.c_str(), latent + pressure * (volume(hot) - volume(solid)),
                              temperature * entropy, 2.e-6, "J/kg");
        for (const double share : {0., .25, .5, .9375, 1.}) {
            const double fraction = share * hot.liquidMassFraction;
            const double energy = std::lerp(solid.specificInternalEnergyJoulesPerKilogram,
                                            hot.specificInternalEnergyJoulesPerKilogram, share);
            const auto label = std::format("{} melt endpoint share {} and {} J", inputs, share, energy);
            const LiquidMassFraction fractions[]{{law.component, fraction}};
            const auto forward =
                evaluateAtPressureAndTemperature(masses, laws, pressure, temperature, {fractions, energy});
            if (!accepted(failures, forward, label.c_str())) {
                continue;
            }
            requireSimulationNear(failures, label.c_str(), forward->volumeCubicMeters,
                                  std::lerp(volume(solid), volume(hot), share), 1.e-18, "m³");
            const auto state = recoverFromVolumeAndEnergy(masses, laws, forward->volumeCubicMeters, energy);
            if (accepted(failures, state, label.c_str())) {
                const double actual = state->components.front().liquidMassKilograms;
                requireSimulationCondition(
                    failures, state->pressurePascals == pressure && state->temperatureKelvin == temperature,
                    label.c_str());
                requireSimulationNear(failures, label.c_str(), actual, fraction, 1.e-12, "kg liquid");
                const LiquidMassFraction recovered[]{{law.component, actual}};
                accepted(failures,
                         evaluateAtPressureAndTemperature(masses, laws, state->pressurePascals,
                                                          state->temperatureKelvin, {recovered, energy}),
                         label.c_str());
            }
            if (share == .5) {
                const double outside = std::nextafter(energy, solid.specificInternalEnergyJoulesPerKilogram ==
                                                                      middle.specificInternalEnergyJoulesPerKilogram
                                                                  ? 0.
                                                                  : 1.e7);
                rejected(failures,
                         evaluateAtPressureAndTemperature(masses, laws, pressure, temperature, {fractions, outside}),
                         ThermodynamicFailure::invalidInput, (label + " one spacing outside").c_str());
            }
        }
    }
    for (double adjacent : {std::nextafter(pressure, 0.), std::nextafter(pressure, 2 * pressure)}) {
        const auto range = law.temperatureRange(adjacent, occupied).value();
        requireSimulationCondition(
            failures, range.transitionTemperaturesKelvin.size() == (adjacent < pressure ? 3U : 2U), inputs.c_str());
        for (const auto boundary : range.transitionTemperaturesKelvin) {
            const auto state = law.evaluate(adjacent, boundary, occupied);
            requireSimulationCondition(failures, state && !state->intermediateSolid, inputs.c_str());
        }
    }
    for (double adjacent : {std::nextafter(temperature, 0.), std::nextafter(temperature, 2 * temperature)}) {
        const auto state = law.evaluate(pressure, adjacent, occupied);
        requireSimulationCondition(failures,
                                   state && !state->upper && !state->intermediateSolid &&
                                       (state->lower.liquidMassFraction > 0) == (adjacent > temperature),
                                   inputs.c_str());
    }
}

void checkNonUnique(int& failures) {
    // All endpoints have identical specific volume. At 2000 K, 100 kJ/kg supplies 50 J/(kg K).
    constexpr ComponentLaw degenerate{
        14,
        1.e8,
        1.e8,
        0.,
        [](double, EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
            return TemperatureRange{2000, 2000, {2000}};
        },
        [](double, double, EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
            return ComponentEquilibrium{{0., 1.e-4, 0., 0., 0.},
                                        PhaseProperties{1., 0., 1.e-4, 2.e5, 100.},
                                        PhaseProperties{0., 1.e-4, 0., 1.e5, 50.}};
        }};
    const std::array laws{degenerate};
    const world::ComponentMass masses[]{{degenerate.component, 1}};
    rejected(failures, recoverFromVolumeAndEnergy(masses, laws, 1.e-4, 1.e5), ThermodynamicFailure::ambiguousState,
             "Middle solid and equal split between extremes have identical inventories");
    rejected(failures, recoverFromVolumeAndEnergy(masses, laws, 1.1e-4, 1.e5), ThermodynamicFailure::unsupportedState,
             "No common volume at the only supported pressure");
}
} // namespace

void checkSolidusIntersection(int& failures) {
    checkEdges(failures);
    checkNonUnique(failures);
    checkExchangedPoint(failures);
}
} // namespace derivean::simulation::test::mixture
