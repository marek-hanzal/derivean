#include "mixture/Checks.hpp"

namespace derivean::simulation::test::mixture {
namespace {
// Invented Gibbs potentials from docs/mixture.md. Internal algebra uses GPa, cm³/kg, K and kJ/kg.
template <bool second, int referenceShift = 0> constexpr ComponentLaw analyticLaw() {
    return {second ? 57U : 31U,
            1e5,
            4e9,
            -3e6,
            [](double pressure, EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
                const double transition = (second ? 2300 : 2000) + (second ? 25 : 100) * (pressure / 1e9 - 0.25);
                return TemperatureRange{1000, 3000, {transition}};
            },
            [](double pressure, double temperature,
               EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
                constexpr double volume = second ? 120 : 250;
                constexpr double compliance = second ? 3 : 5;
                constexpr double expansion = second ? 0.005 : 0.01;
                constexpr double heatCapacity = second ? 0.75 : 1;
                constexpr double entropyChange = second ? 0.16 : 0.2;
                constexpr double volumeChange = second ? 4 : 20;
                constexpr double referenceMelting = second ? 2300 : 2000;
                const double compression = pressure / 1e9 - 0.25;
                const double warming = temperature - 2000;
                const double transition = referenceMelting + (volumeChange / entropyChange) * compression;
                const double specificVolume = volume - compliance * compression + expansion * warming;
                const double entropy = heatCapacity * std::log(temperature / 2000) - expansion * compression;
                const double potential = (second ? -100 : 0) + referenceShift + 0.25 * volume + volume * compression -
                                         compliance * compression * compression / 2 +
                                         expansion * compression * warming +
                                         heatCapacity * (warming - temperature * std::log(temperature / 2000));
                const double energy = potential + temperature * entropy - (pressure / 1e9) * specificVolume;
                const PhaseProperties solid{0, specificVolume * 1e-6, 0, energy * 1000, entropy * 1000};
                const PhaseProperties liquid{1, 0, (specificVolume + volumeChange) * 1e-6,
                                             (energy + referenceMelting * entropyChange - 0.25 * volumeChange) * 1000,
                                             (entropy + entropyChange) * 1000};
                if (temperature == transition) {
                    return ComponentEquilibrium{solid, liquid};
                }
                return ComponentEquilibrium{temperature < transition ? solid : liquid};
            }};
}

constexpr ComponentLaw laws[]{analyticLaw<true>(), analyticLaw<false>()};
constexpr world::ComponentMass pure[]{{31, 1}};
constexpr world::ComponentMass mixture[]{{57, 0.3}, {31, 0.7}};

void compare(int& failures, const State& result, double pressure, double temperature, double fraction,
             const char* inputs) {
    if (!accepted(failures, result, inputs)) {
        return;
    }
    const auto& phases = result->components.at(0);
    requireSimulationNear(failures, inputs, result->pressurePascals, pressure, 0.002, "Pa");
    requireSimulationNear(failures, inputs, result->temperatureKelvin, temperature, 2e-8, "K");
    requireSimulationNear(failures, inputs,
                          phases.liquidMassKilograms / (phases.liquidMassKilograms + phases.solidMassKilograms),
                          fraction, 1e-10, "liquid mass fraction");
}

void checkIsochore(int& failures) {
    compare(failures, recoverFromVolumeAndEnergy(pure, laws, 250e-6, 0), 0.25e9, 2000, 0,
            "Start and return at 250 cm³, 0 J");
    const auto heated = recoverFromVolumeAndEnergy(pure, laws, 250e-6, 197500);
    compare(failures, heated, 1470411827.847958, 2122.041182784796, 0.244082365569592, "250 cm³ with 197500 J added");
    if (heated) {
        requireSimulationCondition(failures,
                                   heated->volumeCubicMeters == 250e-6 && heated->internalEnergyJoules == 197500 &&
                                       heated->densityKilogramsPerCubicMeter == 4000,
                                   "Preserve supplied inventory and density on the isochore");
    }
    // q = 0, +/-100 K in the independently reduced branch equations.
    compare(failures, recoverFromVolumeAndEnergy(pure, laws, 249e-6, -99750), 0.25e9, 1900, 0,
            "249 cm³ solid with -99750 J");
    compare(failures, recoverFromVolumeAndEnergy(pure, laws, 271e-6, 494750), 0.25e9, 2100, 1,
            "271 cm³ liquid with 494750 J");
    for (double temperature : {std::nextafter(2000.0, 0.0), std::nextafter(2000.0, 3000.0)}) {
        compare(failures, evaluateAtPressureAndTemperature(pure, laws, 0.25e9, temperature), 0.25e9, temperature,
                temperature < 2000 ? 0 : 1, "Adjacent sides of melting temperature");
    }
}

void checkAdditivity(int& failures) {
    const auto original = recoverFromVolumeAndEnergy(mixture, laws, 214.825e-6, 119131.25);
    compare(failures, original, 750e6, 2050, 0.4, "0.7 kg A, 0.3 kg B, 214.825 cm³, 119131.25 J");
    compare(failures, recoverFromVolumeAndEnergy(mixture, laws, 213.825e-6, 119131.25), 883418797.585449,
            2063.34187975854, 0.362402623673453, "One cm³ excess volume");
    compare(failures, recoverFromVolumeAndEnergy(mixture, laws, 214.825e-6, 118131.25), 743235970.474611,
            2049.32359704746, 0.398284835370348, "One kJ excess energy");
    const ComponentLaw shifted[]{analyticLaw<false, -1000>(), analyticLaw<true>()};
    compare(failures, recoverFromVolumeAndEnergy(mixture, shifted, 214.825e-6, -580868.75), 750e6, 2050, 0.4,
            "A energy origin shifted by -1 MJ/kg");
    const LiquidMassFraction fraction[]{{31, 0.4}};
    const auto forward = evaluateAtPressureAndTemperature(mixture, laws, 750e6, 2050, {fraction, 119131.25});
    if (accepted(failures, forward, "Compound fraction and total energy constraints")) {
        requireSimulationNear(failures, "Additive volume", forward->volumeCubicMeters, 214.825e-6, 1e-18, "m³");
        requireSimulationNear(failures, "Net entropy", forward->specificEntropyJoulesPerKilogramKelvin,
                              925 * std::log(2050.0 / 2000) - 4.25 + 56, 1e-10, "J/(kg K)");
    }
    for (double scale : {0.5, 1.0, 2.0}) {
        const world::ComponentMass scaled[]{{31, 0.7 * scale}, {57, 0.3 * scale}};
        const auto result = recoverFromVolumeAndEnergy(scaled, laws, 214.825e-6 * scale, 119131.25 * scale);
        compare(failures, result, 750e6, 2050, 0.4, "Homogeneous split and recombination");
        if (result && original) {
            requireSimulationCondition(failures,
                                       result->densityKilogramsPerCubicMeter == original->densityKilogramsPerCubicMeter,
                                       "Density invariant under scaling");
            const auto& first = result->components.at(0);
            const auto& second = result->components.at(1);
            requireSimulationCondition(
                failures, first.component == 31 && second.component == 57 && second.liquidMassKilograms == 0,
                "Stable component order, B remains solid");
            requireSimulationNear(failures, "A mass", first.solidMassKilograms + first.liquidMassKilograms, 0.7 * scale,
                                  5e-16, "kg");
            requireSimulationNear(failures, "B mass", second.solidMassKilograms, 0.3 * scale, 5e-16, "kg");
            requireSimulationNear(failures, "Partial volumes",
                                  first.solidVolumeCubicMeters + first.liquidVolumeCubicMeters +
                                      second.solidVolumeCubicMeters,
                                  214.825e-6 * scale, 5e-18, "m³");
        }
    }
}

void checkPressureLimits(int& failures) {
    constexpr world::ComponentMass second[]{{57, 1}};
    // Reduced solid branch of B at 2150 K and at its 1000 K lower domain boundary.
    compare(failures, recoverFromVolumeAndEnergy(second, laws, 0.00011789978999999999, 4165.7495073499849), 1200070000,
            2150, 0, "Low signed energy with a distant pressure trial");
    compare(failures, recoverFromVolumeAndEnergy(second, laws, 105.2499625e-6, -846718.6812497656), 3500012500, 1000, 0,
            "Temperature floor with an intermediate pressure outside the enthalpy range");
}

void checkEnergyResolution(int& failures) {
    constexpr world::ComponentMass second[]{{57, 1}};
    // Evaluate the reduced solid equations at the midpoint between doubles bracketing U=0.
    // In kJ, U = -100 - 9.25 q + 1.5 q² + (0.74875 - 0.005 q)(T - 2000).
    ComponentLaw narrow[]{analyticLaw<true>()};
    narrow[0].temperatureRange = [](double, EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
        return TemperatureRange{2127.5, 2132.5};
    };
    compare(failures, recoverFromVolumeAndEnergy(second, laws, 0.0001214003321003214, 1.04725145320117e-10), 1e5,
            2130.12642006428, 0, "Solid B at 100 kPa, halfway between temperatures near zero energy");
    compare(failures, recoverFromVolumeAndEnergy(second, laws, 0.00012140003920045227, 1.6492486793140416e-10), 2e5,
            2130.1278400904534, 0, "Solid B at 200 kPa, halfway between temperatures near zero energy");
    compare(failures, recoverFromVolumeAndEnergy(second, narrow, 0.00012140003920045227, 1.6492486793140416e-10), 2e5,
            2130.1278400904534, 0, "Same 200 kPa state on a five kelvin branch");
}

void checkRestrictedRange(int& failures) {
    // At 0.75 GPa, 2050 K and x=0.4, the reduced equations give 256 cm³ and 198875 J.
    ComponentLaw restricted[]{analyticLaw<false>()};
    restricted[0].temperatureRange =
        [](double pressure, EvaluationPurpose purpose) -> std::expected<TemperatureRange, ThermodynamicError> {
        if (pressure < 0.45e9 || pressure > 0.95e9) {
            return std::unexpected(
                ThermodynamicError{ThermodynamicFailure::unsupportedState, "No valid temperatures at trial pressure"});
        }
        return analyticLaw<false>().temperatureRange(pressure, purpose);
    };
    compare(failures, recoverFromVolumeAndEnergy(pure, restricted, 256e-6, 198875), 750e6, 2050, 0.4,
            "Both pressure ends uncovered, supported interior");
    restricted[0].temperatureRange =
        [](double pressure, EvaluationPurpose purpose) -> std::expected<TemperatureRange, ThermodynamicError> {
        if (pressure < 0.45e9 || pressure > 0.95e9) {
            return TemperatureRange{1200, 1550};
        }
        return analyticLaw<false>().temperatureRange(pressure, purpose);
    };
    compare(failures, recoverFromVolumeAndEnergy(pure, restricted, 256e-6, 198875), 750e6, 2050, 0.4,
            "Both pressure ends too cold, supported interior");
}

void checkAlternativeInterval(int& failures) {
    ComponentLaw bounded[]{analyticLaw<false>()};
    bounded[0].temperatureRange = [](double pressure,
                                     EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
        const double gigapascals = pressure / 1e9;
        if (gigapascals < 0.2) {
            return std::unexpected(
                ThermodynamicError{ThermodynamicFailure::unsupportedState, "No state below 0.2 GPa"});
        }
        const double offset = gigapascals - 1;
        return TemperatureRange{1000, 2000 + 0.2 * gigapascals + offset * offset * offset};
    };
    bounded[0].evaluate = [](double pressure, double temperature,
                             EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
        const double gigapascals = pressure / 1e9;
        return ComponentEquilibrium{{0, (250 - 5 * gigapascals) * 1e-6, 0,
                                     1000 * (temperature - 2000) + 2500 * gigapascals * gigapascals,
                                     1000 * std::log(temperature / 2000)}};
    };
    // H requires T = 2000 + 2.5 (1 - p)² with p in GPa. At 2 GPa this exceeds the ceiling,
    // but V = 245 cm³ fixes p = 1 GPa inside the interval whose low end rejects all states.
    compare(failures, recoverFromVolumeAndEnergy(pure, bounded, 245e-6, 2500), 1e9, 2000, 0,
            "Alternative pressure interval with one missing and one temperature-limited endpoint");
    rejected(failures, recoverFromVolumeAndEnergy(pure, bounded, 249.5e-6, 25), ThermodynamicFailure::unsupportedState,
             "The pressure required for 249.5 cm³ is below the 0.2 GPa limit");
}

void checkTrace(int& failures) {
    for (double trace : {0.5, 1e-4, 1e-10, 1e-18, 0.0}) {
        const world::ComponentMass sample[]{{31, 1}, {57, trace}};
        const double volume = 249e-6 + trace * 119.5e-6;
        const double energy = -99750 - trace * 174875;
        const auto state = recoverFromVolumeAndEnergy(sample, laws, volume, energy);
        compare(failures, state, 0.25e9, 1900, 0, "Trace to pure A at 1900 K");
        if (state) {
            requireSimulationCondition(
                failures,
                trace == 0 ? state->components.size() == 1
                           : state->components.size() == 2 && state->components.back().solidMassKilograms == trace,
                "Preserve every positive trace even below one unit in the last place of total mass");
        }
    }
}
} // namespace

void checkCompressible(int& failures) {
    checkIsochore(failures);
    checkPressureLimits(failures);
    checkEnergyResolution(failures);
    checkRestrictedRange(failures);
    checkAlternativeInterval(failures);
    checkAdditivity(failures);
    checkTrace(failures);
}
} // namespace derivean::simulation::test::mixture
