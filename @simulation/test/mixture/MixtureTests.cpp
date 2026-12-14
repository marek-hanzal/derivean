#include "mixture/Checks.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <limits>

namespace derivean::simulation::test {
namespace mixture {
namespace {
constexpr world::ComponentMass point[]{{19, 1}};
constexpr ComponentLaw handCalculation[]{
    {19, 1e8, 1e8, 0,
     [](double, EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
         return TemperatureRange{1800, 1800, {1800}};
     },
     [](double, double, EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
         return ComponentEquilibrium{{0, 300e-6, 0, 0, 0},
                                     PhaseProperties{1, 0, 350e-6, 400000 - 1e8 * 50e-6, 400000.0 / 1800}};
     }}};

void checkManual(int& failures, const State& result, double share, double cubicCentimeters, double joules,
                 const char* direction) {
    const auto inputs = std::format("{} 1 kg, 100 MPa, 1800 K, fraction {}, {} J", direction, share, joules);
    if (!accepted(failures, result, inputs.c_str())) {
        return;
    }
    const auto& phases = result->components.at(0);
    requireSimulationNear(failures, inputs.c_str(), result->volumeCubicMeters * 1e6, cubicCentimeters, 1e-12, "cm³");
    requireSimulationNear(failures, inputs.c_str(), result->internalEnergyJoules, joules, 1e-9, "J");
    requireSimulationNear(failures, inputs.c_str(), phases.liquidMassKilograms, share, 1e-14, "kg liquid");
    requireSimulationNear(failures, inputs.c_str(), phases.solidMassKilograms, 1 - share, 1e-14, "kg solid");
    requireSimulationNear(failures, inputs.c_str(), phases.liquidVolumeCubicMeters * 1e6, 350 * share, 1e-12,
                          "cm³ liquid");
    requireSimulationNear(failures, inputs.c_str(), phases.solidVolumeCubicMeters * 1e6, 300 * (1 - share), 1e-12,
                          "cm³ solid");
    requireSimulationNear(failures, inputs.c_str(),
                          result->internalEnergyJoules + 1e8 * (result->volumeCubicMeters - 300e-6), 400000 * share,
                          1e-9, "J enthalpy increase");
    if (share == 0.5) {
        requireSimulationNear(failures, inputs.c_str(), phases.liquidVolumeCubicMeters / result->volumeCubicMeters,
                              7.0 / 13, 1e-14, "volume fraction");
    }
}

// Fixed occupied inventories keep the inverse inputs independent of initialization (docs/mixture.md).
void checkOccupiedLimits(int& failures) {
    const auto iron = ironLaw();
    const auto silicate = forsteriteLaw();
    const ComponentLaw laws[]{iron, silicate};
    const auto verify = [&](double ironKilograms, double pressurePascals, double temperatureKelvin,
                            double volumeCubicMeters, double internalEnergyJoules) {
        const world::ComponentMass masses[]{{iron.component, ironKilograms}, {silicate.component, 1 - ironKilograms}};
        const auto inputs =
            std::format("{} kg Fe in 1 kg, {} m³ and {} J", ironKilograms, volumeCubicMeters, internalEnergyJoules);
        const auto result = recoverFromVolumeAndEnergy(masses, laws, volumeCubicMeters, internalEnergyJoules);
        if (!accepted(failures, result, inputs.c_str())) {
            return;
        }
        requireSimulationNear(failures, inputs.c_str(), result->pressurePascals, pressurePascals, 0.05, "Pa");
        requireSimulationNear(failures, inputs.c_str(), result->temperatureKelvin, temperatureKelvin, 1e-6, "K");
        requireSimulationCondition(failures,
                                   result->volumeCubicMeters == volumeCubicMeters &&
                                       result->internalEnergyJoules == internalEnergyJoules,
                                   inputs.c_str());
        requireSimulationCondition(
            failures, result->components.size() == (ironKilograms > 0 && ironKilograms < 1 ? 2U : 1U), inputs.c_str());
        double volume = 0;
        for (const auto& component : result->components) {
            const double mass = component.component == iron.component ? ironKilograms : 1 - ironKilograms;
            requireSimulationNear(failures, inputs.c_str(),
                                  component.solidMassKilograms + component.liquidMassKilograms, mass,
                                  2 * std::numeric_limits<double>::epsilon() * mass, "kg");
            volume += component.solidVolumeCubicMeters + component.liquidVolumeCubicMeters;
        }
        requireSimulationNear(failures, inputs.c_str(), volume, volumeCubicMeters,
                              34 * std::numeric_limits<double>::epsilon() * volumeCubicMeters, "m³");
    };
    verify(0.3, 2e9, 1001, 0.00025747926934844949, -973403.54477851419);
    verify(0, 1e5, 2163, 0.00033949733320089051, -3.9442379471368385);
    verify(1, 1e9, 2550, 0.00015247895784403412, 2078154.1113402934);
    verify(0.3, 100, 1573.8812157191605, 0.00027054716851778257, -265595.66364918463);
    verify(0.3, 10000, 1573.8826379317447, 0.00027054715991148113, -265594.22072702652);
    verify(0.3, 1e7, 1575.3138982009646, 0.00027055353699248058, -263976.09141603688);
    verify(0.95, 2.32e9, 2616, 0.00016067106317716706, 2063337.7241244472);
    verify(1, 1.28e9, 2564, 0.00015199056117878144, 2078691.1978412007);
    verify(1 - 1e-12, 1e9, 1001, 0.00012993279561505098, 583300.55023841676);
    verify(0, 23e9, 1905.2029584817828, 0.00025053020851484515, 82457.394488205682);
    verify(1, 70e9, 6000, 0.00011360398962605789, 4526904.7089040065);
    verify(0.3, 2000, 2400, 0.00031640707363660348, 1585639.0884488795);

    const world::ComponentMass metal[]{{iron.component, 1}};
    const world::ComponentMass blend[]{{iron.component, 0.3}, {silicate.component, 0.7}};
    using enum ThermodynamicFailure;
    const auto cooler = recoverFromVolumeAndEnergy(metal, laws, 0.00015199056117878144, 2078690.1978412007);
    if (accepted(failures, cooler, "One joule below the 1.28 GPa Fe ceiling")) {
        requireSimulationCondition(failures, cooler->temperatureKelvin < 2564, "Cooling Fe lowers temperature");
    }
    rejected(failures, recoverFromVolumeAndEnergy(metal, laws, 0.00015199056117878144, 2078692.1978412007),
             unsupportedState, "One extra joule at the 1.28 GPa, 2564 K volume");
    rejected(failures, recoverFromVolumeAndEnergy(metal, laws, 0.00011360398962605789, 4526905.7089040065),
             unsupportedState, "One extra joule at the 70 GPa, 6000 K volume");
    rejected(failures, evaluateAtPressureAndTemperature(metal, laws, 1e9, std::nextafter(2550., 2600.)),
             unsupportedState, "One representable temperature above the 1 GPa Fe ceiling");
    rejected(failures, evaluateAtPressureAndTemperature(blend, laws, 2e9, std::nextafter(1000., 0.)), unsupportedState,
             "One representable temperature below the 2 GPa mixture floor");
    rejected(failures, evaluateAtPressureAndTemperature(blend, laws, 1000, 2400), unsupportedState,
             "Insufficient occupied pressure for 30/70 at 2400 K");
}

void checkIsobar(int& failures) {
    constexpr double shares[]{0, 0.5, 1, 0.5, 0};
    constexpr double volumes[]{300, 325, 350, 325, 300};
    constexpr double energies[]{0, 197500, 395000, 197500, 0};
    for (std::size_t index = 0; index < std::size(shares); ++index) {
        const LiquidMassFraction fraction[]{{19, shares[index]}};
        checkManual(failures, evaluateAtPressureAndTemperature(point, handCalculation, 1e8, 1800, {fraction}),
                    shares[index], volumes[index], energies[index], "Specified fraction");
        checkManual(failures,
                    evaluateAtPressureAndTemperature(point, handCalculation, 1e8, 1800,
                                                     {.internalEnergyJoules = energies[index]}),
                    shares[index], volumes[index], energies[index], "Specified internal energy");
        checkManual(failures,
                    recoverFromVolumeAndEnergy(point, handCalculation, volumes[index] * 1e-6, energies[index]),
                    shares[index], volumes[index], energies[index], "Occupied volume and energy");
    }
    const auto missing = evaluateAtPressureAndTemperature(point, handCalculation, 1e8, 1800);
    rejected(failures, missing, ThermodynamicFailure::ambiguousState, "Missing split on melting boundary");
    requireSimulationCondition(failures, !missing && missing.error().components == std::vector<std::uint32_t>{19},
                               "Missing split identifies key 19");
    const LiquidMassFraction half[]{{19, 0.5}};
    rejected(failures, evaluateAtPressureAndTemperature(point, handCalculation, 1e8, 1800, {half, 200000}),
             ThermodynamicFailure::invalidInput, "Enthalpy supplied as internal energy");
    rejected(failures,
             evaluateAtPressureAndTemperature(point, handCalculation, 1e8, 1800,
                                              {.internalEnergyJoules = std::nextafter(395000.0, 400000.0)}),
             ThermodynamicFailure::invalidInput, "Energy above upper endpoint by one unit in last place");
}
} // namespace
} // namespace mixture

int runMixtureTests() {
    int failures = 0;
    mixture::checkIsobar(failures);
    mixture::checkOccupiedLimits(failures);
    mixture::checkSolidusIntersection(failures);
    mixture::checkIntersectionReplay(failures);
    mixture::checkCompressible(failures);
    mixture::checkDiscontinuities(failures);
    mixture::checkRejections(failures);
    return failures;
}
} // namespace derivean::simulation::test
