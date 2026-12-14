#include "mixture/Checks.hpp"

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
    mixture::checkCompressible(failures);
    mixture::checkDiscontinuities(failures);
    mixture::checkRejections(failures);
    return failures;
}
} // namespace derivean::simulation::test
