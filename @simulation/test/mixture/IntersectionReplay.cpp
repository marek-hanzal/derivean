#include "mixture/Checks.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <limits>

namespace derivean::simulation::test::mixture {
namespace {
void replay(int& failures, double ironKilograms, double silicateKilograms, double volume, double energy) {
    const std::array laws{ironLaw(), forsteriteLaw()};
    const world::ComponentMass masses[]{{laws.front().component, ironKilograms},
                                        {laws.back().component, silicateKilograms}};
    const auto inputs =
        std::format("{} kg Fe and {} kg silicate at {} m³ and {} J", ironKilograms, silicateKilograms, volume, energy);
    const auto state = recoverFromVolumeAndEnergy(masses, laws, volume, energy);
    if (!accepted(failures, state, inputs.c_str())) {
        return;
    }
    const auto& phases = state->components.back();
    const double fraction = phases.liquidMassKilograms / silicateKilograms;
    const auto boundary = laws.back().evaluate(state->pressurePascals, state->temperatureKelvin, state->purpose);
    if (boundary && boundary->intermediateSolid) {
        const double maximum = boundary->upper->liquidMassFraction;
        const LiquidMassFraction outside[]{{phases.component, std::nextafter(maximum, 1.)}};
        rejected(failures,
                 evaluateAtPressureAndTemperature(masses, laws, state->pressurePascals, state->temperatureKelvin,
                                                  {outside, energy}),
                 ThermodynamicFailure::invalidInput, inputs.c_str());
    }
    const LiquidMassFraction requested[]{{phases.component, fraction}};
    const auto repeated = evaluateAtPressureAndTemperature(
        masses, laws, state->pressurePascals, state->temperatureKelvin, {requested, state->internalEnergyJoules});
    if (accepted(failures, repeated, inputs.c_str())) {
        constexpr double rounding = std::numeric_limits<double>::epsilon();
        requireSimulationNear(failures, inputs.c_str(), repeated->volumeCubicMeters, volume, 32 * rounding * volume,
                              "m³");
        requireSimulationNear(failures, inputs.c_str(), repeated->internalEnergyJoules, energy, 16 * rounding * energy,
                              "J");
        requireSimulationNear(failures, inputs.c_str(), repeated->components.back().liquidMassKilograms,
                              phases.liquidMassKilograms, 2 * rounding * silicateKilograms, "kg liquid");
    }
}

void checkEqualSolidEnergies(int& failures) {
    // At 1 GPa each extra 100 cm³/kg accounts for 100 kJ/kg of enthalpy. Only volume separates the solids.
    constexpr ComponentLaw law{
        14,
        1.e9,
        1.e9,
        0.,
        [](double, EvaluationPurpose) -> std::expected<TemperatureRange, ThermodynamicError> {
            return TemperatureRange{2000, 2000, {2000}};
        },
        [](double, double, EvaluationPurpose) -> std::expected<ComponentEquilibrium, ThermodynamicError> {
            return ComponentEquilibrium{{0., 1.e-4, 0., 1.e5, 0.},
                                        PhaseProperties{1., 0., 3.e-4, 2.e5, 150.},
                                        PhaseProperties{0., 2.e-4, 0., 1.e5, 50.}};
        }};
    const std::array laws{law};
    const world::ComponentMass masses[]{{law.component, 1}};
    const LiquidMassFraction fractions[]{{law.component, .5}};
    rejected(failures, evaluateAtPressureAndTemperature(masses, laws, 1.e9, 2000., {fractions, 150000.}),
             ThermodynamicFailure::ambiguousState, "Two solids with identical energy require a volume constraint");
    for (double energy : {std::nextafter(150000., 0.), 150000., std::nextafter(150000., 2.e5)}) {
        const auto actual = recoverFromVolumeAndEnergy(masses, laws, .000225, energy);
        const auto inputs = std::format("1 kg, 225 cm³ and {} J at 1 GPa and 2000 K", energy);
        if (accepted(failures, actual, inputs.c_str())) {
            const auto& component = actual->components.front();
            requireSimulationNear(failures, inputs.c_str(), component.liquidMassKilograms, .5, 2.e-15, "kg liquid");
            requireSimulationNear(failures, inputs.c_str(),
                                  component.liquidVolumeCubicMeters + component.solidVolumeCubicMeters, .000225, 1.e-18,
                                  "m³");
        }
    }
}
} // namespace

void checkIntersectionReplay(int& failures) {
    replay(failures, .3, .7, .00016578229617972555, 6326006.173862718);
    replay(failures, .3, .7, .00016621052552478235, 6379124.05910442);
    replay(failures, .99, 1. - .99, 9.3635388098314872e-05, 4596035.8103179233);
    // Point 353, seed 42 + 2^56, amplitudes 0.0098771923669492296 and 0.015363925891997416.
    replay(failures, 1.6528621898453851e20, 3.895332384065538e20, 92261043008569520., 3.532613311284531e27);
    replay(failures, 1.6464205655479871e20, 3.9017740083629359e20, 92261043008569520., 3.5339046322184738e27);
    // Published graph samples, points 353 and 442, at amplitudes 0.0098771923669136209 and 0.0099989269757371629.
    replay(failures, 1.652862189845427e20, 3.895332384065496e20, 92261043008569520., 3.5326133112845227e27);
    replay(failures, 3.1964995987360199e20, 7.5271656674540847e20, 1.7832405283437213e17, 6.8298053426611945e27);
    // Upper edge of point 442 at amplitude 0.014529073925030358.
    replay(failures, 3.1871665031091297e20, 7.536498763080975e20, 1.7832405283437213e17, 6.8327005697845289e27);
    checkEqualSolidEnergies(failures);
}
} // namespace derivean::simulation::test::mixture
