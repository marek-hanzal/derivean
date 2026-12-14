#include "mixture/Checks.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <limits>

namespace derivean::simulation::test::mixture {
namespace {
const std::array laws{ironLaw(), forsteriteLaw()};
constexpr double intersectionPascals = 140179993053.603;
constexpr double intersectionKelvin = 4773.999073814;

void checkExchangedPoint(int& failures) {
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
} // namespace

void checkSolidusIntersection(int& failures) {
    checkExchangedPoint(failures);
}
} // namespace derivean::simulation::test::mixture
