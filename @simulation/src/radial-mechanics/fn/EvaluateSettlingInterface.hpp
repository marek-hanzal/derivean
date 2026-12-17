#pragma once

#include "radial-mechanics/schema/PrecomputedSpeciesPressure.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"

#include <cstddef>
#include <span>

namespace derivean::simulation::radialMechanics {

struct RadialInterfaceInputs {
    std::span<const double> innerSpeciesMassesKilograms;
    std::span<const double> outerSpeciesMassesKilograms;
    std::span<const thermodynamics::MaterialEquationOfState* const> speciesEquations;
    double innerPressurePascals = 0.0;
    double outerPressurePascals = 0.0;
    double innerTemperatureKelvin = 0.0;
    double outerTemperatureKelvin = 0.0;
    double innerViscosityPascalSeconds = 0.0;
    double outerViscosityPascalSeconds = 0.0;
    double innerThicknessMeters = 0.0;
    double outerThicknessMeters = 0.0;
    double radialLeverArmMeters = 0.0;
    double interfaceAreaSquareMeters = 0.0;
    double interfaceGravityMetersPerSecondSquared = 0.0;
    double substepDurationSeconds = 0.0;
    double maximumFractionPerSubstep = 0.45;
    double precomputedSaturationArgument = -1.0;
    std::span<const PrecomputedSpeciesPressure> interfaceSpeciesPressures{};
    std::span<const PrecomputedSpeciesPressure> innerCellSpeciesPressures{};
    std::span<const PrecomputedSpeciesPressure> outerCellSpeciesPressures{};
};

struct RadialInterfaceExchange {
    double advectedEnergyIntoInnerJoules = 0.0;
    double gravitationalHeatingJoules = 0.0;
    double settledDenseMassKilograms = 0.0;
    double maximumDrainageRatePerSecond = 0.0;
};

// Computes exact equal-volume buoyancy counter-exchange across one radial interface (Stevenson 1990;
// Rubie et al. 2003, 2007; Flasar & Birch 1973). Purely data-driven: dense species relative to the
// local mixture move outer -> inner while buoyant species counter-exchange inner -> outer.
// Writes signed mass transfers into deltaMassIntoInnerKilograms (+ into inner, - into outer).
[[nodiscard]] RadialInterfaceExchange evaluateRadialInterfaceExchange(const RadialInterfaceInputs& inputs,
                                                                      std::span<double> deltaMassIntoInnerKilograms);

} // namespace derivean::simulation::radialMechanics
