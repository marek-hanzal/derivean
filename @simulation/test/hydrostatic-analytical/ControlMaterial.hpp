#pragma once
#include "hydrostatic/schema/RadialInput.hpp"
#include <cmath>

namespace derivean::simulation::test::hydrostaticAnalytical {
enum class Control { incompressible, polytrope };
inline constexpr double uniformDensityKilogramsPerCubicMeter = 4000;
inline constexpr double pressureCoefficientPascalMetersToSixthPerKilogramSquared = 100;

inline std::expected<hydrostatic::MaterialResponse, thermodynamics::ThermodynamicError> constantDensity(
    const hydrostatic::MaterialRequest&) {
    return hydrostatic::MaterialResponse{1 / uniformDensityKilogramsPerCubicMeter, 0};
}

inline std::expected<hydrostatic::MaterialResponse, thermodynamics::ThermodynamicError> polytropicMaterial(
    const hydrostatic::MaterialRequest& request) {
    if (!(request.pressurePascals > 0) || !std::isfinite(request.pressurePascals)) {
        return std::unexpected(thermodynamics::ThermodynamicError{thermodynamics::ThermodynamicFailure::invalidInput,
                                                                  "The polytrope requires positive finite pressure"});
    }
    const double density =
        std::sqrt(request.pressurePascals / pressureCoefficientPascalMetersToSixthPerKilogramSquared);
    // At fixed entropy du = p d(rho) / rho^2. Choose u(0) = 0 for this control.
    return hydrostatic::MaterialResponse{1 / density,
                                         pressureCoefficientPascalMetersToSixthPerKilogramSquared * density};
}

inline hydrostatic::RadialInput controlInput(Control control, std::size_t shellCount, double massKilograms = 1.e22,
                                             double initialPressurePascals = 1.e9) {
    constexpr std::uint32_t controlComponent = 1;
    return {.inventory = {{controlComponent, massKilograms}},
            .layers = {{.outerMassFraction = 1,
                        .shellCount = shellCount,
                        .components = {{controlComponent, 1}},
                        .temperatureKelvin = 1000,
                        .spacing = control == Control::incompressible ? hydrostatic::ShellSpacing::uniformCubeRootMass
                                                                      : hydrostatic::ShellSpacing::refinedBoundaries}},
            .material = control == Control::incompressible ? constantDensity : polytropicMaterial,
            .initialCentralPressurePascals = initialPressurePascals,
            .maximumIterations = 128,
            .relativeTolerance = 1.e-11};
}
} // namespace derivean::simulation::test::hydrostaticAnalytical
