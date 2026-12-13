#pragma once

#include "atmosphere/constant/FormationEnthalpy.hpp"
#include "chemistry/constant/StandardState.hpp"
#include "gas-thermodynamics/constant/GlennCoefficients.hpp"
#include "gas-thermodynamics/schema/GasProperties.hpp"

#include <cmath>
#include <optional>

namespace derivean::simulation::atmosphere {

[[nodiscard]] inline std::optional<GasProperties> gasProperties(double temperatureKelvin) noexcept {
    // Restrict the single 1000–6000 K fit to the supported surface-contact range.
    if (!(temperatureKelvin >= 2000. && temperatureKelvin <= 5500.)) {
        return {};
    }
    // McBride et al. (2002), equations 2 and 3. Integrate the same heat
    // capacity polynomial for the standard molar enthalpy and entropy.
    const double inverse = 1. / temperatureKelvin;
    const double logarithm = std::log(temperatureKelvin);
    const double squared = temperatureKelvin * temperatureKelvin;
    const double cubed = squared * temperatureKelvin;
    const double fourth = squared * squared;
    const double inverseThermalEnergy = inverse / chemistry::gasConstantJoulesPerMoleKelvin;
    const double thermalEnergy = glennGasConstantJoulesPerMoleKelvin * temperatureKelvin;
    GasProperties result;
    for (std::size_t species = 0; species < gasCount; ++species) {
        const auto& coefficients = glennCoefficients[species];
        const double inverseSquareTerm = -coefficients[0] * inverse * inverse;
        const double inverseTerm = coefficients[1] * inverse;
        const double linearTerm = coefficients[3] * temperatureKelvin;
        const double quadraticTerm = coefficients[4] * squared;
        const double cubicTerm = coefficients[5] * cubed;
        const double quarticTerm = coefficients[6] * fourth;
        const double enthalpy = inverseSquareTerm + inverseTerm * logarithm + coefficients[2] + linearTerm / 2. +
                                quadraticTerm / 3. + cubicTerm / 4. + quarticTerm / 5. + coefficients[7] * inverse;
        const double entropy = inverseSquareTerm / 2. - inverseTerm + coefficients[2] * logarithm + linearTerm +
                               quadraticTerm / 2. + cubicTerm / 3. + quarticTerm / 4. + coefficients[8];
        // Equation 5 already includes formation. Shift only the datum difference.
        const double shift = formationEnthalpyJoulesPerMole[species] - glennFormationEnthalpyJoulesPerMole[species];
        result.enthalpyJoulesPerMole[species] = enthalpy * thermalEnergy + shift;
        result.gibbsOverGasConstantTemperature[species] =
            (result.enthalpyJoulesPerMole[species] - entropy * thermalEnergy) * inverseThermalEnergy;
    }
    return result;
}

} // namespace derivean::simulation::atmosphere
