#pragma once

#include "material-slice/schema/MaterialReading.hpp"

#include <RmlUi/Core/StringUtilities.h>
#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {

inline std::string materialLabel(world::MaterialState state, const std::optional<world::MaterialIdentity>& identity) {
    using enum world::MaterialState;
    switch (state) {
    case Empty:
        return "Empty";
    case Mixture:
        return "Mixture";
    case Separate:
        return "Placement unknown";
    case Single:
        if (identity) {
            return std::format("{} v{}", Rml::StringUtilities::EncodeRml(identity->name), identity->version);
        }
        break;
    case Unavailable:
        break;
    }
    return "Unavailable";
}

inline std::string formatSurfaceHeight(double meters) {
    return meters == 0. ? "0 m" : std::format("{:+.7g} m", meters);
}

inline std::string formatSupportValue(double value, double divisor, const char* unit) {
    // Display small positive values in scientific notation, including underflow in the display conversion.
    const double converted = value / divisor;
    if (value > 0. && converted == 0.) {
        return std::format("&lt;1e-323 {}", unit);
    }
    return std::format("{:.9g} {}", converted, unit);
}

inline std::string formatTemperature(double kelvin) {
    return std::format("{:.1f} K", kelvin);
}

inline std::string formatMeltFraction(double massFraction) {
    return std::format("{:.2f}%", massFraction * 100.);
}

inline std::string formatDensity(double kilogramsPerCubicMeter) {
    return std::format("{:.6g} kg/m³", kilogramsPerCubicMeter);
}

inline std::string formatSpecificInternalEnergy(double joulesPerKilogram) {
    return std::format("{:.7g} J/kg", joulesPerKilogram);
}

inline std::string formatEnergyDeviation(double joulesPerKilogram) {
    // Match the whole J/kg precision of the reference energies without showing a signed zero.
    const double rounded = std::round(joulesPerKilogram);
    return rounded == 0. ? "0 J/kg" : std::format("{:+.0f} J/kg", rounded);
}

} // namespace derivean::application::ui
