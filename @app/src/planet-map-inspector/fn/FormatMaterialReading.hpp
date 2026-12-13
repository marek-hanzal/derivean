#pragma once

#include "material-slice/schema/MaterialReading.hpp"

#include <RmlUi/Core/StringUtilities.h>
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

inline std::string formatDensity(double kilogramsPerCubicMeter) {
    return std::format("{:.6g} kg/m³", kilogramsPerCubicMeter);
}

inline std::string formatSpecificInternalEnergy(double joulesPerKilogram) {
    return std::format("{:.7g} J/kg", joulesPerKilogram);
}

} // namespace derivean::application::ui
