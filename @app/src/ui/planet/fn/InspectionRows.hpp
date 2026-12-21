#pragma once
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <format>
#include <string_view>

namespace derivean::application::ui {
inline std::string row(std::string_view name, std::string_view value) {
    return std::format("<div class='split'><div>{}</div><div class='number'>{}</div></div>", name, value);
}

inline std::string group(std::string_view heading, const std::string& content) {
    return std::format("<div class='group'><div class='caption'>{}</div>{}</div>", heading, content);
}

inline std::string componentName(std::uint32_t component) {
    switch (component) {
    case simulation::thermodynamics::ironComponent:
        return "Iron";
    case simulation::thermodynamics::forsteriteComponent:
        return "Forsterite";
    case simulation::thermodynamics::basaltComponent:
        return "Basalt";
    case simulation::thermodynamics::felsicComponent:
        return "Felsic granite";
    case simulation::thermodynamics::eclogiteComponent:
        return "Eclogite";
    case simulation::thermodynamics::sulfurComponent:
        return "Sulfur";
    case simulation::thermodynamics::waterComponent:
        return "Water";
    case simulation::thermodynamics::carbonDioxideComponent:
        return "Carbon dioxide";
    case simulation::thermodynamics::nitrogenComponent:
        return "Nitrogen";
    default:
        return std::format("Component {}", component);
    }
}

} // namespace derivean::application::ui
