#pragma once

#include "silicate-strength/constant/StrengthReference.hpp"
#include "ui/overlay/schema/OrbitalOverlaySelector.hpp"

#include <array>

namespace derivean::application::ui {

// The map, probe and MCP labels all describe this comparison duration.
static_assert(simulation::planet::supportDurationSeconds == 100000. * simulation::chronology::secondsPerJulianYear);

// The same selectors populate the map panel, legend titles and MCP layer names.
inline constexpr auto orbitalOverlaySelectors = [] {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    return std::to_array<OrbitalOverlaySelector>({
        {"overlay-natural-surface", NaturalSurface, "Surface", ""},
        {"overlay-surface-height", SurfaceHeight, "Surface height", "Height from reference sphere", true},
        {"overlay-relief", Relief, "Relief", "Dry relief · surface height", true},
        {"overlay-solar-irradiance", SolarIrradiance, "Solar irradiance", "Unobstructed solar irradiance"},
        {"overlay-solar-energy", SolarEnergy, "Solar energy · last step", "Unobstructed solar energy"},
        {"overlay-cell-area", CellArea, "Cell area", "Surface cell area", true},
        {"overlay-cell-volume", CellVolume, "Cell volume", "Grid cell volume", true},
        {"overlay-material", Material, "Material", "Material", true},
        {"overlay-density", Density, "Density", "Density (kg/m³)", true},
        {"overlay-specific-internal-energy", SpecificInternalEnergy, "Specific internal energy",
         "Specific internal energy (J/kg)"},
        {"overlay-energy-deviation", EnergyDeviation, "Energy deviation", "Energy deviation from material reference"},
        {"overlay-temperature", Temperature, "Temperature", "Silicate temperature · slice scale", true},
        {"overlay-melt-fraction", MeltFraction, "Melt fraction", "Silicate melt fraction by mass", true},
        {"overlay-shear-strength", ShearStrength, "Shear strength", "Retained shear strength · 100 kyr load", true},
        {"overlay-shell-thickness", ShellThickness, "Shell thickness", "Equivalent shell thickness · 100 kyr load",
         true},
        {"overlay-faults", Faults, "Faults", "Fault traces · surface", true},
        {"overlay-plates", Plates, "Plates", "Plates · surface motion", true},
        {"overlay-magma", Magma, "Magma", "Magma · Last interval", true},
        {"overlay-lava", Lava, "Lava", "Solidified lava by current marker", true},
        {"overlay-mantle-flow", MantleFlow, "Mantle flow", "Radial velocity · log scale", true},
        {"overlay-mixing-heat", MixingHeat, "Mixing heat", "Net mixing heat · log scale", true},
        {"overlay-gravity", Gravity, "Gravity", "Gravity", true},
        {"overlay-pressure", Pressure, "Pressure", "Hydrostatic pressure", true},
    });
}();

} // namespace derivean::application::ui
