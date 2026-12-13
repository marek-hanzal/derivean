#pragma once

#include "SimulationTestSupport.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"

namespace derivean::simulation::test {

inline void checkProbeStrength(int& failures, const planet::PlanetMaterials& source) {
    const auto& grid = *source.inventory->grid;
    const auto direction = grid.cellDirections.at(2681);
    const auto surface = planet::describeVolume(source, direction, 750., 3, 2);
    const auto& strength = surface.at("silicateStrength");
    requireSimulationCondition(
        failures,
        surface.at("materialProfile").at("silicate").at("meltMassFraction") == 1. &&
            strength.at("shearModulusPascals") == 0. && strength.at("retainedShearModulusPascals") == 0. &&
            strength.at("tensileStrengthPascals") == 0. && strength.at("shearStrengthPascals") == 0. &&
            strength.at("retainedShearStrengthPascals") == 0. &&
            strength.at("dynamicViscosityPascalSeconds").get<double>() > 0. &&
            surface.at("shellThicknessMeters") == 0. && surface.at("supportDurationSeconds") == 100000. * 31557600.,
        "Cell 2681 at 750 m begins molten, with viscosity but no load-bearing shell");
    for (double depth : {-750., grid.planetRadiusMeters}) {
        const auto other = planet::describeVolume(source, direction, depth);
        requireSimulationCondition(failures,
                                   !other.contains("silicateStrength") &&
                                       other.at("shellThicknessMeters") == surface.at("shellThicknessMeters") &&
                                       other.at("supportDurationSeconds") == surface.at("supportDurationSeconds"),
                                   "The column observation remains available through vacuum and metal");
    }
    const auto unpressurized = planet::describeVolume({source.inventory}, direction, 750.);
    requireSimulationCondition(failures,
                               !unpressurized.contains("silicateStrength") &&
                                   !unpressurized.contains("supportDurationSeconds") &&
                                   !unpressurized.contains("shellThicknessMeters"),
                               "An inventory without a pressure model has no strength or supported thickness");
}

} // namespace derivean::simulation::test
