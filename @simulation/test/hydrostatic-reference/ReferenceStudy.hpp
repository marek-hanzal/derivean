#pragma once
#include "SimulationTestSupport.hpp"
#include "hydrostatic-reference/ThermalReference.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::test::hydrostaticReference {
inline ShootingResult studyReference(int& failures, Profile profile) {
    const auto label = std::format("{} K, interior q = {}", temperatureKelvin(profile), interiorMassFraction(profile));
    const auto coarse = integrateProfile(profile, 256);
    const auto medium = integrateProfile(profile, 512);
    const auto fine = integrateProfile(profile, 1024);
    const auto compare = [&](const char* name, double first, double second, double third, const char* unit) {
        const auto description = label + " " + name;
        const double earlier = std::abs(second - first);
        const double later = std::abs(third - second);
        if (currentTest.verbose) {
            std::printf("%s %.13g %s | changes 256/512 %.6g, 512/1024 %.6g %s\n", description.c_str(), third, unit,
                        earlier, later, unit);
        }
        // Expect roughly eightfold improvement for a smooth third-order solution, down to binary64 roundoff.
        const double roundoffFloor = 64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::abs(third));
        requireSimulationNear(failures, description.c_str(), second, third,
                              std::max(roundoffFloor, std::min(earlier / 4, std::abs(third) * 1.e-9)), unit);
    };
    compare("R", coarse.surface.reducedRadiusMeters, medium.surface.reducedRadiusMeters,
            fine.surface.reducedRadiusMeters, "m");
    compare("central pressure", coarse.centralPressurePascals, medium.centralPressurePascals,
            fine.centralPressurePascals, "Pa");
    compare("central density", coarse.centralDensityKilogramsPerCubicMeter, medium.centralDensityKilogramsPerCubicMeter,
            fine.centralDensityKilogramsPerCubicMeter, "kg/m^3");
    compare("interior radius", coarse.interiorRadiusMeters, medium.interiorRadiusMeters, fine.interiorRadiusMeters,
            "m");
    compare("interior pressure", coarse.interiorPressurePascals, medium.interiorPressurePascals,
            fine.interiorPressurePascals, "Pa");
    compare("inner density", coarse.interiorDensityKilogramsPerCubicMeter, medium.interiorDensityKilogramsPerCubicMeter,
            fine.interiorDensityKilogramsPerCubicMeter, "kg/m^3");
    if (profile == Profile::layered) {
        compare("outer density", coarse.exteriorDensityKilogramsPerCubicMeter,
                medium.exteriorDensityKilogramsPerCubicMeter, fine.exteriorDensityKilogramsPerCubicMeter, "kg/m^3");
    }
    compare("internal energy", coarse.surface.internalEnergyJoules, medium.surface.internalEnergyJoules,
            fine.surface.internalEnergyJoules, "J");
    compare("gravitational energy", coarse.surface.gravitationalEnergyJoules, medium.surface.gravitationalEnergyJoules,
            fine.surface.gravitationalEnergyJoules, "J");
    requireSimulationNear(failures, label.c_str(), fine.surface.pressurePascals, 0, 1.e-4, "Pa");
    return fine;
}
} // namespace derivean::simulation::test::hydrostaticReference
