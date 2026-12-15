#pragma once
#include "hydrostatic-spatial/SpatialChecks.hpp"
#include <chrono>

namespace derivean::simulation::test::hydrostaticSpatial {
struct ResolutionErrors {
    double radiusMeters;
    double centralPressurePascals;
    double interiorRadiusMeters;
    SpatialMeasurements measurements;
};

inline ResolutionErrors measureCase(int& failures, Profile profile,
                                    const hydrostaticReference::ShootingResult& reference, std::size_t shellCount,
                                    unsigned refinement) {
    const auto input = hydrostaticReference::thermalInput(profile, shellCount);
    const auto start = std::chrono::steady_clock::now();
    const auto body = assemble(input, refinement);
    const auto results = checkSpatial(failures, body, input, refinement);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const auto& radial = body.radial;
    const auto& interior = radial.shells.at(shellCount / 2 - 1);
    const auto& fields = *body.matter->fields;
    const double radiusError = radial.radiusMeters - reference.surface.reducedRadiusMeters;
    const double pressureError = radial.centralPressurePascals - reference.centralPressurePascals;
    const double interiorError = interior.outerRadiusMeters - reference.interiorRadiusMeters;
    if (currentTest.verbose) {
        const auto& balance = results.balance;
        const auto& field = results.differences;
        const auto totals = checked(readVolume(body.matter, body.matter->layout.coverage), body.name);
        double massError = 0;
        for (std::size_t index = 0; index < input.inventory.size(); ++index) {
            massError = std::max(
                massError, std::abs(totals.components.at(index).kilograms / input.inventory[index].kilograms - 1));
        }
        double recoveryError = 0;
        double temperatureError = 0;
        for (std::size_t point = 0; point < body.recovered.size(); ++point) {
            const auto& shell = radial.shells.at(body.layerByPoint.at(point));
            const auto& state = body.recovered[point];
            recoveryError = std::max(recoveryError, std::abs(state.pressurePascals - shell.pressurePascals));
            temperatureError = std::max(temperatureError, std::abs(state.temperatureKelvin - shell.temperatureKelvin));
        }
        std::printf("%s | %zu layers, %zu points, %zu iterations, %.6f s, S01 fields and index %zu bytes\n"
                    "radial R %.12g m, central %.12g Pa, interior %.12g m %.12g Pa, errors %+.9g m %+.9g Pa %+.9g m, "
                    "sweep %.6g\n"
                    "S01 relative errors component %.6g volume %.6g internal %.6g, recovery %.6g Pa %.6g K\n"
                    "field shape %.9g m/s^2, radius %.9g relative, extreme rays %.9g m/s^2\n"
                    "force max %.9g magnitude %.9g angle %.9g rad RMS %.9g column %.9g, energy %.12g J change %.9g\n",
                    body.name.c_str(), shellCount, fields.extents.size(), radial.diagnostics.iterations, seconds,
                    materialStorageBytes(fields) + indexStorageBytes(*body.matter), radial.radiusMeters,
                    radial.centralPressurePascals, interior.outerRadiusMeters, interior.outerPressurePascals,
                    radiusError, pressureError, interiorError, radial.diagnostics.maximumRelativeBalanceError,
                    massError, std::abs(totals.occupiedCubicMeters / radial.volumeCubicMeters - 1),
                    std::abs(totals.internalEnergyJoules / radial.internalEnergyJoules - 1), recoveryError,
                    temperatureError, field.shapeMetersPerSecondSquared, balance.maximumRelativeRadiusError,
                    balance.maximumFieldDifferenceMetersPerSecondSquared, balance.maximumRelativeForceResidual,
                    balance.maximumRelativeForceMagnitudeError, balance.maximumDirectionErrorRadians,
                    balance.relativeRootMeanSquareResidual, results.worstColumn, results.gravitationalEnergyJoules,
                    results.gravitationalEnergyJoules / radial.gravitationalEnergyJoules - 1);
        std::fflush(stdout);
    }
    return {radiusError, pressureError, interiorError, results};
}
} // namespace derivean::simulation::test::hydrostaticSpatial
