#pragma once
#include "hydrostatic-spatial/SpatialChecks.hpp"
#include <chrono>

namespace derivean::simulation::test::hydrostaticSpatial {
// Six tetrahedra straddle the interface in column zero. Only the eight exterior triangles of
// each frustum contribute to its integral. Keep the two separate densities at their common face.
inline world::Vector3Double columnWeight(const world::MaterialFields& fields, unsigned panels) {
    constexpr std::uint32_t faces = 20;
    world::Vector3Double result{};
    for (auto first : {faces, 4 * faces}) {
        std::vector<gravitySpheres::Triangle> target;
        for (auto point = first; point < first + 3; ++point) {
            const auto planes = volumePlanes(fields.extents.at(point));
            for (std::size_t opposite = 0; opposite < planes.size(); ++opposite) {
                if ((opposite == 0 && point < first + 2) || (opposite == 3 && point > first)) {
                    continue;
                }
                const auto& plane = planes[opposite];
                auto face = plane.cornersMeters;
                const auto normal =
                    computeCrossProduct(subtractVectors(face[1], face[0]), subtractVectors(face[2], face[0]));
                if (computeDotProduct(normal, plane.inward) > 0) {
                    std::swap(face[1], face[2]);
                }
                target.push_back(face);
            }
        }
        const double density = world::pointProperties(fields, first).densityKilogramsPerCubicMeter;
        forEachSource(fields, faces, [&](gravitySpheres::Surface source, double sourceDensity) {
            // integrateBoundary uses its density twice. The pair integral needs the product.
            const auto integral =
                gravitySpheres::integrateBoundary(target, source, std::sqrt(density * sourceDensity), panels);
            result = addVectors(result, integral.forceNewtons);
        });
    }
    return result;
}

inline void checkColumnWeight(int& failures, const world::MaterialFields& fields, world::Vector3Double actual) {
    const auto coarse = columnWeight(fields, 2);
    const auto fine = columnWeight(fields, 4);
    const auto relative = [&](world::Vector3Double force) {
        return computeVectorLength(subtractVectors(force, fine)) / computeVectorLength(fine);
    };
    requireSimulationNear(failures, "Layered column zero, 2 vs 4 panels", relative(coarse), 0, 2e-7, "relative force");
    requireSimulationNear(failures, "Layered column zero, S05 vs boundary", relative(actual), 0, 5e-6,
                          "relative force");
    std::printf("Interface column zero, weight %.12g N, relative change %.9g, S05 error %.9g\n",
                computeVectorLength(fine), relative(coarse), relative(actual));
}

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
    const auto& balance = results.balance;
    const auto& field = results.differences;
    const auto& fields = *body.matter->fields;
    if (profile == Profile::layered && refinement == 0 && shellCount == 4) {
        checkColumnWeight(failures, fields, results.firstColumnWeightNewtons);
    }
    const auto totals = checked(readVolume(body.matter, body.matter->layout.coverage), body.name);
    const double radiusError = radial.radiusMeters - reference.surface.reducedRadiusMeters;
    const double pressureError = radial.centralPressurePascals - reference.centralPressurePascals;
    const double interiorError = interior.outerRadiusMeters - reference.interiorRadiusMeters;
    double massError = 0;
    for (std::size_t index = 0; index < input.inventory.size(); ++index) {
        massError =
            std::max(massError, std::abs(totals.components.at(index).kilograms / input.inventory[index].kilograms - 1));
    }
    double recoveryError = 0;
    double temperatureError = 0;
    for (std::size_t point = 0; point < body.recovered.size(); ++point) {
        const auto& shell = radial.shells.at(body.layerByPoint.at(point));
        const auto& state = body.recovered[point];
        recoveryError = std::max(recoveryError, std::abs(state.pressurePascals - shell.pressurePascals));
        temperatureError = std::max(temperatureError, std::abs(state.temperatureKelvin - shell.temperatureKelvin));
    }
    std::printf(
        "%s | %zu layers, %zu points, %zu iterations, %.6f s, S01 fields and index %zu bytes\n"
        "radial R %.12g m, central %.12g Pa, interior %.12g m %.12g Pa, errors %+.9g m %+.9g Pa %+.9g m, sweep %.6g\n"
        "S01 relative errors component %.6g volume %.6g internal %.6g, recovery %.6g Pa %.6g K\n"
        "field shape %.9g solver %.6g panels %.6g m/s^2, radius %.9g relative, extreme rays %.9g m/s^2\n"
        "force max %.9g magnitude %.9g angle %.9g rad RMS %.9g column %.9g, energy %.12g J change %.9g\n",
        body.name.c_str(), shellCount, fields.extents.size(), radial.diagnostics.iterations, seconds,
        materialStorageBytes(fields) + indexStorageBytes(*body.matter), radial.radiusMeters,
        radial.centralPressurePascals, interior.outerRadiusMeters, interior.outerPressurePascals, radiusError,
        pressureError, interiorError, radial.diagnostics.maximumRelativeBalanceError, massError,
        std::abs(totals.occupiedCubicMeters / radial.volumeCubicMeters - 1),
        std::abs(totals.internalEnergyJoules / radial.internalEnergyJoules - 1), recoveryError, temperatureError,
        field.shapeMetersPerSecondSquared, field.solverMetersPerSecondSquared, field.referenceMetersPerSecondSquared,
        balance.maximumRelativeRadiusError, balance.maximumFieldDifferenceMetersPerSecondSquared,
        balance.maximumRelativeForceResidual, balance.maximumRelativeForceMagnitudeError,
        balance.maximumDirectionErrorRadians, balance.relativeRootMeanSquareResidual, results.worstColumn,
        results.gravitationalEnergyJoules, results.gravitationalEnergyJoules / radial.gravitationalEnergyJoules - 1);
    std::fflush(stdout);
    return {radiusError, pressureError, interiorError, results};
}

inline int measureResolution() try {
    int failures = 0;
    for (auto profile : {Profile::solidIron, Profile::liquidIron, Profile::layered}) {
        const auto reference = hydrostaticReference::integrateProfile(profile, 1024);
        const auto coarse = measureCase(failures, profile, reference, 4, 0);
        const auto angular = measureCase(failures, profile, reference, 4, 1);
        const auto radial = measureCase(failures, profile, reference, 8, 1);
        const auto inputs = std::format("{} K, q={}", temperatureKelvin(profile), interiorMassFraction(profile));
        const auto improved = [&](const char* description, double first, double second, const char* unit) {
            requireSimulationNear(failures, (inputs + description).c_str(), second, 0, std::abs(first), unit);
        };
        requireSimulationCondition(failures,
                                   coarse.radiusMeters == angular.radiusMeters &&
                                       coarse.centralPressurePascals == angular.centralPressurePascals &&
                                       coarse.interiorRadiusMeters == angular.interiorRadiusMeters,
                                   (inputs + " identical radial solution at both angular resolutions").c_str());
        const auto& before = coarse.measurements;
        const auto& after = angular.measurements;
        improved(" angular: shape", before.differences.shapeMetersPerSecondSquared,
                 after.differences.shapeMetersPerSecondSquared, "m/s^2");
        improved(" angular: worst tetrahedron", before.balance.maximumRelativeForceResidual,
                 after.balance.maximumRelativeForceResidual, "relative force");
        improved(" angular: worst column", before.worstColumn, after.worstColumn, "relative force");
        improved(" angular: mass-weighted residual", before.balance.relativeRootMeanSquareResidual,
                 after.balance.relativeRootMeanSquareResidual, "relative acceleration");
        improved(" angular: direction", before.balance.maximumDirectionErrorRadians,
                 after.balance.maximumDirectionErrorRadians, "rad");
        improved(" radial: surface", angular.radiusMeters, radial.radiusMeters, "m");
        improved(" radial: center", angular.centralPressurePascals, radial.centralPressurePascals, "Pa");
        improved(" radial: interior", angular.interiorRadiusMeters, radial.interiorRadiusMeters, "m");
    }
    std::printf("%zu checks, %d failures\n", currentTest.checks, failures);
    return failures == 0 ? 0 : 1;
} catch (const std::exception& error) {
    std::fprintf(stderr, "%s\n", error.what());
    return 2;
}
} // namespace derivean::simulation::test::hydrostaticSpatial
