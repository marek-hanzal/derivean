#include "hydrostatic-spatial/ResolutionStudy.hpp"

namespace derivean::simulation::test {
int runHydrostaticSpatialTests() {
    using namespace hydrostaticSpatial;
    int failures = 0;
    for (auto profile : {Profile::solidIron, Profile::liquidIron, Profile::layered}) {
        const auto input = hydrostaticReference::thermalInput(profile, 4);
        const auto body = assemble(input, 0);
        const auto measured = checkSpatial(failures, body, input, 0);
        if (currentTest.verbose) {
            std::printf("%s | maximum relative force residual %.9g, direction %.9g rad, column %.9g\n",
                        body.name.c_str(), measured.balance.maximumRelativeForceResidual,
                        measured.balance.maximumDirectionErrorRadians, measured.worstColumn);
        }
        if (profile == Profile::solidIron) {
            rejectLocalHeating(failures, body, input);
        }
    }
    return failures;
}

int runHydrostaticSpatialStudy() {
    using namespace hydrostaticSpatial;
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
    return failures;
}
} // namespace derivean::simulation::test
