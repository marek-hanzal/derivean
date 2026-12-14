#include "PlanetChecks.hpp"
#include "ProfileChecks.hpp"
#include "ShapeChecks.hpp"

#include <cstdio>
#include <exception>

int main() try {
    using namespace derivean::engine::test::spatialAccuracy;
    const bool profilePassed = checkSpatialProfile();
    const bool shapePassed = checkSpatialShape();
    const bool planetPassed = checkSpatialPlanet();
    return profilePassed && shapePassed && planetPassed ? 0 : 1;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09c spatial accuracy failed | %s\n", failure.what());
    return 1;
}
