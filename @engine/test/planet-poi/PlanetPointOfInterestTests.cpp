#include "planet-poi/PlanetPointOfInterestTests.hpp"

#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cmath>
#include <cstdio>
#include <stop_token>

namespace derivean::engine::test {

bool checkPlanetPointsOfInterest() {
    core::WorkQueue workQueue(2U);
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;

    const auto snapshot = planetRun::PlanetModel::initialize(configuration, 1U, std::stop_token{}, workQueue);
    if (!snapshot || !*snapshot) {
        std::fprintf(stderr, "[FAIL] PlanetPointOfInterestTests: PlanetModel::initialize failed\n");
        return false;
    }

    const auto catalog = planetPointOfInterest::extractPlanetPointsOfInterest(**snapshot, configuration.seed, false);
    if (catalog.pointsOfInterest.empty()) {
        std::fprintf(stderr, "[FAIL] PlanetPointOfInterestTests: expected at least one POI on seeded L=3 planet\n");
        return false;
    }
    for (const auto& item : catalog.pointsOfInterest) {
        const double directionLength =
            std::hypot(item.unitDirection.coordinateX, item.unitDirection.coordinateY, item.unitDirection.coordinateZ);
        if (item.title.empty() || !std::isfinite(item.primaryMetricValue) || std::abs(directionLength - 1.0) > 1.0e-6) {
            std::fprintf(stderr, "[FAIL] PlanetPointOfInterestTests: invalid POI entry\n");
            return false;
        }
    }
    return true;
}

} // namespace derivean::engine::test
