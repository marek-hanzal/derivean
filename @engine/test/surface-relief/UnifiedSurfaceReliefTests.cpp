#include "surface-relief/UnifiedSurfaceReliefTests.hpp"

#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cmath>
#include <cstdio>
#include <stop_token>

namespace derivean::engine::test {

bool checkUnifiedSurfaceRelief() {
    core::WorkQueue workQueue(2U);
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;

    const auto snapshot = planetRun::PlanetModel::initialize(configuration, 1U, std::stop_token{}, workQueue);
    if (!snapshot || !*snapshot) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: PlanetModel::initialize failed\n");
        return false;
    }

    const auto relief = surfaceExplorer::prepareSurfaceRelief(**snapshot);
    if (!relief || !relief->planetaryCells ||
        !surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: prepareSurfaceRelief produced invalid relief\n");
        return false;
    }
    if (relief->planetaryCells->cellColumns.size() != 162U) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: expected 162 Voronoi relief columns\n");
        return false;
    }

    // Reusing the same snapshot must hit the immutable cache cleanly.
    const auto cachedRelief = surfaceExplorer::prepareSurfaceRelief(**snapshot, relief);
    if (cachedRelief.get() != relief.get()) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: prepareSurfaceRelief did not reuse cached relief\n");
        return false;
    }

    const double sampleA = surfaceExplorer::sampleSurfaceReliefElevationMeters(*relief, glm::dvec3{1.0, 0.0, 0.0});
    const double sampleB = surfaceExplorer::sampleSurfaceReliefElevationMeters(*relief, glm::dvec3{1.0, 0.0, 0.0});
    if (!std::isfinite(sampleA) || sampleA != sampleB) {
        std::fprintf(stderr, "[FAIL] UnifiedSurfaceReliefTests: non-deterministic elevation sampling\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
