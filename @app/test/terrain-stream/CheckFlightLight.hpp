#pragma once
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/schema/LocalTerrainFrame.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/constant/ReflectionExposure.hpp"
#include "terrain-detail/TerrainControls.hpp"

namespace derivean::application::test {
inline void checkFlightLight(const LocalTerrainFrame& frame) {
    const auto revision = engine::planetRun::describeRevision(*frame.snapshot);
    const auto expected = engine::test::terrainChecks::checked(engine::planetaryLight::evaluate(revision));
    const auto& light = frame.lighting;
    engine::test::require(
        frame.flight && frame.flight->revision == expected.revision && light.towardLight == expected.light.towardStar &&
            light.distanceMeters == expected.light.distanceMeters &&
            light.irradianceWattsPerSquareMeter ==
                (frame.daylight ? expected.light.irradianceWattsPerSquareMeter : 0) &&
            light.emissionOnly == !frame.daylight && !light.occluded &&
            light.reflectionExposure == render::stellarReflectionExposure,
        "flight light must use the displayed clock without a single receiver shadow for the entire view");
}

} // namespace derivean::application::test
