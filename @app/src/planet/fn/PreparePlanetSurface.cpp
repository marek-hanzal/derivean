#include "planet/fn/PreparePlanetSurface.hpp"
#include "globe/fn/DrawGlobe.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/fn/PlanetSource.hpp"
#include "planet/schema/PlanetFrame.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/fn/ProjectStar.hpp"

namespace derivean::application {
std::expected<std::optional<render::OpaqueSurface>, std::string> preparePlanetSurface(const PlanetFrame& frame,
                                                                                      float density,
                                                                                      render::GlobeCache& cache) {
    if (const auto& local = frame.localTerrain) {
        if (!local->appearance || !local->daylight) {
            return std::nullopt;
        }
        // This frame may intentionally show an older, fully covered revision while the next is built.
        const auto& lighting = local->lighting;
        const engine::planetaryLight::PlanetaryLight light{lighting.towardLight, lighting.distanceMeters,
                                                           lighting.irradianceWattsPerSquareMeter};
        return render::projectLocalSky(frame.viewport, *local->projection, light,
                                       local->snapshot->sample->matter->fields, cache.boundary);
    }
    if (!frame.projection) {
        cache = {};
        return std::nullopt;
    }
    const auto& snapshot = *frame.status.snapshot;
    std::optional<engine::planetaryLight::Sample> sample;
    if (frame.view.daylight && !frame.projection->section) {
        auto source = engine::planetaryLight::evaluate(engine::planetRun::describeRevision(snapshot));
        if (!source) {
            return std::unexpected(source.error());
        }
        sample = std::move(*source);
    }
    return render::prepareGlobe(planetSource(snapshot), *frame.projection, frame.viewport,
                                sample ? &sample->light : nullptr, density, cache);
}
} // namespace derivean::application
