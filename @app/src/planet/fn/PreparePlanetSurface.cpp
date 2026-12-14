#include "planet/fn/PreparePlanetSurface.hpp"
#include "globe/fn/DrawGlobe.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/fn/PlanetSource.hpp"
#include "planet/schema/PlanetFrame.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/fn/ProjectStar.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::application {
std::expected<std::optional<render::OpaqueSurface>, std::string> preparePlanetSurface(const PlanetFrame& frame,
                                                                                      float density,
                                                                                      render::GlobeCache& cache) {
    if (const auto& local = frame.localTerrain) {
        if (!local->daylight || (local->flight ? !local->flightTerrain : !local->appearance)) {
            return std::nullopt;
        }
        // This frame may intentionally show an older, fully covered revision while the next is built.
        const auto& lighting = local->lighting;
        const engine::planetaryLight::PlanetaryLight light{lighting.towardLight, lighting.distanceMeters,
                                                           lighting.irradianceWattsPerSquareMeter};
        if (local->flight) {
            const auto& view = *local->flight;
            if (!local->snapshot || local->snapshot != frame.status.snapshot || local->projection ||
                view.revision != engine::planetRun::describeRevision(*local->snapshot) ||
                view.revision != local->flightTerrain->revision || !view.viewport.heightPixels) {
                return std::unexpected("Flight sky and terrain require one committed camera and sample");
            }
            // appendStar uses width/depth and height/depth as ray slopes. Use the actual
            // perspective frustum at one metre. The complete terrain pass covers the disc.
            const double height = 2 * view.tangentHalfVertical;
            const double width = height * view.viewport.widthPixels / view.viewport.heightPixels;
            const engine::planetView::Camera camera{world::addVectors(view.eyeMeters, view.forward),
                                                    world::scaleVector(view.forward, -1),
                                                    view.right,
                                                    view.up,
                                                    width,
                                                    height,
                                                    2};
            render::OpaqueSurface sky{frame.viewport, {}};
            if (const auto disc = render::appendStar(sky, camera, light); !disc) {
                return std::unexpected(disc.error());
            }
            return sky;
        }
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
