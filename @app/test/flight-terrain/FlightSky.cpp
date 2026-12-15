#include "flight-terrain/FlightControls.hpp"
#include "globe/fn/DrawGlobe.hpp"
#include "planet/fn/PreparePlanetSurface.hpp"
#include "planet/schema/PlanetFrame.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/constant/ReflectionExposure.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test::flightTerrain {
void checkFlightSky(GraphicsDevice& graphics, const Coverage& coverage,
                    const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot) {
    const auto stellar = checked(engine::planetaryLight::evaluate(coverage.source.revision)).light;
    const auto direction = stellar.towardStar;
    const Vector3Double axis = std::abs(direction.coordinateZ) > 0.9 ? Vector3Double{1, 0, 0} : Vector3Double{0, 0, 1};
    const auto right = world::normalizeVector(world::computeCrossProduct(axis, direction));
    const auto terrain = prepare(coverage);
    require(!terrain->native, "sky control needs the exterior alone");
    render::GlobeCache cache;
    for (const double sign : {-1., 1.}) {
        const auto outward = world::scaleVector(direction, sign);
        const auto eye =
            world::addVectors(snapshot->reference.centerOfMassMeters, world::scaleVector(outward, 16000000.));
        // Off-axis disc on each side of the planet, no orthographic camera or local collision set.
        const auto view =
            checked(engine::camera::projectFlight({eye, right, outward, sign * (std::numbers::pi / 2 - 0.24)},
                                                  coverage.source.revision, {13, 19, 1440, 900}));
        const auto center =
            engine::camera::clipPosition(view, world::addVectors(eye, world::scaleVector(direction, 1000000.))).value();
        const int column = view.viewport.leftPixels + static_cast<int>((1 + center.coordinateX) * 720);
        const int row = view.viewport.topPixels + static_cast<int>((1 - center.coordinateY) * 450);
        const auto shadow = checked(world::readSurfaceRay(coverage.source.matter, eye, direction));
        require(shadow.crossings.empty() == (sign > 0), "unexpected S01 stellar visibility");
        auto local = std::make_shared<LocalTerrainFrame>();
        local->snapshot = snapshot;
        local->phase = LocalTerrainPhase::stale;
        local->requestedRevision = view.revision.revision + 1;
        local->daylight = true;
        local->flight = view;
        local->flightTerrain = terrain;
        local->lighting = {stellar.irradianceWattsPerSquareMeter, direction, 100000, stellar.distanceMeters, false,
                           render::stellarReflectionExposure};
        PlanetFrame frame{};
        frame.viewport = {13, 19, 1440, 900};
        frame.status.snapshot = snapshot;
        frame.localTerrain = local;
        const auto sky = checked(preparePlanetSurface(frame, 1, cache));
        require(sky && !sky->triangles.empty(), "missing perspective stellar disc before terrain");
        const auto reference = renderImage(graphics, view, *terrain, local->lighting);
        const auto composite =
            readGpuImage(graphics, reference->w, reference->h, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
                return render::drawGlobe(graphics, commands, target, reference->w, reference->h, *sky) &&
                       render::drawFlightTerrain(graphics, commands, target, reference->w, reference->h, view, *terrain,
                                                 local->lighting);
            });
        if (shadow.crossings.empty()) {
            require(pixel(reference, column, row) == Color{} && pixel(composite, column, row) == Color{255, 255, 255},
                    "perspective stellar disc missed the camera ray");
        } else {
            requireSameImage(reference, composite);
        }
        ++local->flight->revision.revision;
        require(!preparePlanetSurface(frame, 1, cache), "mixed sky and terrain revisions accepted");
        std::printf("[flight-terrain] stellar disc %d %d | S01 crossings %zu | stale exterior without collision\n",
                    column, row, shadow.crossings.size());
    }
}
} // namespace derivean::application::test::flightTerrain
