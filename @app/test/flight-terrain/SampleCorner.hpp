#pragma once
#include "flight-terrain/FlightWalls.hpp"

namespace derivean::application::test::flightTerrain {
inline Color sampleCorner(GraphicsDevice& graphics, const Coverage& coverage, const render::VoxelLighting& lighting,
                          bool native = false, bool offscreen = false, Vector3Double eye = {0, -0.5, 0.125}) {
    auto view =
        checked(engine::camera::projectFlight({eye, {1, 0, 0}, {0, 0, 1}}, coverage.source.revision, {0, 0, 257, 257}));
    if (offscreen) {
        view.tangentHalfVertical = 0.125;
        view.originMeters = {-3, 5, -2};
    }
    auto terrain = prepare(coverage);
    if (native) {
        const auto frame = nativeFrame(coverage.source, {{-3, -3, -2}, {3, 2, 5}});
        terrain = prepare(coverage, &frame, terrain.get());
    }
    const auto image = renderImage(graphics, view, *terrain, lighting);
    if (native) {
        require(readNativeDistance(graphics, view, 128, 128) > 0, "missing native receiver");
    }
    return pixel(image, 128, 128);
}

} // namespace derivean::application::test::flightTerrain
