#pragma once
#include "camera/fn/FlightProjection.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "voxel-render/fn/DrawFlightTerrain.hpp"
#include "voxel-render/fn/PrepareFlightTerrain.hpp"
#include "voxel-terrain/TerrainImage.hpp"
#include <numeric>

namespace derivean::application::test::flightTerrain {
using namespace voxelTerrain;
using engine::camera::FlightView;
using engine::terrainDetail::buildCoverage;
using engine::terrainDetail::Coverage;
using engine::test::terrainChecks::addBox;
using engine::test::terrainChecks::makeSource;
using engine::test::voxelControl::ControlPoints;
using render::device::GraphicsDevice;
using world::Vector3Double;
inline constexpr render::VoxelLighting light{240000, {0, -1, 0}};
inline constexpr engine::camera::FlightViewport drawable{13, 19, 512, 320};

inline auto prepare(const Coverage& coverage, const engine::voxelStream::Frame* native = nullptr,
                    const render::FlightTerrain* previous = nullptr) {
    std::vector<std::size_t> indices(coverage.regions.size());
    std::iota(indices.begin(), indices.end(), 0);
    return checked(render::prepareFlightTerrain(coverage, indices, native, previous));
}

inline FlightView side(const Coverage& coverage, Vector3Double eye) {
    return checked(engine::camera::projectFlight({eye, {1, 0, 0}, {0, 0, 1}}, coverage.source.revision, drawable));
}

inline Image renderImage(GraphicsDevice& graphics, const FlightView& view, const render::FlightTerrain& terrain,
                         const render::VoxelLighting& lighting = light) {
    const auto width = view.viewport.leftPixels + view.viewport.widthPixels + 17;
    const auto height = view.viewport.topPixels + view.viewport.heightPixels + 9;
    return readGpuImage(graphics, width, height, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
        return render::drawFlightTerrain(graphics, commands, target, width, height, view, terrain, lighting);
    });
}

void checkMotion(GraphicsDevice& graphics);
} // namespace derivean::application::test::flightTerrain
