#include "flight-terrain/FlightWalls.hpp"
#include "planet/fn/LocalTerrainLighting.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include <cstdio>

namespace derivean::application::test::flightTerrain {
bool checkOrthographicShadow(GraphicsDevice& graphics) {
    constexpr Vector3Double center{0.0625, 0, 0.09375};
    const auto projection = controlProjection(center, 0.5);
    const auto sample = [&](bool shelf, bool blocked) {
        ControlPoints points;
        addBox(points, {-0.25, 0, 0}, {0.25, 0.125, 0.5});
        if (shelf) {
            addBox(points, {-0.25, -0.25, -0.125}, {0.25, 0, 0});
        }
        if (blocked) {
            addBox(points, {-1, -8, -1}, {1, -7.875, 1});
        }
        const auto source = makeSource(points, 1, 1200);
        const auto geometry = checked(grid::buildGeometry(source.matter, {{-3, -3, -2}, {3, 2, 5}}));
        const auto terrain = checked(render::prepareVoxelTerrain(std::array{geometry}, *source.material));
        render::VoxelLighting illumination{160000, {0, -1, 0}, 10000};
        illumination = checked(withDirectShadow(source.matter, projection, illumination, terrain.get()));
        require(illumination.occluded == blocked, "orthographic S01 control beam missed the remote blocker");
        if (shelf && !blocked) {
            const auto grazing =
                checked(withDirectShadow(source.matter, projection, {160000, {0, -1, -1}, 10000}, terrain.get()));
            require(grazing.occluded, "the local shelf missed the grazing centre ray");
            const auto image = draw(graphics, terrain, projection, grazing);
            const auto lower = pixelAt(image, projection, center);
            const auto upper = pixelAt(image, projection, {center.coordinateX, 0, 0.3125});
            require(lower[0] <= 1 && upper[0] > 30, "the local shadow must cover only the lower wall");
        }
        return pixelAt(draw(graphics, terrain, projection, illumination), projection, center);
    };
    const auto open = sample(false, false);
    const auto shelf = sample(true, false);
    const auto shadow = sample(false, true);
    const auto both = sample(true, true);
    std::printf("[terrain-lighting] orthographic | red codes open %d shelf %d shadow %d both %d\n", open[0], shelf[0],
                shadow[0], both[0]);
    require(open[0] > 30 && shadow[0] <= 1, "orthographic open and blocked control");
    requireSameColor(shelf, open, 1, "the low shelf blocked a horizontal beam");
    return both == shadow;
}
} // namespace derivean::application::test::flightTerrain
