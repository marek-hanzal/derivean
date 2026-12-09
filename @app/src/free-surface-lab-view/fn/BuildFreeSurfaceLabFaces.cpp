#include "free-surface-lab-view/fn/BuildFreeSurfaceLabFaces.hpp"

#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-voxel-box-mesh/fn/WriteSurfaceVoxelBoxFaces.hpp"

#include <algorithm>
#include <array>

namespace derivean::application::freeSurfaceLab {

std::vector<render::world::SurfaceVoxelFace> buildFreeSurfaceLabFaces(
    const simulation::freeSurfaceChannel::FreeSurfaceChannelState& state) {
    using namespace render::world;
    std::vector<SurfaceVoxelFace> faces;
    constexpr std::size_t wallFaces = 4 * 5;
    constexpr std::size_t maximumLabFaces = wallFaces + 3 * channelCellCount - 1;
    static_assert(maximumLabFaces <= std::tuple_size_v<decltype(PlanetSurfaceUniforms::voxelFaces)>);
    static_assert(channelCellCount <= maximumFixtureThermalCells);
    faces.reserve(maximumLabFaces);
    // The near wall shows the liquid cross-section. The fluid solver still treats it as closed.
    constexpr double wallThicknessMeters = 0.5 * channelGeometry.referenceDepthMeters;
    constexpr double cutawayBaseElevationMeters = 0.25 * channelGeometry.referenceDepthMeters;
    constexpr double rimElevationMeters = channelGeometry.referenceDepthMeters + 2.0 * crestDisplacementMeters;
    const double outerEast = channelHalfLengthMeters + wallThicknessMeters;
    const double outerSouth = channelHalfWidthMeters + wallThicknessMeters;
    const auto appendWall = [&](glm::dvec2 minimum, glm::dvec2 maximum, double elevationMeters) {
        std::array<SurfaceVoxelFace, 5> wall{};
        const auto faceCount = writeSurfaceVoxelBoxFaces(wall, {minimum, maximum, 0.0, elevationMeters}, 0.0f);
        faces.insert(faces.end(), wall.begin(), wall.begin() + faceCount);
    };
    appendWall({-outerEast, -outerSouth}, {-channelHalfLengthMeters, outerSouth}, rimElevationMeters);
    appendWall({channelHalfLengthMeters, -outerSouth}, {outerEast, outerSouth}, rimElevationMeters);
    appendWall({-channelHalfLengthMeters, -outerSouth}, {channelHalfLengthMeters, -channelHalfWidthMeters}, rimElevationMeters);
    appendWall({-channelHalfLengthMeters, channelHalfWidthMeters}, {channelHalfLengthMeters, outerSouth}, cutawayBaseElevationMeters);

    constexpr float north = -static_cast<float>(channelHalfWidthMeters);
    constexpr float south = static_cast<float>(channelHalfWidthMeters);
    for (std::size_t cell = 0; cell < state.cellSurfaceOffsetsMeters.size(); ++cell) {
        const float west = static_cast<float>(channelGeometry.cellLengthMeters * static_cast<double>(cell) - channelHalfLengthMeters);
        const float east = west + static_cast<float>(channelGeometry.cellLengthMeters);
        const float height = static_cast<float>(channelGeometry.referenceDepthMeters + state.cellSurfaceOffsetsMeters[cell]);
        const float regionOffset = static_cast<float>(cell);
        faces.push_back({{west, north, east, south}, {height, height, 0.0f, surfaceFixtureCellMaterial + regionOffset}});
        faces.push_back({{west, south, east, south}, {static_cast<float>(cutawayBaseElevationMeters), height,
            1.0f, surfaceFixtureCutawayCellMaterial + regionOffset}});
        if (cell == 0) continue;
        const float previousHeight = static_cast<float>(channelGeometry.referenceDepthMeters + state.cellSurfaceOffsetsMeters[cell - 1]);
        if (height == previousHeight) continue;
        // The exposed riser is part of the same piecewise-constant fluid surface.
        faces.push_back({{west, north, west, south}, {std::min(height, previousHeight), std::max(height, previousHeight),
            height > previousHeight ? -1.0f : 1.0f,
            surfaceFixtureCellMaterial + (height > previousHeight ? regionOffset : regionOffset - 1.0f)}});
    }
    return faces;
}

} // namespace derivean::application::freeSurfaceLab
