#pragma once
#include "camera/fn/FlightProjection.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "voxel-render/fn/DrawFlightTerrain.hpp"
#include "voxel-render/fn/PrepareFlightTerrain.hpp"
#include "voxel-terrain/TerrainImage.hpp"
#include <chrono>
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
                         const render::VoxelLighting& lighting = light, double* recordedMilliseconds = nullptr) {
    const auto width = view.viewport.leftPixels + view.viewport.widthPixels + (view.viewport.leftPixels ? 17 : 0);
    const auto height = view.viewport.topPixels + view.viewport.heightPixels + (view.viewport.topPixels ? 9 : 0);
    auto image = readGpuImage(graphics, width, height, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
        const auto started = std::chrono::steady_clock::now();
        const bool recorded =
            render::drawFlightTerrain(graphics, commands, target, width, height, view, terrain, lighting);
        if (recordedMilliseconds) {
            *recordedMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        }
        return recorded;
    });
    graphics.voxelTerrainResources().flight().publishCoverage(true);
    return image;
}

void comparePacking(GraphicsDevice& graphics, const Coverage& coverage, const engine::voxelStream::Frame& frame,
                    const render::FlightTile& tile, const FlightView& view, const render::VoxelLighting& lighting);
void checkFlightPresentation(GraphicsDevice& graphics);
void checkFlightRecovery(GraphicsDevice& graphics);
void checkFlightSources(GraphicsDevice& graphics);
std::vector<std::uint8_t> readCoverage(GraphicsDevice& graphics, const FlightView& view);
double wallErrorPixels(const FlightView& view, const engine::voxelView::Ray& ray, double distanceMeters,
                       double Vector3Double::* axis, double planeMeters);
void measureDepth(GraphicsDevice& graphics, const FlightView& view, unsigned column, unsigned row);
void checkCrowdedShadows(GraphicsDevice& graphics);
bool checkOrthographicShadow(GraphicsDevice& graphics);
void measureTerrainLighting(GraphicsDevice& graphics, const Coverage& coverage);
void checkOptics(GraphicsDevice& graphics);
engine::voxelStream::Frame nativeFrame(const engine::voxelStream::Source& source, engine::voxelGrid::VoxelBox box);
void checkSelection(const engine::voxelStream::Frame& frame, const FlightView& view, const Coverage& coverage,
                    bool visible, bool hasCrossing = true);
void checkFlightResize(GraphicsDevice& graphics);
void checkFlightFocus(GraphicsDevice& graphics);
std::vector<float> nativeDepths(GraphicsDevice& graphics, const FlightView& view);
void checkCrossings(GraphicsDevice& graphics);
void checkDelayedEntry(GraphicsDevice& graphics);
void checkCandidates(GraphicsDevice& graphics);
std::size_t nativePixelCount(GraphicsDevice& graphics, const FlightView& view);
double readNativeDistance(GraphicsDevice& graphics, const FlightView& view, unsigned column, unsigned row);
void checkConnected(GraphicsDevice& graphics);
void checkOutsideSlope(GraphicsDevice& graphics);
void checkInsideSlope(GraphicsDevice& graphics);
void checkGrazing(GraphicsDevice& graphics);
void checkDiagonal(GraphicsDevice& graphics);
void checkForeground(GraphicsDevice& graphics);
void checkReturnCoverage(GraphicsDevice& graphics, const FlightView& view, const Coverage& source,
                         const render::FlightTerrain& terrain, const Image& cold, const Image& returned);
void checkCoverageHistory(GraphicsDevice& graphics);
void checkPageVisibility(GraphicsDevice& graphics);
void checkPageCorner(GraphicsDevice& graphics);
void checkSurfaceTiles(GraphicsDevice& graphics);
void checkFlightSky(GraphicsDevice& graphics, const Coverage& coverage,
                    const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot);
void checkPlanet(GraphicsDevice& graphics);
void checkTransfers(GraphicsDevice& graphics);
void checkMotion(GraphicsDevice& graphics);
} // namespace derivean::application::test::flightTerrain
