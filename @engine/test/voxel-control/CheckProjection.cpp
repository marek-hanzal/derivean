#include "CheckVoxelControls.hpp"
#include "planet-run/RunExpectations.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::engine::test::voxelControl {
namespace {
using namespace voxelGrid;
using namespace voxelView;
using planetChecks::checked;

void checkCoordinates() {
    const std::array cases{std::pair{0.125, 1},
                           std::pair{0., 0},
                           std::pair{std::nextafter(0., -1.), -1},
                           std::pair{-0.125, -1},
                           std::pair{std::nextafter(-0.125, -1.), -2},
                           std::pair{-1., -8}};
    for (const auto& [coordinate, expected] : cases) {
        require(voxelIndexAt({coordinate, coordinate, coordinate}) == VoxelIndex{expected, expected, expected},
                std::format("half-open native coordinates near and below zero at {:.17g} m", coordinate));
    }
    require(voxelStream::regionContaining({-2, std::nextafter(-2., -3.), -0.125}) ==
                voxelStream::RegionCoordinate{-1, -2, -1},
            "negative region addressing must agree with the signed voxel grid");
    require(!buildGeometry({}, {{0, 0, 0}, {1, 1, 1}}), "missing committed matter must not become empty geometry");
}

void checkPole() {
    constexpr world::Vector3Double pole{0, 6'371'000.125, 0};
    const auto initial = checked(makeView(pole, {0, 1, 0}));
    const auto side = checked(orbit(initial, std::numbers::pi / 8, -initial.elevationRadians));
    const auto close = checked(zoom(side, 4));
    const auto view = checked(pan(close, -0.125, 0.25));
    const auto projection = checked(project(view, 640, 320));
    const auto shifted = checked(project(view, 640, 320, world::Vector3Double{3, 6'371'002, -2}));
    compare(world::computeDotProduct(projection.towardCamera, view.outwardDirection), 0, "side view radial cosine",
            1e-14);
    compare(projection.widthMeters, 0.5, "magnified width [m]");
    compare(projection.heightMeters, 0.25, "magnified height [m]");
    require(view.surfaceMeters == pole && view.elevationRadians == 0, "orbit, zoom or pan changed the polar anchor");
    const auto focalPoint = world::addVectors(pole, view.focusOffsetMeters);
    const auto bounds = visibleBounds(projection);
    const auto regions = checked(voxelStream::regionsCovering(bounds, focalPoint));
    for (const auto column : {0U, 319U, 639U}) {
        for (const auto row : {0U, 159U, 319U}) {
            const auto ray = checked(pixelRay(projection, column, row));
            const auto rebased = checked(pixelRay(shifted, column, row));
            const auto entry = clipPosition(projection, ray.originMeters);
            const auto rebasedEntry = clipPosition(shifted, ray.originMeters);
            const auto exitPosition =
                world::addVectors(ray.originMeters, world::scaleVector(ray.direction, ray.maximumDistanceMeters));
            const auto exit = clipPosition(projection, exitPosition);
            // A planet-space conversion rounds by up to one binary64 ulp at Earth radius (~0.93 nm).
            // The shorter viewport spans a quarter metre, so allow 8e-9 in normalized clip XY.
            compare(entry.coordinateX, (column + 0.5) / 320 - 1, "pixel ray near-plane clip X", 8e-9);
            compare(entry.coordinateY, 1 - (row + 0.5) / 160, "pixel ray near-plane clip Y", 8e-9);
            compare(entry.coordinateZ, 0, "pixel ray near-plane depth", 1e-14);
            compare(exit.coordinateZ, 1, "pixel ray far-plane depth", 1e-14);
            compare(world::computeVectorLengthSquared(world::subtractVectors(rebasedEntry, entry)), 0,
                    "rebased clip displacement squared", 1e-27);
            require(voxelIndexAt(rebased.originMeters) == voxelIndexAt(ray.originMeters),
                    "rebased polar ray changed planetary voxel identity");
            for (const auto endpoint : {ray.originMeters, exitPosition}) {
                const auto region = voxelStream::regionContaining(endpoint);
                require(region && std::ranges::find(regions, *region) != regions.end(),
                        "a polar camera ray endpoint fell outside the requested regions");
            }
        }
    }
}
} // namespace

void checkProjection() {
    checkCoordinates();
    checkPole();
}
} // namespace derivean::engine::test::voxelControl
