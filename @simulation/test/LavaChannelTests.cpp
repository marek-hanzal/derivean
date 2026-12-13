#include "SimulationTestSupport.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-lava/fn/LavaChannel.hpp"
#include "world-terrain-index/fn/IndexRifts.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::test {
namespace {

constexpr world::TerrainRift channel{
    .halfLengthMeters = 12.,
    .halfMouthMeters = 1.,
    .halfBaseMeters = 3.,
    .overlapMeters = 8.,
    .halfStepMeters = 4.,
    .flankWidthMeters = 20.,
    .tipLengthMeters = 2.,
};

void checkSection(int& failures) {
    // The central 20 m end at the shoulders. The opening is 40 m²,
    // giving 2 m of uplift on the low side above 8 m of overlap.
    requireSimulationCondition(failures,
                               world::lavaChannelAreaSquareMeters(channel) == 40. &&
                                   world::lavaChannelCapacityMeters(channel) == 10.,
                               "Two metre mouth, twenty metre reach, no room in either tapered end");
    // Up to 8 m the wetted width decreases linearly from 6 to 2 m.
    // The first two metres occupy a 6-to-5 m trapezoid. At 8 m
    // both triangular wings are full. Only the mouth rises further.
    constexpr std::array heights{0., 2., 4., 8., 9., 10.};
    constexpr std::array volumes{0., 220., 400., 640., 680., 720.};
    for (std::size_t sample = 0; sample < heights.size(); ++sample) {
        // Allow eight binary64 spacings at the largest section and depth.
        requireSimulationNear(failures, "Floor volume below or above both side gaps",
                              world::lavaChannelVolumeCubicMeters(channel, heights[sample]), volumes[sample], 1.e-12,
                              "m³");
        requireSimulationNear(failures, "Recover height above the original floor",
                              world::lavaChannelFillMeters(channel, volumes[sample]), heights[sample], 1.5e-14, "m");
    }
    // Here the change of wetted width is below one spacing of the base.
    constexpr double tiny = 0x1p-80;
    requireSimulationNear(failures, "Tiny pulse divided by the full base area",
                          world::lavaChannelFillMeters(channel, 120. * tiny), tiny, 2.e-15 * tiny, "m");
    requireSimulationCondition(failures,
                               world::lavaChannelFillMeters(channel, 721.) == 10. &&
                                   world::lavaChannelVolumeCubicMeters(channel, 11.) == 720.,
                               "Surplus above the lower lip stays out of the channel");
    auto narrow = channel;
    narrow.halfBaseMeters = narrow.halfMouthMeters;
    narrow.halfStepMeters = -4.;
    requireSimulationCondition(failures,
                               world::lavaChannelVolumeCubicMeters(narrow, 4.) == 160. &&
                                   world::lavaChannelFillMeters(narrow, 160.) == 4.,
                               "Parallel walls, opposite throw and no wing volume");
    auto closed = channel;
    closed.halfMouthMeters = 0.;
    auto pointed = channel;
    pointed.tipLengthMeters = pointed.halfLengthMeters;
    for (const auto& absent : {closed, pointed}) {
        requireSimulationCondition(
            failures,
            world::lavaChannelAreaSquareMeters(absent) == 0. && world::lavaChannelCapacityMeters(absent) == 0. &&
                world::lavaChannelFillMeters(absent, 1.) == 0. && world::lavaChannelVolumeCubicMeters(absent, 1.) == 0.,
            "A closed mouth or two touching tips cannot receive a pulse");
    }
}

world::Terrain indexedChannel(const world::WorldGrid& grid, double angle, world::TerrainRift rift = channel) {
    const world::Vector3Double outward{std::sin(angle), 0., std::cos(angle)};
    const world::Vector3Double normal{std::cos(angle), 0., -std::sin(angle)};
    rift.frame = {world::scaleVector(outward, grid.planetRadiusMeters),
                  {normal, world::Vector3Double{0., 1., 0.}, outward}};
    world::Terrain terrain{.radiusMeters = grid.planetRadiusMeters, .rifts = {rift}};
    if (!world::indexRifts(terrain, grid)) {
        return {};
    }
    return terrain;
}

void checkInterior(int& failures, const world::WorldGrid& grid) {
    auto terrain = indexedChannel(grid, 0.);
    requireSimulationCondition(failures, terrain.indices.size() == 1, "Channel fully inside a single stock cell");
    if (terrain.rifts.empty()) {
        return;
    }
    std::vector<double> volumes(grid.totalCellCount, -1.);
    const auto initial = volumes;
    requireSimulationCondition(failures, world::addLavaChannelVolumes(terrain, grid, volumes) && volumes == initial,
                               "A bare rift leaves the pre-existing transfer unchanged");
    auto& lava = terrain.rifts.front().lava;
    for (const world::LavaChannel invalid :
         {world::LavaChannel{7., 1., 1.}, {8., 2., 1.}, {8., 1., 0.}, {-1., 0., 0.}}) {
        lava = invalid;
        requireSimulationCondition(failures,
                                   !world::addLavaChannelVolumes(terrain, grid, volumes) && volumes == initial,
                                   "Reject unsupported roofs, overfill, unroofed voids and negative rock");
    }
    lava = {8., 1., 1.};
    auto expected = initial;
    expected[world::surfaceIndex(3, 4, 1, 1)] += 680.;
    requireSimulationCondition(failures, world::addLavaChannelVolumes(terrain, grid, volumes) && volumes == expected,
                               "640 m³ below and 40 m³ above a free 40 m³ interval, charged exactly once");
}

void checkPanelSeam(int& failures, const world::WorldGrid& grid) {
    auto terrain = indexedChannel(grid, std::numbers::pi / 4.);
    requireSimulationCondition(failures, terrain.indices.size() == 2, "Two owners at a reversed panel seam");
    if (terrain.rifts.empty()) {
        return;
    }
    terrain.rifts.front().lava = {8., 1., 1.};
    std::vector<double> volumes(grid.totalCellCount);
    requireSimulationCondition(failures, world::addLavaChannelVolumes(terrain, grid, volumes),
                               "Integrate both the floor and the roof through the panel seam");
    // Allow four nanometres of angular projection error over 9 m by 20 m.
    for (const auto cell : {world::surfaceIndex(3, 4, 2, 1), world::surfaceIndex(3, 0, 1, 2)}) {
        requireSimulationNear(failures, "Half the rock on either side", volumes[cell], 340., 4.e-9 * 9. * 20., "m³");
    }
    requireSimulationCondition(failures, std::accumulate(volumes.begin(), volumes.end(), 0.) == 680.,
                               "No stock lost or duplicated across panels");
}

void checkThinFill(int& failures, const world::WorldGrid& grid) {
    auto narrow = channel;
    narrow.halfMouthMeters = 0.4;
    narrow.halfBaseMeters = 1.7;
    // In binary64 (1.7 - 0.4) + 0.4 falls one spacing short of the base.
    // The old roof over that interval must never add more than the pulse.
    narrow.lava.fillMeters = 0x1p-180;
    const auto terrain = indexedChannel(grid, std::numbers::pi / 4., narrow);
    std::vector<double> volumes(grid.totalCellCount);
    requireSimulationCondition(failures, world::addLavaChannelVolumes(terrain, grid, volumes),
                               "A sub-voxel pulse still spans the seam");
    const double expected = 68. * narrow.lava.fillMeters;
    requireSimulationNear(failures, "A thin floor occupying the full 3.4 by 20 m base to binary64 precision",
                          std::accumulate(volumes.begin(), volumes.end(), 0.), expected, 2.e-15 * expected, "m³");
}

void checkCorner(int& failures) {
    constexpr double radius = 6.e6;
    const auto grid = world::buildWorldGrid(2, std::array{radius - 100., radius}, radius);
    auto rift = channel;
    constexpr double diagonal = std::numbers::sqrt2 / 2.;
    rift.frame = {{0., 0., radius}, {{{diagonal, -diagonal, 0.}, {diagonal, diagonal, 0.}, {0., 0., 1.}}}};
    rift.lava.fillMeters = 2.;
    world::Terrain terrain{.radiusMeters = radius, .rifts = {rift}};
    std::vector<double> volumes(world::surfaceCellCount(2));
    requireSimulationCondition(
        failures, grid && world::indexRifts(terrain, *grid) && world::addLavaChannelVolumes(terrain, *grid, volumes),
        "Diagonal channel crosses four cells at the shared corner");
    // In a transverse half, the minor quadrant takes |x| metres of strike
    // on either side of the centre. The correction from the great circle
    // R asin(x/sqrt(R²-x²)) is below 10^-12 m for |x| <= 3 m.
    // First moment of a 2.5 by 2 rectangle and 0.5 by 2 triangle.
    constexpr double minor = 2. * (6.25 + 0.5 * (2.5 + 0.5 / 3.));
    for (unsigned row = 0; row < 2; ++row) {
        for (unsigned column = 0; column < 2; ++column) {
            requireSimulationNear(failures, "Oblique edge crosses both banks and the floor",
                                  volumes[world::surfaceIndex(2, 4, column, row)], row == column ? 110. - minor : minor,
                                  2.e-11, "m³");
        }
    }
}

void checkWing(int& failures) {
    // A small sphere makes the edge curvature measurable. At angle t along
    // strike the seam cuts x = R s cos(t) / sqrt(1 - s² sin²(t)). The cut
    // stays beyond the level part at x = 2.5 m, leaving 2(3-x)² m² of rock.
    constexpr double radius = 100.;
    constexpr double offset = 2.75 / radius;
    const auto grid = world::buildWorldGrid(3, std::array{90., radius}, radius);
    if (!grid) {
        requireSimulationCondition(failures, false, "Construct curved stock edge for lava");
        return;
    }
    auto terrain = indexedChannel(*grid, std::numbers::pi / 4. - std::asin(offset));
    if (terrain.rifts.empty()) {
        requireSimulationCondition(failures, false, "Index overhanging wing on a curved edge");
        return;
    }
    std::vector<double> volumes(grid->totalCellCount);
    terrain.rifts.front().lava.fillMeters = 2.;
    requireSimulationCondition(failures, world::addLavaChannelVolumes(terrain, *grid, volumes),
                               "Only an undercut wing reaches the neighbouring panel");
    // Integrate x and x² independently in closed form. Subtraction in
    // the second moment costs up to 10 spacings of 4 R³ times 0.1 rad.
    constexpr double limit = 10. / radius;
    const double cosine = std::sqrt(1. - offset * offset);
    const double first = radius * std::asin(offset * std::sin(limit));
    const double second = radius * radius * (limit - cosine * std::atan(cosine * std::tan(limit)));
    const double expected = 4. * radius * (9. * limit - 6. * first + second);
    requireSimulationNear(failures, "Curved sliver under the high bank", volumes[world::surfaceIndex(3, 0, 1, 2)],
                          expected, 6.e-10, "m³");
    requireSimulationNear(failures, "Complete pulse across a curved sliver and its complement",
                          std::accumulate(volumes.begin(), volumes.end(), 0.), 220., 1.e-13, "m³");
}

} // namespace

int runLavaChannelTests() {
    int failures{};
    checkSection(failures);
    constexpr double radius = 6.e6;
    const auto grid = world::buildWorldGrid(3, std::array{radius - 100., radius}, radius);
    if (!grid) {
        requireSimulationCondition(failures, false, "Construct stock grid for lava");
        return failures;
    }
    checkInterior(failures, *grid);
    checkPanelSeam(failures, *grid);
    checkThinFill(failures, *grid);
    checkCorner(failures);
    checkWing(failures);
    return failures;
}

} // namespace derivean::simulation::test
