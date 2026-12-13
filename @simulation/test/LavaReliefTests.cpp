#include "SimulationTestSupport.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-lava/constant/LavaMesh.hpp"
#include "world-lava/fn/LavaRelief.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

constexpr double radius = planet::planetReferenceRadiusMeters;
constexpr world::MaterialFrame frame{.axes = {{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}}};

std::vector<double> indexVolumes(world::LavaRelief& relief, const world::WorldGrid& grid, double initial = 0.) {
    std::vector<double> volumes(grid.totalCellCount, initial);
    if (!world::indexLava(relief, grid, volumes)) {
        throw std::runtime_error("Could not partition a finite lava deposit");
    }
    return volumes;
}

void checkFrame(int& failures) {
    const auto source = world::lavaLobe(frame, 0, 7.);
    requireSimulationCondition(failures,
                               source.direction == frame.axes[2] && source.radiusMeters == 16. * std::numbers::sqrt3 &&
                                   source.volumeCubicMeters == 7.,
                               "Station zero stays on the carried fracture");
    for (unsigned station = 1; station <= 72; ++station) {
        const auto lobe = world::lavaLobe(frame, station, 5.);
        const auto direction = world::lavaStationDirection(frame, radius, station);
        const auto offset = world::subtractVectors(direction, source.direction);
        const double expected = std::ldexp(32., (station - 1) / 8);
        const double angle = ((station - 1) % 8) * std::numbers::pi / 4.;
        const auto tangent = world::normalizeVector({offset.coordinateX, offset.coordinateY, 0.});
        // Allow several binary64 spacings at unit scale and a few nanometres
        // after projecting back to the planetary radius.
        requireSimulationNear(failures, "Unit station direction", world::computeVectorLength(direction), 1., 1.e-15,
                              "ratio");
        requireSimulationNear(failures, "Outer support radius", lobe.radiusMeters, std::sqrt(3.) * 1.5 * expected,
                              1.e-10, "m");
        requireSimulationNear(failures, "Source to station chord", radius * world::computeVectorLength(offset),
                              expected, 4.e-9, "m");
        requireSimulationNear(
            failures, "Transverse to strike sector order",
            world::computeVectorLength(world::subtractVectors(tangent, {std::cos(angle), std::sin(angle), 0.})), 0.,
            2.e-15, "ratio");
    }
}

void checkSupport(int& failures, const world::WorldGrid& grid) {
    const auto center = frame.axes[2];
    const auto cell = world::locateSurfaceCell(grid, center);
    const auto square = [](double shift, double halfWidth) {
        const auto corner = [&](double across, double up) {
            return world::normalizeVector({shift + halfWidth * across, halfWidth * up, radius});
        };
        return std::array{corner(-1., -1.), corner(1., -1.), corner(1., 1.), corner(-1., 1.)};
    };
    world::LavaRelief relief;
    requireSimulationCondition(failures,
                               world::lavaThicknessMeters(relief, cell, center, radius) == 0. &&
                                   world::lavaGradient(relief, cell, center, radius, radius) ==
                                       world::Vector3Double{} &&
                                   world::excludesLava(relief, cell, radius, square(0., 64.)),
                               "A bare surface needs no index");
    relief.lobes = {{center, 32., 1024. * std::numbers::pi}, {center, 32., 2048. * std::numbers::pi}};
    const auto volumes = indexVolumes(relief, grid, -6.);
    // The full integral of the two kernels is assigned to one cell. Preserve
    // the prior signed volume to within four spacings of the result.
    requireSimulationNear(failures, "Two peaks over a pre-existing correction", volumes[cell],
                          3072. * std::numbers::pi - 6., 8.e-12, "m³");
    const auto sample = [&](double chord) {
        const double angle = 2. * std::asin(.5 * chord / radius);
        return world::Vector3Double{std::sin(angle), 0., std::cos(angle)};
    };
    const auto height = [&](double chord) {
        return world::lavaThicknessMeters(relief, cell, sample(chord), radius);
    };
    requireSimulationNear(failures, "Combined peak", height(0.), 9., 1.e-14, "m");
    requireSimulationNear(failures, "Half radius", height(16.), 9. * 9. / 16., 1.e-14, "m");
    requireSimulationNear(failures, "Disk boundary", height(32.), 0., 1.e-26, "m");
    requireSimulationNear(failures, "Disk boundary gradient",
                          world::computeVectorLength(world::lavaGradient(relief, cell, sample(32.), radius, radius)),
                          0., 1.e-14, "m/m");
    requireSimulationCondition(failures,
                               height(31.99) > 0. && height(32.01) == 0. &&
                                   relief.maximumThicknessMeters[cell] >= height(0.) && relief.indices.size() == 2,
                               "Only the disk interior contributes and the sum stays bounded");
    requireSimulationCondition(failures,
                               !world::excludesLava(relief, cell, radius, square(0., 64.)) &&
                                   !world::excludesLava(relief, cell, radius, square(35., 5.)) &&
                                   world::excludesLava(relief, cell, radius, square(64., 5.)),
                               "Enclosed disk and crossing edge survive rejection, remote patch does not");
}

void checkGradient(int& failures, const world::WorldGrid& grid) {
    world::LavaRelief relief{.lobes = {world::lavaLobe(frame, 0, 4000.), world::lavaLobe(frame, 2, 8000.)}};
    indexVolumes(relief, grid);
    const double sampleRadius = 1.1 * radius;
    const auto direction = world::normalizeVector({12., 6., radius});
    const auto position = world::scaleVector(direction, sampleRadius);
    const auto cell = world::locateSurfaceCell(grid, direction);
    const auto gradient = world::lavaGradient(relief, cell, direction, radius, sampleRadius);
    for (const auto axis : frame.axes) {
        const auto height = [&](double displacement) {
            const auto point = world::addVectors(position, world::scaleVector(axis, displacement));
            return world::lavaThicknessMeters(relief, cell, world::normalizeVector(point), radius);
        };
        // One millimetre centred difference. Truncation scales as (0.001/32)².
        const double difference = (height(.001) - height(-.001)) / .002;
        requireSimulationNear(failures, "Off-axis overlap above the reference sphere",
                              world::computeDotProduct(gradient, axis), difference, 1.e-9, "m/m");
    }
}

void checkCorner(int& failures, const world::WorldGrid& grid) {
    const auto vertex = world::normalizeVector({1., -1., 1.});
    world::LavaRelief relief{.lobes = {{vertex, 32., 3.}}};
    const auto volumes = indexVolumes(relief, grid);
    requireSimulationCondition(failures, relief.indices.size() == 3, "Exactly three panels meet at the vertex");
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        if (volumes[cell] > 0.) {
            // Three equal 120 degree sectors, allowing 1 nm of projection error over 32 m.
            requireSimulationNear(failures, "Corner sector", volumes[cell], 1., 1.e-10, "m³");
            requireSimulationNear(failures, "Identical peak from each incident panel",
                                  world::lavaThicknessMeters(relief, cell, vertex, radius),
                                  9. / (1024. * std::numbers::pi), 1.e-17, "m");
        }
    }
}

// Independently integrate thin circular rings crossing the X=0 plane.
// A ring at angular radius a, centred at positive latitude b, subtends
// 2 acos(tan(b)/tan(a)) on the negative side. Substitute a squared
// parameter from the first tangent to remove its square-root endpoint.
double negativeFraction(double chord, double latitude, unsigned intervals) {
    const double start = 2. * std::sin(.5 * latitude) / chord;
    const double range = 1. - start * start;
    double sum = 0.;
    for (unsigned index = 1; index < intervals; ++index) {
        const double parameter = static_cast<double>(index) / intervals;
        const double squared = start * start + range * parameter * parameter;
        const double angle = 2. * std::asin(.5 * chord * std::sqrt(squared));
        const double fraction = std::acos(std::tan(latitude) / std::tan(angle)) / std::numbers::pi;
        const double density = 3. * (1. - squared) * (1. - squared);
        sum += (index % 2 ? 4. : 2.) * density * fraction * 2. * range * parameter;
    }
    return sum / (3. * intervals);
}

void checkSplit(int& failures, const world::WorldGrid& grid, double width) {
    const double chord = width / radius;
    const double latitude = .31 * chord;
    const double diagonal = std::cos(latitude) / std::numbers::sqrt2;
    const world::Vector3Double center{std::sin(latitude), diagonal, diagonal};
    world::LavaRelief relief{.lobes = {{center, width, 1.}}};
    const auto volumes = indexVolumes(relief, grid);
    double negative = 0.;
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        if (grid.cellDirections[cell].coordinateX < 0.) {
            negative += volumes[cell];
        }
    }
    const double coarse = negativeFraction(chord, latitude, 512);
    const double fine = negativeFraction(chord, latitude, 2048);
    // Composite Simpson (DLMF 3.5.7). Check refinement and keep a separate
    // binary64 summation allowance for the multi-cell partition.
    requireSimulationNear(failures, "Ring reference refinement", coarse, fine, 2.e-10, "fraction");
    requireSimulationNear(failures, "Off-centre disk crossing the panel seam", negative, fine, 2.e-11, "m³");
    requireSimulationNear(failures, "One station, all owners", std::accumulate(volumes.begin(), volumes.end(), 0.), 1.,
                          1.e-14, "m³");
}

void checkWholeSphere(int& failures, const world::WorldGrid& grid) {
    // At the limiting chord 2R the kernel is proportional to (1 + x)².
    // The integral over -1 <= x <= 0 is exactly 1/8 of the total.
    world::LavaRelief relief{.lobes = {{frame.axes[0], 2. * radius, 8.}}};
    auto volumes = indexVolumes(relief, grid);
    double negative = 0.;
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        if (grid.cellDirections[cell].coordinateX < 0.) {
            negative += volumes[cell];
        }
    }
    requireSimulationNear(failures, "Full sphere reaches its antipode smoothly", negative, 1., 1.e-13, "m³");
    requireSimulationCondition(
        failures, relief.indices.size() == grid.totalCellCount && relief.offsets.back() == grid.totalCellCount,
        "A diameter cap covers every angular owner once");
    const auto before = volumes;
    relief.lobes.clear();
    requireSimulationCondition(failures,
                               world::indexLava(relief, grid, volumes) && volumes == before && relief.indices.empty() &&
                                   relief.offsets.back() == 0 && std::ranges::max(relief.maximumThicknessMeters) == 0.,
                               "Rebuilding an empty index drops prior support and adds no volume");
}

} // namespace

int runLavaReliefTests() {
    int failures{};
    checkFrame(failures);
    const auto grid = world::buildWorldGrid(3, planet::referenceRadiiMeters, radius);
    const auto even = world::buildWorldGrid(6, planet::referenceRadiiMeters, radius);
    if (!grid || !even) {
        throw std::runtime_error("Could not construct lava test grids");
    }
    checkSupport(failures, *grid);
    checkGradient(failures, *grid);
    checkCorner(failures, *grid);
    checkSplit(failures, *even, world::firstLavaRadiusMeters);
    checkSplit(failures, *even, 1.04 * radius);
    checkWholeSphere(failures, *even);
    // Projected length onto a remote edge plane is nearly zero here.
    world::LavaRelief relief{.lobes = {{{0., .25881904510252074, .9659258262890682}, 6'640'810., 1.}}};
    auto volumes = indexVolumes(relief, *grid);
    requireSimulationNear(failures, "Broad cap centred on an edge normal", volumes[29], volumes[35], 1.e-15, "m³");
    const auto before = volumes;
    relief.lobes.push_back({frame.axes[2], 32., -1.});
    requireSimulationCondition(failures, !world::indexLava(relief, *grid, volumes) && volumes == before,
                               "A late negative amount cannot add earlier volumes");
    return failures;
}

} // namespace derivean::simulation::test
