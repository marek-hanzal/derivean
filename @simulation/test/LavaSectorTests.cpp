#include "SimulationTestSupport.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-lava-balance/fn/DistributeLava.hpp"
#include "world-lava-balance/fn/DistributeSector.hpp"
#include "world-lava/schema/LavaLobe.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace derivean::simulation::test {
namespace {

constexpr double radius = planet::planetReferenceRadiusMeters;
constexpr double firstReach = 48. * std::numbers::sqrt3;
constexpr double lastReach = 12288. * std::numbers::sqrt3;

void checkForward(int& failures, const world::WorldGrid& grid) {
    const world::LavaLobe lobe{{0., 0., 1.}, firstReach, 1., firstReach / 3., {1., 0., 0.}};
    const auto select = [&](double across, double up) {
        return world::locateSurfaceCell(grid, {across, up, radius});
    };
    const std::array cells{select(-1., 1.), select(1., 1.), select(1., -1.), select(-1., -1.)};
    std::vector<double> volumes(grid.totalCellCount, -1.);
    requireSimulationCondition(failures, world::distributeSectorVolume(grid, lobe, cells, volumes),
                               "Sector centred at a four-cell vertex");
    requireSimulationCondition(failures, volumes[cells[0]] == -1. && volumes[cells[3]] == -1.,
                               "Zero deposition behind the vent");
    for (const auto cell : {cells[1], cells[2]}) {
        requireSimulationNear(failures, "Forward halves over signed prior volumes", volumes[cell], -.5, 1.e-14, "m³");
    }
}

void checkThreePanels(int& failures, const world::WorldGrid& grid) {
    const world::LavaLobe lobe{world::normalizeVector({1., 1., 1.}), firstReach, 1., firstReach / 3.,
                               world::normalizeVector({2., -1., -1.})};
    const std::array cells{world::locateSurfaceCell(grid, {1.01, 1., 1.}),
                           world::locateSurfaceCell(grid, {1., 1.01, 1.}),
                           world::locateSurfaceCell(grid, {1., 1., 1.01})};
    std::vector<double> volumes(grid.totalCellCount);
    requireSimulationCondition(failures, world::distributeSectorVolume(grid, lobe, cells, volumes),
                               "Sector on three cube panels");
    // Integrate cos⁴ between ±60° and divide by its integral between ±90°.
    // The vent coincides with a grid vertex. Allow binary64 quadrature roundoff.
    constexpr double central = 2. / 3. + 7. * std::numbers::sqrt3 / (12. * std::numbers::pi);
    requireSimulationNear(failures, "Panel bisected by the axis", volumes[cells.front()], central, 2.e-14, "m³");
    for (const auto cell : {cells[1], cells[2]}) {
        requireSimulationNear(failures, "Thirty degrees on each flank", volumes[cell], .5 * (1. - central), 2.e-14,
                              "m³");
    }
}

// Independent ring calculation. The half-width of the negative X arc
// at spherical distance θ is acos(tan(latitude)/tan(θ)). Intersect it
// with the forward half-plane and integrate cos⁴ using its harmonics.
double angularShare(double angle) {
    return (angle + 2. * std::sin(2. * angle) / 3. + std::sin(4. * angle) / 12.) / std::numbers::pi;
}

double ringReference(double chord, double ratio, double latitude, double tilt, unsigned intervals) {
    const double first = 2. * std::sin(.5 * latitude) / chord;
    const auto integrate = [&](double cutoff) {
        if (first >= cutoff) {
            return 0.;
        }
        // Use a fourth power to resolve near-axis rings and regularize
        // first contact. Composite Simpson (DLMF 3.5.7) per compact kernel.
        const double range = cutoff * cutoff - first * first;
        double sum = 0.;
        for (unsigned index = 1; index < intervals; ++index) {
            const double parameter = static_cast<double>(index) / intervals;
            const double squared = first * first + range * parameter * parameter * parameter * parameter;
            const double angle = 2. * std::asin(.5 * chord * std::sqrt(squared));
            const double half = std::acos(std::tan(latitude) / std::tan(angle));
            const double lower = std::max(-.5 * std::numbers::pi, -half - tilt);
            const double upper = std::min(.5 * std::numbers::pi, half - tilt);
            if (upper > lower) {
                const double remaining = 1. - squared / (cutoff * cutoff);
                sum += (index % 2 ? 4. : 2.) * parameter * parameter * parameter * remaining * remaining *
                       (angularShare(upper) - angularShare(lower));
            }
        }
        return sum * 4. * range / intervals;
    };
    return (integrate(1.) - integrate(ratio)) / (1. - ratio * ratio);
}

std::array<std::uint32_t, 4> seamCells(const world::WorldGrid& grid) {
    const auto locate = [&](double across, double up) {
        return world::locateSurfaceCell(grid, {across, radius + up, radius - up});
    };
    return {locate(-1., 1.), locate(-1., -1.), locate(1., 1.), locate(1., -1.)};
}

void checkSeam(int& failures, const world::WorldGrid& grid, double reach, double ratio, double offset, double tilt) {
    const double chord = reach / radius;
    const double latitude = offset * chord;
    const double diagonal = std::cos(latitude) / std::numbers::sqrt2;
    const world::Vector3Double center{std::sin(latitude), diagonal, diagonal};
    const double along = std::sin(latitude) * std::cos(tilt) / std::numbers::sqrt2;
    const double side = std::sin(tilt) / std::numbers::sqrt2;
    const world::Vector3Double axis{-std::cos(latitude) * std::cos(tilt), along + side, along - side};
    const world::LavaLobe lobe{center, reach, 1., reach * ratio, axis};
    const auto cells = seamCells(grid);
    std::vector<double> volumes(grid.totalCellCount);
    char inputs[160];
    std::snprintf(inputs, sizeof(inputs),
                  "Panel seam at reach %.9g m, inner ratio %.6g, offset %.6g radii, tilt %.6g rad", reach, ratio,
                  offset, tilt);
    requireSimulationCondition(failures, world::distributeSectorVolume(grid, lobe, cells, volumes), inputs);
    const double negative = volumes[cells[0]] + volumes[cells[1]];
    const double coarse = ringReference(chord, ratio, latitude, tilt, 2048);
    const double fine = ringReference(chord, ratio, latitude, tilt, 8192);
    // Compare the finer estimate within the convergence envelope of
    // both composite rules, allowing for rounding of the projected chords.
    requireSimulationNear(failures, "Independent ring refinement", coarse, fine, 2.e-11, "fraction");
    requireSimulationNear(failures, inputs, negative, fine, 2.e-12, "m³");
    requireSimulationNear(failures, "All owners together", std::accumulate(volumes.begin(), volumes.end(), 0.), 1.,
                          1.e-15, "m³");
    requireSimulationCondition(failures, std::ranges::min(volumes) >= 0. && (fine <= 0. || negative > 0.),
                               "Grazing shares remain positive and every allocation is nonnegative");
}

void checkUniformRing(int& failures, const world::WorldGrid& grid) {
    const auto cells = seamCells(grid);
    const auto center = world::normalizeVector({-.17 * lastReach, radius, radius + .34 * lastReach});
    const auto forward = world::normalizeVector(world::computeCrossProduct({0., 0., 1.}, center));
    const auto transverse = world::computeCrossProduct(center, forward);
    std::vector<double> sum(grid.totalCellCount), outer(grid.totalCellCount), inner(grid.totalCellCount);
    for (unsigned sector = 0; sector < 8; ++sector) {
        const double angle = sector * std::numbers::pi / 4.;
        const auto axis = world::addVectors(world::scaleVector(forward, std::cos(angle)),
                                            world::scaleVector(transverse, std::sin(angle)));
        requireSimulationCondition(
            failures, world::distributeSectorVolume(grid, {center, lastReach, .125, .5 * lastReach, axis}, cells, sum),
            "One eighth of a uniform ring");
    }
    // Eight equal sectors cancel the angular weights. The two disks
    // have reference areas in ratio 4:1, evaluated by the disk owner.
    requireSimulationCondition(failures,
                               world::distributeLavaVolume(grid, {center, lastReach, 4.}, cells, outer) &&
                                   world::distributeLavaVolume(grid, {center, .5 * lastReach, 1.}, cells, inner),
                               "Independent difference of circular profiles");
    for (const auto cell : cells) {
        requireSimulationNear(failures, "Off-centre uniform ring in each incident cell", sum[cell],
                              (outer[cell] - inner[cell]) / 3., 2.e-12, "m³");
    }
}

void checkRejection(int& failures, const world::WorldGrid& grid) {
    const auto cells = seamCells(grid);
    const world::LavaLobe lobe{world::normalizeVector({0., 1., 1.}), firstReach, 1., firstReach / 3., {1., 0., 0.}};
    const std::vector<double> original(grid.totalCellCount, 7.);
    const auto rejects = [&](const world::LavaLobe& candidate, std::span<const std::uint32_t> owners) {
        auto volumes = original;
        return !world::distributeSectorVolume(grid, candidate, owners, volumes) && volumes == original;
    };
    requireSimulationCondition(failures, rejects(lobe, std::span{cells}.first(3)),
                               "Omitted forward cell cannot create a partial allocation");
    requireSimulationCondition(failures, rejects(lobe, std::array{cells[2], cells[2]}),
                               "Repeating one half cannot account for the other");
    auto invalid = lobe;
    invalid.axis = invalid.direction;
    requireSimulationCondition(failures, rejects(invalid, cells), "A non-tangent axis has no sector");
    invalid = lobe;
    invalid.innerRadiusMeters = invalid.radiusMeters;
    requireSimulationCondition(failures, rejects(invalid, cells), "A collapsed ring has no finite peak");
}

} // namespace

int runLavaSectorTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(6, planet::referenceRadiiMeters, radius);
    if (!grid) {
        throw std::runtime_error("Could not build lava sector test grid");
    }
    checkForward(failures, *grid);
    checkThreePanels(failures, *grid);
    checkSeam(failures, *grid, firstReach, 1. / 3., .21, .84);
    checkSeam(failures, *grid, lastReach, .5, .31, 1.98);
    checkSeam(failures, *grid, lastReach, .5, 1.e-5, .3);
    checkSeam(failures, *grid, lastReach, .5, .999, 0.);
    checkUniformRing(failures, *grid);
    checkRejection(failures, *grid);
    return failures;
}
} // namespace derivean::simulation::test
