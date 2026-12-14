#include "CheckProjection.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "initial-equilibrium/fn/Solve.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include <array>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <cstdio>
#include <map>
#include <numbers>

namespace derivean::engine::test {
namespace {
using Real = boost::multiprecision::cpp_dec_float_100;
using Coordinates = std::array<double, 3>;
using Vertices = std::map<Coordinates, std::size_t>;
constexpr double projectionTolerance = simulation::hydrostatic::relativeLayerVolumeTolerance;

struct LayerSum {
    Real volume{};
    Real energy{};
    Real magnitude{};
};

struct Geometry {
    Vertices vertices;
    std::array<Real, 3> moment{};
    Real volume{};

    std::size_t record(world::Vector3Double position, const Real& mass) {
        const Coordinates coordinates{position.coordinateX, position.coordinateY, position.coordinateZ};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            moment[axis] += mass * coordinates[axis] / 4;
        }
        return vertices.try_emplace(coordinates, vertices.size()).first->second;
    }
};

void checkLoads(const simulation::hydrostatic::HydrostaticBalance& balance, std::size_t count) {
    require(balance.pressureForcesNewtons.size() == count && balance.gravityForcesNewtons.size() == count,
            "S07 lost pressure or gravity resultants");
    double maximum = 0;
    for (std::size_t point = 0; point < count; ++point) {
        const auto gravity = balance.gravityForcesNewtons[point];
        const auto combined = addVectors(gravity, balance.pressureForcesNewtons[point]);
        const double relative = computeVectorLength(combined) / computeVectorLength(gravity);
        require(std::isfinite(relative), std::format("S07 nonfinite force residual at point {}", point));
        maximum = std::max(maximum, relative);
    }
    compare(maximum, balance.diagnostics.maximumRelativeForceResidual, "S07 relative volume force residual");
}
} // namespace

void checkProjection(const initialPlanet::Initialization& initial,
                     const simulation::hydrostatic::HydrostaticGeometry& reference, unsigned refinements,
                     double entropy) {
    const auto& planet = initial.planet;
    const auto& fields = *planet.sample->matter->fields;
    const auto count = planet.radial.shells.size();
    const auto solved = simulation::initialEquilibrium::solve(initial.parameters, count, refinements, 0);
    if (!solved) {
        throw std::runtime_error(solved.error());
    }
    const auto rebuilt = world::assembleMaterialFields(solved->geometry.points, fields.revision);
    require(rebuilt && solved->occupied.size() == count && !world::hasMaterialFieldGradients(fields) &&
                reference.layerByPoint == planet.layerByPoint && solved->geometry.layerByPoint == planet.layerByPoint &&
                solved->pressurePascalsByPoint.size() == fields.extents.size() &&
                planet.radial.diagnostics.iterations == solved->radial.diagnostics.iterations,
            "S07 projection lost uniform point fields, layer membership, pressures or iteration count");
    compareMatter(fields, **rebuilt);
    checkLoads(planet.balance, fields.extents.size());
    const auto& layout = planet.sample->matter->layout;
    const auto& expected = solved->geometry.layout;
    require(layout.coverage.lowerMeters == expected.coverage.lowerMeters &&
                layout.coverage.upperMeters == expected.coverage.upperMeters &&
                layout.cellWidthMeters == expected.cellWidthMeters &&
                layout.maximumReferences == expected.maximumReferences,
            "S07 published a different spatial layout");
    Geometry before, after;
    std::vector<LayerSum> sums(count);
    double greatest = 0;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto& extent = fields.extents[point];
        const auto location = std::format("S07 point {} ", point);
        const auto& state = planet.material.at(point);
        compare(state.specificEntropyJoulesPerKilogramKelvin, entropy, location + "entropy J/(kg K)", 1.e-9);
        const double pressure = solved->pressurePascalsByPoint.at(point);
        compare(state.pressurePascals, pressure, location + "Pa", 0.05);
        greatest = std::max(greatest, std::abs(state.pressurePascals - pressure));
        const auto components = world::pointComponents(fields, point);
        require(components.size() == 2, location + "expected Fe and silicate");
        const Real mass = Real(components.front().kilograms) + components.back().kilograms;
        const auto& origin = reference.points.at(point).extent;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            require(before.record(origin.cornersMeters[corner], mass) ==
                        after.record(extent.cornersMeters[corner], mass),
                    std::format("{}corner {} changed vertex connectivity", location, corner));
        }
        auto& current = sums.at(planet.layerByPoint.at(point));
        const double volume = world::materialVolumeCubicMeters(extent);
        after.volume += volume;
        current.volume += volume;
        current.energy += fields.internalEnergyJoules.at(point);
        current.magnitude += std::abs(fields.internalEnergyJoules.at(point));
    }
    for (std::size_t index = 0; index < count; ++index) {
        const auto& occupied = solved->occupied.at(index);
        const auto location = std::format("S07 occupied shell {} ", index);
        compare(sums[index].volume.convert_to<double>(), occupied.volumeCubicMeters, location + "m^3",
                projectionTolerance * occupied.volumeCubicMeters);
        compare(sums[index].energy.convert_to<double>(), occupied.internalEnergyJoules, location + "J",
                projectionTolerance * sums[index].magnitude.convert_to<double>());
    }
    const double radius = std::cbrt(after.volume.convert_to<double>() * 3 / (4 * std::numbers::pi));
    compare(planet.balance.diagnostics.equivalentRadiusMeters, radius, "S07 occupied equivalent radius m",
            projectionTolerance * radius);
    Coordinates center{}, offset{};
    for (std::size_t axis = 0; axis < 3; ++axis) {
        center[axis] = (after.moment[axis] / initial.parameters.massKilograms).convert_to<double>();
        offset[axis] =
            ((after.moment[axis] - before.moment[axis]) / initial.parameters.massKilograms).convert_to<double>();
        compare(offset[axis], 0, std::format("S07 center shift axis {} m", axis), projectionTolerance * radius);
    }
    std::printf(
        "S07 occupied | %zu vertices, %zu relaxation iterations, radius %.12g m, center (%.12g, %.12g, %.12g) m, "
        "shift (%.12g, %.12g, %.12g) m, max recovery difference %.12g Pa\n",
        after.vertices.size(), solved->relaxationIterations, radius, center[0], center[1], center[2], offset[0],
        offset[1], offset[2], greatest);
}
} // namespace derivean::engine::test
