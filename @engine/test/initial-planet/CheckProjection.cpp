#include "CheckProjection.hpp"
#include "RelaxationLimit.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "initial-equilibrium/fn/Solve.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <array>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <cstdio>
#include <limits>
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

void checkLayout(const world::SpatialLayout& layout, const world::MaterialFields& fields) {
    // At zero margin v2 has to regenerate these bounds using the final coordinates alone.
    double width = 0;
    for (auto axis : world::coordinateAxes) {
        double lower = std::numeric_limits<double>::infinity();
        double upper = -lower;
        for (const auto& extent : fields.extents) {
            const auto [first, last] = std::ranges::minmax_element(extent.cornersMeters, std::less{}, axis);
            lower = std::min(lower, (*first).*axis);
            upper = std::max(upper, (*last).*axis);
            width = std::max(width, (*last).*axis - (*first).*axis);
        }
        compare(layout.coverage.lowerMeters.*axis, lower, "S07 lower bound m");
        compare(layout.coverage.upperMeters.*axis, upper, "S07 upper bound m");
    }
    compare(layout.cellWidthMeters, width, "S07 cell width m");
    require(layout.maximumReferences == 27 * fields.extents.size(), "S07 index capacity changed");
}

void checkLoads(const simulation::hydrostatic::HydrostaticBalance& balance, std::size_t count, double target) {
    require(balance.pressureForcesNewtons.size() == count && balance.gravityForcesNewtons.size() == count,
            "S07 lost pressure or gravity resultants");
    double maximum = 0;
    for (std::size_t point = 0; point < count; ++point) {
        const auto gravity = balance.gravityForcesNewtons[point];
        const auto combined = addVectors(gravity, balance.pressureForcesNewtons[point]);
        const auto kilograms = balance.mechanics.field->massesKilograms.at(point);
        compare(computeVectorLength(combined), 0, std::format("S07 point {} residual N", point), kilograms * target);
        const double relative = computeVectorLength(combined) / computeVectorLength(gravity);
        require(std::isfinite(relative), std::format("S07 nonfinite force residual at point {}", point));
        maximum = std::max(maximum, relative);
    }
    compare(maximum, balance.diagnostics.maximumRelativeForceResidual, "S07 relative volume force residual");
}
} // namespace

void checkProjection(const initialPlanet::Initialization& initial,
                     const simulation::hydrostatic::HydrostaticGeometry& reference, unsigned refinements,
                     const simulation::hydrostatic::RadialInput& input) {
    const auto target = checkRelaxation(initial, input);
    const auto entropy = input.layers.front().specificEntropyJoulesPerKilogramKelvin.value();
    const auto& planet = initial.planet;
    const auto& fields = *planet.sample->matter->fields;
    const auto count = planet.radial.shells.size();
    const auto solved = simulation::initialEquilibrium::solve(initial.parameters, count, refinements, 0);
    if (!solved) {
        throw std::runtime_error(solved.error());
    }
    const auto rebuilt = world::assembleMaterialFields(solved->geometry.points, fields.revision);
    require(rebuilt && initial.occupied.size() == count && solved->occupied.size() == count &&
                initial.relaxationIterations == solved->relaxationIterations &&
                !world::hasMaterialFieldGradients(fields) && reference.layerByPoint == planet.layerByPoint &&
                solved->geometry.layerByPoint == planet.layerByPoint &&
                solved->pressurePascalsByPoint.size() == fields.extents.size() &&
                planet.radial.diagnostics.iterations == solved->radial.diagnostics.iterations,
            "S07 projection lost uniform point fields, layer membership, pressures or iteration count");
    compareMatter(fields, **rebuilt);
    checkLoads(planet.balance, fields.extents.size(), target);
    checkLayout(planet.sample->matter->layout, fields);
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
        const auto& occupied = initial.occupied.at(index);
        const auto location = std::format("S07 occupied shell {} ", index);
        compare(occupied.volumeCubicMeters, solved->occupied.at(index).volumeCubicMeters, location + "replay m^3");
        compare(occupied.internalEnergyJoules, solved->occupied.at(index).internalEnergyJoules, location + "replay J");
        compare(sums[index].volume.convert_to<double>(), occupied.volumeCubicMeters, location + "m^3",
                projectionTolerance * occupied.volumeCubicMeters);
        compare(sums[index].energy.convert_to<double>(), occupied.internalEnergyJoules, location + "J",
                projectionTolerance * sums[index].magnitude.convert_to<double>());
    }
    const double radius = std::cbrt(after.volume.convert_to<double>() * 3 / (4 * std::numbers::pi));
    compare(planet.balance.diagnostics.equivalentRadiusMeters, radius, "S07 occupied equivalent radius m",
            projectionTolerance * radius);
    const auto surface = world::measureSurfaceReference(planet.sample->matter);
    require(surface && surface->fields == planet.sample->matter->fields, "S07 missing surface reference");
    const double tolerance = 16 * std::numeric_limits<double>::epsilon() * radius;
    compare(surface->radiusMeters, radius, "S07 surface reference radius m", tolerance);
    require(fields.extents.front().cornersMeters.front() == world::Vector3Double{}, "S07 lost its central vertex");
    Coordinates center{}, offset{};
    for (std::size_t axis = 0; axis < 3; ++axis) {
        center[axis] = (after.moment[axis] / initial.parameters.massKilograms).convert_to<double>();
        offset[axis] =
            ((after.moment[axis] - before.moment[axis]) / initial.parameters.massKilograms).convert_to<double>();
        compare(surface->centerOfMassMeters.*world::coordinateAxes[axis], center[axis],
                std::format("S07 center of mass axis {} m", axis), tolerance);
    }
    std::printf(
        "S07 occupied | %zu vertices, %zu relaxation iterations, radius %.12g m, center (%.12g, %.12g, %.12g) m, "
        "shift (%.12g, %.12g, %.12g) m, max recovery difference %.12g Pa\n",
        after.vertices.size(), solved->relaxationIterations, radius, center[0], center[1], center[2], offset[0],
        offset[1], offset[2], greatest);
}
} // namespace derivean::engine::test
