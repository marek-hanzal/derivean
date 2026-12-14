#include "SimulationTestSupport.hpp"
#include "hydrostatic-analytical/ControlMaterial.hpp"
#include "hydrostatic-analytical/ControlSolution.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <algorithm>
#include <numbers>

namespace derivean::simulation::test {
namespace hydrostaticAnalytical {
namespace {
constexpr std::size_t shellCount = 16;
constexpr std::size_t faceCount = 20;
constexpr std::size_t pointCount = faceCount * (3 * shellCount - 2);

world::MatterView project(std::span<const hydrostatic::GeometryLayer> layers, double marginMeters) {
    auto geometry = hydrostatic::buildHydrostaticGeometry(layers, 0, marginMeters);
    if (!geometry) {
        throw std::runtime_error(geometry.error().reason);
    }
    auto view = world::makeMatterView(geometry->points, 1, geometry->layout);
    if (!view) {
        throw std::runtime_error(view.error());
    }
    if ((*view)->fields->extents.size() != pointCount) {
        throw std::runtime_error(
            std::format("Expected {} S01 points, got {}", pointCount, (*view)->fields->extents.size()));
    }
    return std::move(*view);
}

bool occupied(const world::MatterSnapshot& snapshot, world::Vector3Double position) {
    return std::ranges::any_of(world::candidates(snapshot, {position, position}), [&](auto point) {
        return world::containsPosition(snapshot.fields->extents.at(point), position);
    });
}

void checkControlVolumes(int& failures, Control control) {
    const auto solution = controlSolution(controlInput(control, shellCount));
    std::vector<hydrostatic::GeometryLayer> layers;
    layers.reserve(solution.shells.size());
    for (const auto& shell : solution.shells) {
        layers.push_back({shell.components, shell.volumeCubicMeters, shell.internalEnergyJoules});
    }
    const auto original = project(layers, 1);
    const auto expanded = project(layers, 1.e6);
    const std::string label = control == Control::polytrope ? "polytrope" : "uniform";
    const auto& fields = *original->fields;
    const auto& other = *expanded->fields;
    requireSimulationCondition(
        failures,
        expanded->layout.coverage.upperMeters.coordinateX > original->layout.coverage.upperMeters.coordinateX &&
            expanded->layout.cellWidthMeters == original->layout.cellWidthMeters &&
            fields.components == other.components && fields.componentOffsets == other.componentOffsets &&
            fields.internalEnergyJoules == other.internalEnergyJoules &&
            std::ranges::equal(fields.extents, other.extents, {}, &world::MaterialVolume::cornersMeters,
                               &world::MaterialVolume::cornersMeters),
        (label + " margin 1 to 1000000 m preserves cell width, occupied vertices, all masses and energies").c_str());

    double mass = 0;
    double volume = 0;
    double energy = 0;
    double maximumPressureError = 0;
    for (std::size_t point = 0; point < pointCount; ++point) {
        const auto parts = world::pointComponents(fields, point);
        if (parts.size() != 1) {
            throw std::runtime_error(std::format("Expected one component at point {}", point));
        }
        const double occupiedVolume = world::materialVolumeCubicMeters(fields.extents[point]);
        const double density = parts.front().kilograms / occupiedVolume;
        const auto inputs =
            std::format("{} S01 point {}, {} kg, {} m^3", label, point, parts.front().kilograms, occupiedVolume);
        if (control == Control::polytrope) {
            // Recover from S01 only. Identify the comparison shell independently from the documented point order.
            const double pressure = pressureCoefficientPascalMetersToSixthPerKilogramSquared * density * density;
            const auto shell = point < faceCount ? 0 : 1 + (point - faceCount) / (3 * faceCount);
            const double expected = solution.shells.at(shell).pressurePascals;
            requireSimulationNear(failures, inputs.c_str(), pressure, expected, 1.e-14 * expected, "Pa");
            maximumPressureError = std::max(maximumPressureError, std::abs(pressure / expected - 1));
        } else {
            requireSimulationNear(failures, inputs.c_str(), density, uniformDensityKilogramsPerCubicMeter,
                                  1.e-14 * uniformDensityKilogramsPerCubicMeter, "kg/m^3");
        }
        mass += parts.front().kilograms;
        volume += occupiedVolume;
        energy += fields.internalEnergyJoules[point];
    }
    requireSimulationNear(failures, label.c_str(), mass, 1.e22, 2.e10, "kg");
    requireSimulationNear(failures, label.c_str(), volume, solution.volumeCubicMeters,
                          2.e-12 * solution.volumeCubicMeters, "m^3");
    requireSimulationNear(failures, label.c_str(), energy, solution.internalEnergyJoules,
                          2.e-12 * std::max(1., solution.internalEnergyJoules), "J");
    const double equivalent = std::cbrt(3 * volume / (4 * std::numbers::pi));
    requireSimulationNear(failures, label.c_str(), equivalent, solution.radiusMeters, 1.e-12 * solution.radiusMeters,
                          "m");

    // The final tetrahedron of each outer prism has three exposed vertices. Probe through the open face interior.
    for (std::size_t face = 0; face < faceCount; ++face) {
        const auto& corners = fields.extents[pointCount - 3 * faceCount + face * 3 + 2].cornersMeters;
        const auto center =
            world::scaleVector(world::addVectors(world::addVectors(corners[1], corners[2]), corners[3]), 1. / 3);
        const auto inside = world::scaleVector(center, 1 - 1.e-8);
        const auto outside = world::scaleVector(center, 1 + 1.e-8);
        requireSimulationCondition(failures,
                                   occupied(*original, inside) && occupied(*expanded, inside) &&
                                       !occupied(*original, outside) && !occupied(*expanded, outside),
                                   std::format("{} face {} at {} m separates matter from vacuum for both margins",
                                               label, face, world::computeVectorLength(center))
                                       .c_str());
    }
    if (currentTest.verbose) {
        std::printf("%s | %zu points, radial %.10g m, equivalent %.10g m\n", label.c_str(), pointCount,
                    solution.radiusMeters, equivalent);
        if (control == Control::polytrope) {
            std::printf("Maximum relative S01 pressure error %.10g\n", maximumPressureError);
        }
    }
}
} // namespace
} // namespace hydrostaticAnalytical

int runHydrostaticVolumeTests() {
    using namespace hydrostaticAnalytical;
    int failures = 0;
    checkControlVolumes(failures, Control::incompressible);
    checkControlVolumes(failures, Control::polytrope);
    return failures;
}
} // namespace derivean::simulation::test
