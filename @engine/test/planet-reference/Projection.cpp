#include "Projection.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <print>

namespace derivean::engine::test::planetReference {
namespace {
template <class Value>
double maximumDifference(std::span<const Value> first, std::span<const Value> second, const auto& distance) {
    require(first.size() == second.size(), "compared measurements use different geometries");
    double maximum{};
    for (std::size_t index = 0; index < first.size(); ++index) {
        maximum = std::max(maximum, distance(first[index], second[index]));
    }
    return maximum;
}
} // namespace

std::vector<double> measureRadii(const world::MatterView& matter, std::span<const OccupiedShell> shells) {
    std::vector<double> result;
    const auto& surface = shells.back();
    const std::array directions{Vector3Double{-2496000, 1872000, 2340000}, Vector3Double{4400000, -1800000, 1200000},
                                surface.closestSurfaceMeters, surface.farthestSurfaceMeters};
    for (const auto direction : directions) {
        const auto ray = checked(world::readSurfaceRay(matter, {}, direction));
        require(ray.fields == matter->fields && !ray.crossings.empty() && !ray.crossings.back().entering,
                "surface probe from planet origin did not find an exterior exit");
        result.push_back(ray.crossings.back().distanceMeters);
    }
    return result;
}

Projection compareProjection(const world::MatterView& reference, const GravityMechanics& referenceGravity,
                             std::span<const OccupiedShell> shells, const world::MatterView& matter,
                             std::span<const ThermodynamicState> material,
                             const simulation::motion::MotionReport& motion) {
    const auto& fields = *matter->fields;
    const auto count = fields.extents.size();
    require(count == reference->fields->extents.size() && count == motion.acceleration.size() &&
                count == material.size() && motion.substeps == 0,
            "initial comparison needs instantaneous acceleration on the original support");
    Projection result;
    double maximumAcceleration{};
    double maximumNewtons{};
    std::size_t worst{};
    world::CompensatedSum squaredMassWeightedAcceleration{};
    for (std::size_t point = 0; point < count; ++point) {
        require(fields.extents[point].cornersMeters == reference->fields->extents[point].cornersMeters,
                "S08 changed the original volume");
        const auto components = world::pointComponents(fields, point);
        const double mass = componentMassKilograms(components);
        compare(mass, referenceGravity.field->massesKilograms[point], "initial volume mass kg", mass * 1.e-12);
        double iron = 0;
        for (const auto& component : components) {
            if (component.component == simulation::thermodynamics::ironComponent) {
                iron += component.kilograms;
            }
        }
        result.pressurePascals.push_back(material[point].pressurePascals);
        result.temperatureKelvin.push_back(material[point].temperatureKelvin);
        result.ironMassFraction.push_back(iron / mass);
        const auto& load = motion.acceleration[point];
        const auto gravity = scaleVector(load.gravityMetersPerSecondSquared, mass);
        result.gravityNewtons.push_back(gravity);
        const auto residual = addVectors(scaleVector(load.pressureMetersPerSecondSquared, mass), gravity);
        result.residualNewtons.push_back(residual);
        const double newtons = computeVectorLength(residual);
        const double acceleration = newtons / referenceGravity.field->massesKilograms[point];
        accumulate(squaredMassWeightedAcceleration, newtons * acceleration);
        maximumAcceleration = std::max(maximumAcceleration, acceleration);
        if (newtons > maximumNewtons) {
            maximumNewtons = newtons;
            worst = point;
        }
    }

    const auto worstPosition = referenceGravity.volumes[worst].centroidMeters;
    const auto residual = result.residualNewtons[worst];
    std::println("force owner={} position-m=({:.12g},{:.12g},{:.12g}) residual-N=({:.12g},{:.12g},{:.12g}) "
                 "max-N={:.12g} max-m/s^2={:.12g} mass-weighted-rms-m/s^2={:.12g}",
                 worst, worstPosition.coordinateX, worstPosition.coordinateY, worstPosition.coordinateZ,
                 residual.coordinateX, residual.coordinateY, residual.coordinateZ, maximumNewtons, maximumAcceleration,
                 std::sqrt(combined(squaredMassWeightedAcceleration) / parameters.massKilograms));
    result.surfaceRadiiMeters = measureRadii(matter, shells);
    std::println("surface radii-m=[{:.12g},{:.12g},{:.12g},{:.12g}]", result.surfaceRadiiMeters[0],
                 result.surfaceRadiiMeters[1], result.surfaceRadiiMeters[2], result.surfaceRadiiMeters[3]);
    return result;
}

void describeDifferences(std::string_view pair, const Projection& first, const Projection& second,
                         std::span<const Vector3Double> firstField, std::span<const Vector3Double> secondField) {
    const auto spatial = [](Vector3Double left, Vector3Double right) {
        return computeVectorLength(subtractVectors(left, right));
    };
    const auto scalar = [](double left, double right) {
        return std::abs(left - right);
    };
    std::println("difference {} max-Fe-fraction={:.12g} max-temperature-K={:.12g} max-pressure-Pa={:.12g} "
                 "max-owner-gravity-N={:.12g} max-owner-resultant-N={:.12g} "
                 "max-field-m/s^2={:.12g} max-surface-m={:.12g}",
                 pair, maximumDifference<double>(first.ironMassFraction, second.ironMassFraction, scalar),
                 maximumDifference<double>(first.temperatureKelvin, second.temperatureKelvin, scalar),
                 maximumDifference<double>(first.pressurePascals, second.pressurePascals, scalar),
                 maximumDifference<Vector3Double>(first.gravityNewtons, second.gravityNewtons, spatial),
                 maximumDifference<Vector3Double>(first.residualNewtons, second.residualNewtons, spatial),
                 maximumDifference(firstField, secondField, spatial),
                 maximumDifference<double>(first.surfaceRadiiMeters, second.surfaceRadiiMeters, scalar));
}
} // namespace derivean::engine::test::planetReference
