#include "Projection.hpp"
#include "hydrostatic-balance/fn/PressureForces.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <print>

namespace derivean::engine::test::planetReference {
namespace {
struct Contributions {
    world::CompensatedSum volume{};
    world::CompensatedSum pressureVolume{};
    std::array<world::CompensatedSum, 3> gravity{};
    world::CompensatedSum temperatureVolume{};
    world::CompensatedSum ironMass{};
    world::CompensatedSum totalMass{};

    void add(double occupied, const ThermodynamicState& state, std::span<const world::ComponentMass> components,
             Vector3Double force) {
        accumulate(volume, occupied);
        accumulate(pressureVolume, occupied * state.pressurePascals);
        accumulate(temperatureVolume, occupied * state.temperatureKelvin);
        for (const auto& component : components) {
            accumulate(totalMass, component.kilograms);
            if (component.component == simulation::thermodynamics::ironComponent) {
                accumulate(ironMass, component.kilograms);
            }
        }
        accumulate(gravity[0], force.coordinateX);
        accumulate(gravity[1], force.coordinateY);
        accumulate(gravity[2], force.coordinateZ);
    }

    Vector3Double gravityForce() const {
        return {combined(gravity[0]), combined(gravity[1]), combined(gravity[2])};
    }
};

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

Projection compareProjection(const world::MatterView& reference, const GravityMechanics& referenceGravity,
                             std::span<const OccupiedShell> shells, const world::MatterView& matter,
                             std::span<const ThermodynamicState> material, const GravityMechanics& mechanics) {
    std::vector<Contributions> coarse(reference->fields->extents.size());
    const auto& extents = matter->fields->extents;
    for (std::size_t point = 0; point < extents.size(); ++point) {
        const auto reading = checked(world::readPosition(reference, world::volumeCentroid(extents[point])));
        require(reading.material.has_value(), "candidate volume centroid left the original occupied geometry");
        auto& parent = coarse.at(reading.material->point);
        parent.add(materialVolumeCubicMeters(extents[point]), material[point],
                   world::pointComponents(*matter->fields, point), mechanics.volumes[point].forceNewtons);
    }

    Projection result;
    for (std::size_t point = 0; point < coarse.size(); ++point) {
        const auto& item = coarse[point];
        const double volume = combined(item.volume);
        const double referenceVolume = materialVolumeCubicMeters(reference->fields->extents[point]);
        compare(volume, referenceVolume, std::format("occupied parent {} volume m³", point), referenceVolume * 1.e-12);
        const double mass = combined(item.totalMass);
        const double referenceMass = referenceGravity.field->massesKilograms[point];
        compare(mass, referenceMass, std::format("occupied parent {} mass kg", point), referenceMass * 1.e-12);
        result.pressurePascals.push_back(combined(item.pressureVolume) / volume);
        result.temperatureKelvin.push_back(combined(item.temperatureVolume) / volume);
        result.ironMassFraction.push_back(combined(item.ironMass) / mass);
        result.gravityNewtons.push_back(item.gravityForce());
    }

    const auto pressure =
        simulation::hydrostatic::balance::pressureForces(*referenceGravity.field, shells, result.pressurePascals);
    if (!pressure) {
        throw std::runtime_error(std::format("S06 pressure diagnostic at point {}: {}",
                                             pressure.error().point.value_or(coarse.size()), pressure.error().reason));
    }

    double maximumAcceleration{};
    double maximumNewtons{};
    std::size_t worst{};
    world::CompensatedSum squaredMassWeightedAcceleration{};
    for (std::size_t point = 0; point < coarse.size(); ++point) {
        const auto residual = addVectors((*pressure)[point], result.gravityNewtons[point]);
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
    std::println("force parent={} position-m=({:.12g},{:.12g},{:.12g}) residual-N=({:.12g},{:.12g},{:.12g}) "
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
                 "max-parent-gravity-N={:.12g} max-parent-resultant-N={:.12g} "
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
