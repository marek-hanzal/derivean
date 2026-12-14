#include "Distribution.hpp"
#include "Compression.hpp"
#include "VolumeRule.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include <numbers>

namespace derivean::engine::test::motionReference {
namespace {
struct Distribution {
    double kilograms{};
    double joules{};
    double pressurePascals{};
};

// Integrate the independent spherical profile over this actual tetrahedron, leaving vacuum empty.
// Difference cumulative inventories between adjacent fine radii before spatial integration.
template <unsigned order> Distribution integrate(const world::MaterialVolume& volume, const Profile& reference) {
    const double occupied = materialVolumeCubicMeters(volume);
    Distribution result;
    integrateVolume<order>([&](const auto& fractions, double weight) {
        Vector3Double position{};
        for (std::size_t corner = 0; corner < 4; ++corner) {
            position = addVectors(position, scaleVector(volume.cornersMeters[corner], fractions[corner]));
        }
        const double radius = computeVectorLength(position);
        const auto outer = std::ranges::upper_bound(reference, radius, {}, &Profile::value_type::radiusMeters);
        if (outer == reference.end()) {
            return;
        }
        const auto& inner = *std::prev(outer);
        const double lower = inner.radiusMeters;
        const double upper = outer->radiusMeters;
        const double width = upper - lower;
        const double shellVolume = 4 * std::numbers::pi / 3 * width * (upper * upper + upper * lower + lower * lower);
        const double fraction = occupied * weight / shellVolume;
        result.kilograms += fraction * (outer->massKilograms - inner.massKilograms);
        result.joules += fraction * (outer->internalEnergyJoules - inner.internalEnergyJoules);
        result.pressurePascals +=
            weight * std::lerp(inner.pressurePascals, outer->pressurePascals, (radius - lower) / width);
    });
    return result;
}
} // namespace

std::vector<double> checkDistribution(const world::MatterView& initial, const Profile& reference,
                                      const Observation& observation,
                                      std::span<const simulation::thermodynamics::ThermodynamicState> states) {
    const auto& fields = *initial->fields;
    const auto reading = world::readPosition(initial, innerPositionMeters);
    require(reading && reading->material.has_value(), "central probe outside initial volume");
    std::vector<double> pressures;
    Vector3Double projected{}, previous{};
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto& extent = fields.extents[point];
        const auto medium = integrate<7>(extent, reference);
        const auto fine = integrate<15>(extent, reference);
        pressures.push_back(fine.pressurePascals);
        const auto area = observation.pressureAreasSquareMeters[point];
        previous = addVectors(previous, scaleVector(area, medium.pressurePascals / observation.kilograms));
        projected = addVectors(projected, scaleVector(area, fine.pressurePascals / observation.kilograms));
        if (point == observation.point || point == reading->material->point) {
            const double mass = massKilograms(fields, point);
            const double energy = fields.internalEnergyJoules[point];
            std::println("distribution owner={} S07-kg={:.12g} sphere-kg={:.12g} drift-kg={:.9g} S07-J={:.12g} "
                         "sphere-J={:.12g} drift-J={:.9g} S07-Pa={:.12g} sphere-Pa={:.12g} drift-Pa={:.9g}",
                         point, mass, fine.kilograms, fine.kilograms - medium.kilograms, energy, fine.joules,
                         fine.joules - medium.joules, states[point].pressurePascals, fine.pressurePascals,
                         fine.pressurePascals - medium.pressurePascals);
        }
    }
    const auto initialPressure = scaleVector(pressureForceNewtons(observation, states), 1 / observation.kilograms);
    reportVector("S07-minus-sphere-pressure-m/s^2", subtractVectors(initialPressure, projected));
    reportVector("sphere-pressure-quadrature-drift-m/s^2", subtractVectors(projected, previous));
    return pressures;
}
} // namespace derivean::engine::test::motionReference
