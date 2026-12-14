#include "Evolution.hpp"
#include "gravity/fn/Gravity.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <print>

namespace derivean::engine::test::planetReference {
Evolution measureEvolution(const planetRun::Snapshot& end, const Projection& initial,
                           std::span<const Vector3Double> initialField, const Inventory& inventory,
                           std::span<const OccupiedShell> shells, const spherical::Profile& sphere,
                           double energyAllowanceJoules) {
    const auto& matter = end.sample->matter;
    const auto current = measureInventory(matter, end.material, end.mechanics);
    const double energyChange = (current.internalJoules - inventory.internalJoules) +
                                (current.potentialJoules - inventory.potentialJoules) +
                                (current.kineticJoules - inventory.kineticJoules);
    const double scale = std::abs(inventory.internalJoules) + std::abs(inventory.potentialJoules);
    const double reductionRounding = 64 * std::numeric_limits<double>::epsilon() * scale;
    compare(energyChange, 0, "five-interval energy difference J", energyAllowanceJoules + reductionRounding);
    require(current.kineticJoules > 0, "no resolved motion on the deformed planet");
    Evolution result{{}, {}, current.volumeCubicMeters - inventory.volumeCubicMeters, current.kineticJoules};
    std::println("evolution volume-change-m^3={:.12g} energy-change-J={:.12g} allowance-J={:.12g}",
                 result.volumeChangeCubicMeters, energyChange, energyAllowanceJoules + reductionRounding);
    // Compare the same physical probes even when material changes owners or leaves a probe.
    const auto positions = probePositions(shells, sphere);
    require(positions.size() == initialField.size(), "fixed field probes changed");
    for (std::size_t index = 0; index < positions.size(); ++index) {
        const auto sample = checked(simulation::gravity::gravityAt(end.mechanics.field, positions[index]));
        const auto change = subtractVectors(sample.accelerationMetersPerSecondSquared, initialField[index]);
        result.fieldChange.push_back(change);
        std::println("probe={} actual-field-change-m/s^2=({:.12g},{:.12g},{:.12g})", index, change.coordinateX,
                     change.coordinateY, change.coordinateZ);
    }
    const auto radii = measureRadii(matter, shells);
    require(radii.size() == initial.surfaceRadiiMeters.size(), "surface ray set changed");
    for (std::size_t ray = 0; ray < radii.size(); ++ray) {
        const double start = initial.surfaceRadiiMeters[ray];
        const double displacement = radii[ray] - start;
        result.radiusChangeMeters.push_back(displacement);
        std::println("ray={} initial-shape-m={:.12g} initial-profile-m={:.12g} actual-shift-m={:.12g} "
                     "final-radius-m={:.12g}",
                     ray, start - shells.back().outerRadiusMeters,
                     shells.back().outerRadiusMeters - sphere.back().radiusMeters, displacement, radii[ray]);
    }
    return result;
}

void compareEvolution(std::string_view pair, const Evolution& first, const Evolution& second, bool identical) {
    require(first.fieldChange.size() == second.fieldChange.size() &&
                first.radiusChangeMeters.size() == second.radiusChangeMeters.size(),
            "evolution probes differ");
    double maximumFieldChange = 0;
    for (std::size_t index = 0; index < first.fieldChange.size(); ++index) {
        const auto difference = subtractVectors(first.fieldChange[index], second.fieldChange[index]);
        maximumFieldChange = std::max(maximumFieldChange, computeVectorLength(difference));
    }
    double maximumShift = 0;
    for (std::size_t ray = 0; ray < first.radiusChangeMeters.size(); ++ray) {
        maximumShift = std::max(maximumShift, std::abs(first.radiusChangeMeters[ray] - second.radiusChangeMeters[ray]));
    }
    std::println("evolution-pair={} max-delta-field-m/s^2={:.12g} max-delta-radius-m={:.12g} dV-m^3={:.12g} "
                 "dK-J={:.12g}",
                 pair, maximumFieldChange, maximumShift, first.volumeChangeCubicMeters - second.volumeChangeCubicMeters,
                 first.kineticJoules - second.kineticJoules);
    if (identical) {
        compare(maximumFieldChange, 0, "zero-amplitude field difference m/s²");
        compare(maximumShift, 0, "zero-amplitude ray difference m");
        compare(first.volumeChangeCubicMeters, second.volumeChangeCubicMeters, "zero-amplitude volume difference m³");
        compare(first.kineticJoules, second.kineticJoules, "zero-amplitude kinetic energy J");
    }
}
} // namespace derivean::engine::test::planetReference
