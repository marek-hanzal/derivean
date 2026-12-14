#include "Evolution.hpp"
#include "gravity/fn/Gravity.hpp"
#include "motion-reference/Conservation.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cstdio>
#include <print>

namespace derivean::engine::test::planetReference {
// A retry in S03 may report the last exhausted subdivision. Probe the same accepted input directly
// with no adaptation to distinguish that diagnosis from a material domain failure.
void diagnoseRejectedBoundary(const planetRun::Snapshot& snapshot, std::uint64_t stepSeconds, std::uint64_t step) {
    const auto& matter = snapshot.sample->matter;
    const auto duration = static_cast<double>(stepSeconds);
    const auto outcome = simulation::motion::advanceMotion(matter, matter->fields->revision + 1, duration);
    if (!outcome) {
        const auto& error = outcome.error();
        std::println("direct-rejection elapsed-s={:.14g} owner={} reason={}",
                     duration * static_cast<double>(step - 1) + error.elapsedSeconds,
                     error.point ? std::to_string(*error.point) : "body", error.reason);
    } else {
        std::println("direct-accepted duration-s={} substeps={}", duration, outcome->report.substeps);
    }
    std::fflush(stdout);
}

Evolution measureEvolution(const planetRun::Snapshot& end, const Projection& initial,
                           std::span<const Vector3Double> initialField, const Inventory& inventory,
                           std::span<const OccupiedShell> shells, const spherical::Profile& sphere,
                           const world::MatterView& opening, double seconds, double longestSeconds) {
    const auto& matter = end.sample->matter;
    const auto current = measureInventory(matter, end.material, end.mechanics);
    const double energyChange = (current.internalJoules - inventory.internalJoules) +
                                (current.potentialJoules - inventory.potentialJoules) +
                                (current.kineticJoules - inventory.kineticJoules);
    Evolution result{{}, {}, current.volumeCubicMeters - inventory.volumeCubicMeters, current.kineticJoules};
    std::println("evolution volume-change-m^3={:.12g} rounded-energy-change-J={:.12g}", result.volumeChangeCubicMeters,
                 energyChange);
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
    if (longestSeconds > 0) {
        const auto fine = simulation::motion::advanceMotion(opening, matter->fields->revision, seconds,
                                                            simulation::motion::recoverMotionMaterial, {},
                                                            {.maximumSubstepSeconds = 0.5 * longestSeconds});
        if (!fine) {
            throw std::runtime_error(
                std::format("refinement at {} s failed. {}", fine.error().elapsedSeconds, fine.error().reason));
        }
        compare(fine->report.elapsedSeconds, seconds, "refined elapsed time s");
        require(fine->report.longestSubstepSeconds < longestSeconds, "refinement did not shorten the maximum step");
        motionReference::conservation::check(*opening->fields, inventory.potentialJoules, *fine->matter->fields,
                                             fine->mechanics.potentialEnergyJoules, seconds, &fine->report);
        const auto shorterRadii = measureRadii(fine->matter, shells);
        for (std::size_t ray = 0; ray < radii.size(); ++ray) {
            result.radiusError = std::max(result.radiusError, std::abs(radii[ray] - shorterRadii.at(ray)));
        }
        for (std::size_t index = 0; index < positions.size(); ++index) {
            const auto field = checked(simulation::gravity::gravityAt(fine->mechanics.field, positions[index]));
            const auto difference = subtractVectors(field.accelerationMetersPerSecondSquared, initialField[index]);
            const auto delta = computeVectorLength(subtractVectors(result.fieldChange[index], difference));
            result.fieldError = std::max(result.fieldError, delta);
        }
        const auto kinetic = motionReference::conservation::totals(*fine->matter->fields).kinetic;
        result.kineticError = std::abs(current.kineticJoules - world::combined(kinetic));
        std::println("refined seconds={} max-step-s={} substeps={} field-error-m/s²={:.12g} ray-error-m={:.12g} "
                     "kinetic-error-J={:.12g}",
                     seconds, fine->report.longestSubstepSeconds, fine->report.substeps, result.fieldError,
                     result.radiusError, result.kineticError);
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
        return;
    }
    const auto aboveError = [&](std::string_view quantity, double difference, double uncertainty) {
        if (!(difference > uncertainty)) {
            throw std::runtime_error(std::format("{} {} was {:.13g}, expected above {:.13g} summed refinement error",
                                                 pair, quantity, difference, uncertainty));
        }
    };
    aboveError("field m/s²", maximumFieldChange, first.fieldError + second.fieldError);
    aboveError("ray m", maximumShift, first.radiusError + second.radiusError);
    aboveError("kinetic J", std::abs(first.kineticJoules - second.kineticJoules),
               first.kineticError + second.kineticError);
}
} // namespace derivean::engine::test::planetReference
