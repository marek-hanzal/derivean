#include "gravity-reference/CheckMechanics.hpp"
#include "gravity-reference/CheckProbes.hpp"

namespace derivean::simulation::test::gravityReference {
namespace {
gravity::GravityMechanics measure(int& failures, const std::string& label, const world::MatterView& matter,
                                  const DirectGravity& reference, Placement placement) {
    const auto field = gravity::assembleGravityField(matter->fields);
    if (!field) {
        throw std::runtime_error(label + " assembly failed: " + field.error());
    }
    if (!*field || (*field)->fields != matter->fields) {
        throw std::runtime_error(label + " field lost the committed sources");
    }
    checkProbes(failures, label, reference, placement, *field);
    auto mechanics = gravity::gravityMechanics(*field);
    if (!mechanics) {
        throw std::runtime_error(label + " volume integration failed: " + mechanics.error());
    }
    if (mechanics->field != *field || mechanics->volumes.size() != reference.volumes.size()) {
        throw std::runtime_error(label + " mechanics must retain the field and all three volumes");
    }
    return std::move(*mechanics);
}

void checkGeometry(int& failures, const std::string& label, const world::MaterialFields& original,
                   const world::MaterialFields& placed, Placement placement) {
    const auto origin = place({}, placement);
    for (std::size_t point = 0; point < original.extents.size(); ++point) {
        const auto& expected = original.extents[originalPoint(point, placement)].cornersMeters;
        const auto& actual = placed.extents.at(point).cornersMeters;
        for (std::size_t corner = 0; corner < expected.size(); ++corner) {
            const auto back = originalDirection(subtractVectors(actual[corner], origin), placement);
            requireSimulationCondition(
                failures, back == expected[corner],
                std::format("{} body {} corner {} returns exactly in m", label, point, corner).c_str());
        }
    }
}

void checkRebuild(int& failures, const world::MatterView& matter, const DirectGravity& reference,
                  const gravity::GravityMechanics& before, MechanicalBalance initial) {
    const auto rebuilt = world::rebuildIndex(matter, {{{-720, -720, -720}, {720, 720, 720}}, 11, 4096});
    if (!rebuilt) {
        throw std::runtime_error("oblique reindex failed: " + rebuilt.error());
    }
    requireSimulationCondition(
        failures, (*rebuilt)->fields == matter->fields && (*rebuilt)->entries.size() != matter->entries.size(),
        "36 m to 11 m cells change index references and retain the same inventory");
    const auto after = measure(failures, "oblique rebuilt", *rebuilt, reference, Placement::oblique);
    const auto finalBalance = checkMechanics(failures, "oblique rebuilt", reference, Placement::oblique, after);
    // Reindexing never changes the gravity inputs. Demand identical components in the native frame.
    for (std::size_t point = 0; point < before.volumes.size(); ++point) {
        const auto& first = before.volumes[point];
        const auto& second = after.volumes[point];
        requireSimulationCondition(
            failures,
            first.forceNewtons == second.forceNewtons && first.centroidMeters == second.centroidMeters &&
                first.torqueAboutCentroidNewtonMeters == second.torqueAboutCentroidNewtonMeters,
            std::format("reindex body {} preserves applied force, position and couple", point).c_str());
    }
    requireSimulationCondition(failures,
                               initial.forceNewtons == finalBalance.forceNewtons &&
                                   initial.torqueNewtonMeters == finalBalance.torqueNewtonMeters,
                               "reindex preserves every component of net force and torque");
}
} // namespace
} // namespace derivean::simulation::test::gravityReference

namespace derivean::simulation::test {
int runGravityReferenceTests() {
    using namespace gravityReference;
    int failures = 0;
    const auto original = assemble(Placement::original);
    const auto reference = integrateAssembly(*original->fields, routineOrder);
    checkReference(failures, reference, *original->fields);
    const auto baseline = measure(failures, "original", original, reference, Placement::original);
    const auto initial = checkMechanics(failures, "original", reference, Placement::original, baseline);
    for (auto [placement, label] : {std::pair{Placement::oblique, "oblique"},
                                    {Placement::translated, "translated"},
                                    {Placement::reordered, "reordered"}}) {
        const auto matter = assemble(placement);
        checkGeometry(failures, label, *original->fields, *matter->fields, placement);
        const auto mechanics = measure(failures, label, matter, reference, placement);
        const auto balance = checkMechanics(failures, label, reference, placement, mechanics);
        checkVector(failures, std::string(label) + " change in net force",
                    originalDirection(balance.forceNewtons, placement), initial.forceNewtons, 6e-11, "N");
        checkVector(failures, std::string(label) + " change in net torque",
                    originalDirection(balance.torqueNewtonMeters, placement), initial.torqueNewtonMeters, 4e-9, "N m");
        requireSimulationNear(failures, (std::string(label) + " energy vs original").c_str(),
                              mechanics.potentialEnergyJoules, baseline.potentialEnergyJoules, 1e-8, "J");
        for (std::size_t point = 0; point < mechanics.volumes.size(); ++point) {
            const auto& expected = baseline.volumes[originalPoint(point, placement)];
            const auto& actual = mechanics.volumes[point];
            requireSimulationNear(failures, std::format("{} body {} self energy vs original", label, point).c_str(),
                                  actual.selfEnergyJoules, expected.selfEnergyJoules, 1e-8, "J");
            checkVector(failures, std::format("{} body {} force vs original", label, point),
                        originalDirection(actual.forceNewtons, placement), expected.forceNewtons, 1e-10, "N");
            checkVector(failures, std::format("{} body {} couple vs original", label, point),
                        originalDirection(actual.torqueAboutCentroidNewtonMeters, placement),
                        expected.torqueAboutCentroidNewtonMeters, 1e-9, "N m");
        }
        if (placement == Placement::oblique) {
            checkRebuild(failures, matter, reference, mechanics, balance);
        }
    }
    return failures;
}
} // namespace derivean::simulation::test
