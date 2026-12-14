#include "gravity-interaction/TranslatedPair.hpp"
#include "gravity-near/NearPair.hpp"
#include <format>

namespace derivean::simulation::test {
namespace gravityNear {
namespace {
using gravityInteraction::firstKilograms;
using gravityInteraction::secondKilograms;
using gravityInteraction::skew;

void checkMechanics(int& failures, Vector3Double shift) {
    const auto second = translated(skew, shift);
    const auto description = std::format("Near 20 and 50 tonnes, offset ({}, {}, {}) m", shift.coordinateX,
                                         shift.coordinateY, shift.coordinateZ);
    RepeatedGeometry geometry;
    const auto initial = evaluate(geometry, skew, second, firstKilograms, secondKilograms);
    const auto replay = evaluate(geometry, skew, second, firstKilograms, secondKilograms);
    requireSimulationCondition(failures, geometry.reusedInteractions == 1 && identical(initial, replay),
                               (description + ", cold and warm agree bitwise").c_str());
    const Vector3Double translation{0x1p35, -0x1p39, 0x1p42};
    const auto moved = evaluate(geometry, translated(skew, translation), translated(second, translation),
                                firstKilograms, secondKilograms);
    requireSimulationCondition(failures, geometry.reusedInteractions == 2 && identical(initial, moved),
                               (description + ", common shift up to 2^42 m").c_str());

    // The difference-density reference samples neither the production kernel nor its adaptive rules.
    const auto coarse = gravityInteraction::translatedPair(shift, 16);
    const auto reference = gravityInteraction::translatedPair(shift, 32);
    const double forceScale = computeVectorLength(reference.forceNewtons);
    const double energyScale = -reference.mutualEnergyJoules;
    const auto compare = [&](const char* name, Vector3Double actual, Vector3Double expected, double allowance,
                             const char* unit) {
        requireSimulationNear(failures, (description + " " + name).c_str(),
                              computeVectorLength(subtractVectors(actual, expected)), 0, allowance * forceScale, unit);
    };
    requireSimulationNear(failures, (description + " reference energy refinement").c_str(), coarse.mutualEnergyJoules,
                          reference.mutualEnergyJoules, 1e-5 * energyScale, "J");
    compare("reference force refinement", coarse.forceNewtons, reference.forceNewtons, 1e-5, "N");
    compare("reference first torque refinement", coarse.firstTorqueNewtonMeters, reference.firstTorqueNewtonMeters,
            1e-5, "N m");
    compare("reference second torque refinement", coarse.secondTorqueNewtonMeters, reference.secondTorqueNewtonMeters,
            1e-5, "N m");
    requireSimulationNear(failures, (description + " energy").c_str(), moved.energyJoules, reference.mutualEnergyJoules,
                          1e-4 * energyScale, "J");
    compare("force", moved.forceOnFirstNewtons, reference.forceNewtons, 1e-4, "N");
    compare("first torque", moved.firstTorqueNewtonMeters, reference.firstTorqueNewtonMeters, 1e-4, "N m");
    compare("second torque", moved.secondTorqueNewtonMeters, reference.secondTorqueNewtonMeters, 1e-4, "N m");

    const auto reverse = evaluate(geometry, second, skew, secondKilograms, firstKilograms);
    requireSimulationCondition(failures, geometry.reusedInteractions == 2, "Reversed order has its own integral");
    const auto reverseReplay = evaluate(geometry, second, skew, secondKilograms, firstKilograms);
    requireSimulationCondition(failures, geometry.reusedInteractions == 3 && identical(reverse, reverseReplay),
                               "Reversed order replays bitwise");
    requireSimulationNear(failures, (description + " exchanged energy").c_str(), reverse.energyJoules,
                          moved.energyJoules, 1e-13 * energyScale, "J");
    compare("opposite force", addVectors(moved.forceOnFirstNewtons, reverse.forceOnFirstNewtons), {}, 1e-13, "N");
    compare("first torque after exchange", moved.firstTorqueNewtonMeters, reverse.secondTorqueNewtonMeters, 1e-13,
            "N m");
    compare("second torque after exchange", moved.secondTorqueNewtonMeters, reverse.firstTorqueNewtonMeters, 1e-13,
            "N m");
    const auto orbital = computeCrossProduct(moved.forceOnFirstNewtons, shift);
    compare("total moment",
            addVectors(orbital, addVectors(moved.firstTorqueNewtonMeters, moved.secondTorqueNewtonMeters)), {}, 1e-13,
            "N m");
}

void checkMasses(int& failures) {
    const auto other = translated(skew, {1, 0.875, 0.125});
    RepeatedGeometry geometry;
    const auto initial = evaluate(geometry, skew, other);
    for (const auto [leftKilograms, rightKilograms] : {std::pair{0x1p-128, 0x1p-128},
                                                       {0x1p-128, 0x1p128},
                                                       {0x1p128, 0x1p128},
                                                       {0.00385, 7.6243e19},
                                                       {1.654e21, 5.895e18}}) {
        const auto description =
            std::format("Near masses {} and {} kg, offset (1, 0.875, 0.125) m", leftKilograms, rightKilograms);
        const auto first = source(skew, leftKilograms);
        const auto second = source(other, rightKilograms);
        const auto direct = bodyInteraction(first, second, skew, other);
        const auto before = geometry.reusedInteractions;
        const auto reused = evaluate(geometry, skew, other, leftKilograms, rightKilograms);
        RepeatedGeometry independent;
        const auto fresh = evaluate(independent, skew, other, leftKilograms, rightKilograms);
        requireSimulationCondition(failures,
                                   direct && identical(fresh, reused) && geometry.reusedInteractions == before + 1,
                                   (description + ", same bits after another mass").c_str());
        if (direct) {
            requireSimulationNear(failures, (description + ", largest normalized error").c_str(),
                                  interactionDifference(reused, *direct, first, second, *direct), 0, 1e-13, "1");
        }
    }
    requireSimulationCondition(failures, identical(initial, evaluate(geometry, skew, other)),
                               "The original masses still reproduce all ten components");
    for (const auto [firstExponent, secondExponent] :
         {std::pair{-300, -300}, {-129, 129}, {300, 300}, {-600, -600}, {600, 600}, {-1010, 1010}, {1010, -1010}}) {
        const auto first = source(skew, std::ldexp(1.0, firstExponent));
        const auto second = source(other, std::ldexp(1.0, secondExponent));
        const auto before = geometry.reusedInteractions;
        const auto direct = bodyInteraction(first, second, skew, other);
        const auto result = repeatedInteraction(geometry, first, second, skew, other);
        const auto description =
            std::format("Near 2^{} and 2^{} kg retain direct result or error", firstExponent, secondExponent);
        requireSimulationCondition(
            failures,
            geometry.reusedInteractions == before &&
                (direct ? result && identical(*direct, *result) : !result && direct.error() == result.error()),
            description.c_str());
        if (std::abs(firstExponent) >= 600) {
            requireSimulationCondition(failures, !result, (description + ", unrepresentable scale").c_str());
        }
    }
}
} // namespace
} // namespace gravityNear

int runGravityNearTests() {
    int failures = 0;
    gravityNear::checkMechanics(failures, {1, 0.875, 0.125});
    gravityNear::checkMechanics(failures, gravityInteraction::skew.cornersMeters[1]);
    gravityNear::checkMasses(failures);
    gravityNear::checkNearIdentity(failures);
    return failures;
}
} // namespace derivean::simulation::test
