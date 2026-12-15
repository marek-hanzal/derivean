#include "FirstResponse.hpp"
#include "motion-reference/Site.hpp"

namespace derivean::engine::test::planetReference {
// Weight velocity by sqrt(m / M) so Euclidean norms give mass-weighted RMS speeds.
// The graph already checks that the material identities survive these roots.
FirstResponse firstResponse(const planetRun::Snapshot& initial, const planetRun::Snapshot& after) {
    const auto& fields = *after.sample->matter->fields;
    FirstResponse result;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const double mass = motionReference::massKilograms(fields, point);
        const double weight = std::sqrt(mass / parameters.massKilograms);
        const auto& acceleration = initial.motion->acceleration.at(point);
        const auto total =
            addVectors(acceleration.pressureMetersPerSecondSquared, acceleration.gravityMetersPerSecondSquared);
        result.initial.push_back(scaleVector(total, after.motion->elapsedSeconds * weight));
        result.measured.push_back(scaleVector(fields.momentumKilogramMetersPerSecond.at(point), weight / mass));
    }
    return result;
}

void compareStrength(unsigned seed, const FirstResponse& control, const FirstResponse& full,
                     const FirstResponse& half) {
    double fullSquared = 0;
    double halfSquared = 0;
    double fullError = 0;
    double halfError = 0;
    double alignment = 0;
    double expectedAlignment = 0;
    for (std::size_t point = 0; point < control.initial.size(); ++point) {
        const auto change = [&](const FirstResponse& run, auto member) {
            return subtractVectors((run.*member).at(point), (control.*member).at(point));
        };
        const auto strong = change(full, &FirstResponse::measured);
        const auto weak = change(half, &FirstResponse::measured);
        const auto predictedStrong = change(full, &FirstResponse::initial);
        const auto predictedWeak = change(half, &FirstResponse::initial);
        const auto squared = [](Vector3Double value) {
            return computeDotProduct(value, value);
        };
        fullSquared += squared(strong);
        halfSquared += squared(weak);
        fullError += squared(subtractVectors(strong, predictedStrong));
        halfError += squared(subtractVectors(weak, predictedWeak));
        alignment += computeDotProduct(strong, weak);
        expectedAlignment += computeDotProduct(predictedStrong, predictedWeak);
    }
    const double strong = std::sqrt(fullSquared);
    const double weak = std::sqrt(halfSquared);
    const double error = std::sqrt(fullError) + std::sqrt(halfError);
    std::println("first-strength seed={} seconds=10 full-m/s={:.13g} half-m/s={:.13g} differential-error-m/s={:.13g} "
                 "cosine={:.13g}",
                 seed, strong, weak, error, alignment / (strong * weak));
    // The test concerns the initial response only. Check separation from the
    // effect of evolving loads before interpreting the amplitude ordering.
    require(weak > error && strong - weak > error && expectedAlignment > 0 && alignment > 0,
            "first 10 s response lost the direction or strength ordering of the initial load");
}
} // namespace derivean::engine::test::planetReference
