#include "gravity-near/NearPair.hpp"

namespace derivean::simulation::test::gravityNear {
namespace {
constexpr MaterialVolume simplex{{Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};

void checkContact(int& failures) {
    RepeatedGeometry geometry;
    MaterialVolume opposite{{Vector3Double{}, {-1, 0, 0}, {0, -1, 0}, {0, 0, -1}}};
    const auto contact = evaluate(geometry, simplex, opposite);
    auto separated = opposite;
    separated.cornersMeters.front().coordinateX = -0x1p-60;
    const auto original = source(opposite, 7);
    const auto moved = source(separated, 7);
    requireSimulationCondition(failures,
                               original.centeredVolume.cornersMeters == moved.centeredVolume.cornersMeters &&
                                   original.centroidMeters == moved.centroidMeters &&
                                   original.radiusMeters == moved.radiusMeters,
                               "A 2^-60 m gap at the origin disappears in rounded centred coordinates");
    const auto direct = bodyInteraction(source(simplex, 3), moved, simplex, separated);
    const auto result = repeatedInteraction(geometry, source(simplex, 3), moved, simplex, separated);
    requireSimulationCondition(failures,
                               geometry.reusedInteractions == 0 && direct && result && identical(*direct, *result) &&
                                   !identical(contact, *result),
                               "A lost world contact follows direct volume integration even with a warm radial entry");
    requireSimulationCondition(
        failures, identical(contact, evaluate(geometry, simplex, opposite)) && geometry.reusedInteractions == 1,
        "The exact contact still has its original radial integral");

    MaterialVolume edge{{Vector3Double{}, {1, 0, 0}, {0, -1, 0}, {0, 0, -1}}};
    const auto baseline = evaluate(geometry, simplex, edge);
    std::swap(edge.cornersMeters[0], edge.cornersMeters[1]);
    const auto transposed = evaluate(geometry, simplex, edge);
    const auto replay = evaluate(geometry, simplex, edge);
    requireSimulationCondition(failures, geometry.reusedInteractions == 2 && identical(transposed, replay),
                               "Exchanging slots on a shared edge evaluates the transposed apex pair separately");
    const auto first = source(simplex, 3);
    const auto second = source(edge, 7);
    const auto reference = bodyInteraction(first, second, simplex, edge);
    requireSimulationCondition(failures, reference.has_value(), "Transposed apex pair admits a direct control");
    if (reference) {
        requireSimulationNear(failures, "Transposed edge relative change against direct",
                              interactionDifference(replay, *reference, first, second, *reference), 0, 1e-13, "1");
        requireSimulationNear(failures, "Transposed edge relative change against original ordering",
                              interactionDifference(replay, baseline, first, second, baseline), 0, 1e-4, "1");
    }
}

void checkDisplacement(int& failures) {
    RepeatedGeometry geometry;
    const MaterialVolume first{{Vector3Double{-0.125, 0, 0}, {0.375, 0, 0}, {-0.125, 1, 0}, {-0.125, 0, 1}}};
    const auto second = translated(first, {1.25, 0, 0});
    const auto moved = translated(first, {0x1p-54, 0, 0});
    const auto initial = evaluate(geometry, first, second);
    const auto original = source(first, 3);
    const auto changed = source(moved, 3);
    const auto other = source(second, 7);
    requireSimulationCondition(failures,
                               original.centroidMeters != changed.centroidMeters &&
                                   original.centeredVolume.cornersMeters == changed.centeredVolume.cornersMeters &&
                                   subtractVectors(other.centroidMeters, original.centroidMeters) ==
                                       subtractVectors(other.centroidMeters, changed.centroidMeters),
                               "A 2^-54 m shift preserves the rounded 1.25 m displacement and both shapes");
    const auto direct = bodyInteraction(changed, other, moved, second);
    const auto result = evaluate(geometry, moved, second);
    requireSimulationCondition(failures, direct && identical(result, *direct) && geometry.reusedInteractions == 0,
                               "An inexact centroid difference cannot reuse a rounded match");
    auto deformed = second;
    deformed.cornersMeters[1].coordinateX += 0x1p-9;
    const auto modified = evaluate(geometry, first, deformed);
    requireSimulationCondition(failures, !identical(initial, modified) && geometry.reusedInteractions == 0,
                               "Local corner motion of 2^-9 m changes the interaction");
    requireSimulationCondition(failures,
                               identical(modified, evaluate(geometry, first, deformed)) &&
                                   identical(initial, evaluate(geometry, first, second)) &&
                                   geometry.reusedInteractions == 2,
                               "Both exact shapes remain independently reusable");
}

void checkCollisions(int& failures) {
    // These translated unit simplexes all fall in bucket zero. The ninth entry displaces the eighth.
    RepeatedGeometry geometry;
    GravityInteraction displaced{};
    for (int numerator : {176, 379, 529, 812, 1166, 1233, 1300, 1799, 1866}) {
        const auto second = translated(simplex, {1, 0, numerator / 4096.0});
        const auto result = evaluate(geometry, simplex, second);
        RepeatedGeometry cold;
        const auto expected = evaluate(cold, simplex, second);
        requireSimulationCondition(failures, geometry.reusedInteractions == 0 && identical(result, expected),
                                   "A bucket collision cannot substitute another displacement");
        if (numerator == 1799) {
            displaced = result;
        }
    }
    const auto eighth = translated(simplex, {1, 0, 1799.0 / 4096});
    const auto recomputed = evaluate(geometry, simplex, eighth);
    requireSimulationCondition(failures,
                               geometry.peakBytes == 8 * sizeof(gravity::RepeatedPair) &&
                                   geometry.reusedInteractions == 0 && identical(recomputed, displaced),
                               "Eviction and recomputation are bit-stable within one bucket");
    requireSimulationCondition(
        failures, identical(displaced, evaluate(geometry, simplex, eighth)) && geometry.reusedInteractions == 1,
        "A single subsequent repetition is reused");
}

void checkBypass(int& failures) {
    RepeatedGeometry geometry;
    const auto body = source(simplex, 3);
    const auto direct = bodyInteraction(body, body, simplex, simplex);
    const auto self = repeatedInteraction(geometry, body, body, simplex, simplex);
    requireSimulationCondition(failures, direct && self && identical(*direct, *self), "Self energy stays direct");
    for (const int exponent : {-66, 66}) {
        auto largeOrSmall = simplex;
        for (auto& vertex : largeOrSmall.cornersMeters) {
            vertex = scaleVector(vertex, std::ldexp(1.0, exponent));
        }
        const auto other = translated(largeOrSmall, largeOrSmall.cornersMeters[1]);
        const auto result = evaluate(geometry, largeOrSmall, other);
        const auto expected = bodyInteraction(source(largeOrSmall, 3), source(other, 7), largeOrSmall, other);
        requireSimulationCondition(failures, expected && identical(*expected, result), "Extreme radii stay direct");
    }
    auto narrow = simplex;
    narrow.cornersMeters[3].coordinateZ = 0x1p-8;
    const auto adjoining = translated(narrow, narrow.cornersMeters[1]);
    const auto thin = evaluate(geometry, narrow, adjoining);
    const auto thinControl = bodyInteraction(source(narrow, 3), source(adjoining, 7), narrow, adjoining);
    requireSimulationCondition(failures, thinControl && identical(*thinControl, thin),
                               "A narrow tetrahedron with a shared vertex retains the direct rule");
    const auto far = translated(simplex, {0x1p42, 0, 0});
    const auto distant = evaluate(geometry, simplex, far);
    const auto control = bodyInteraction(body, source(far, 7), simplex, far);
    requireSimulationCondition(failures,
                               control && identical(*control, distant) && geometry.peakBytes == 0 &&
                                   geometry.reusedInteractions == 0,
                               "No table allocation for self, extreme, thin and distant pairs");
}
} // namespace

void checkNearIdentity(int& failures) {
    checkContact(failures);
    checkDisplacement(failures);
    checkCollisions(failures);
    checkBypass(failures);
}
} // namespace derivean::simulation::test::gravityNear
