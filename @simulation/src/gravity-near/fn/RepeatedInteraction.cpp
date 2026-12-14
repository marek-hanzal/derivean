#include "gravity-near/fn/RepeatedInteraction.hpp"
#include "gravity-interaction/fn/BodyInteraction.hpp"
#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "world-time/fn/ExactSum.hpp"
#include <bit>
#include <cstdint>
#include <new>

namespace derivean::simulation::gravity {
namespace {
using world::MaterialVolume;
using world::Vector3Double;

bool exactDifference(Vector3Double point, Vector3Double center, Vector3Double offset) {
    for (auto component : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        const auto [difference, residual] = world::exactSum(point.*component, -(center.*component));
        if (difference != offset.*component || residual != 0) {
            return false;
        }
    }
    return true;
}

// The original corner equality tests in bodyInteraction must survive the change of origin.
// TwoSum catches even a corner displacement lost in the rounded centred shape.
bool exactShape(const GravityBody& body, const MaterialVolume& extent) {
    for (std::size_t index = 0; index < extent.cornersMeters.size(); ++index) {
        if (!exactDifference(extent.cornersMeters[index], body.centroidMeters,
                             body.centeredVolume.cornersMeters[index])) {
            return false;
        }
    }
    return true;
}

// Keep extreme scales and slender geometry on the original path. These bounds restrict
// sharing only. See docs/gravity-near.md for the exponent budget.
bool ordinaryScale(const GravityBody& body) {
    return body.massKilograms >= 0x1p-128 && body.massKilograms <= 0x1p128 && body.radiusMeters >= 0x1p-64 &&
           body.radiusMeters <= 0x1p64;
}

bool compactShape(const GravityBody& body) {
    const double radius = body.radiusMeters;
    return materialVolumeCubicMeters(body.centeredVolume) * 6 >= radius * radius * radius / 8;
}

// Only the lookup cost depends on the hash. Equality includes every ordered corner and both radii.
std::size_t bucketIndex(const RepeatedGeometry& geometry, const GravityBody& first, const GravityBody& second,
                        Vector3Double separation) {
    std::uint64_t value = 0;
    const auto include = [&](Vector3Double point) {
        for (double coordinate : {point.coordinateX, point.coordinateY, point.coordinateZ}) {
            value = value * 31 + std::bit_cast<std::uint64_t>(coordinate == 0 ? 0.0 : coordinate);
        }
    };
    include(separation);
    for (const auto* body : {&first, &second}) {
        for (auto corner : body->centeredVolume.cornersMeters) {
            include(corner);
        }
    }
    return value % geometry.buckets.size();
}

bool matches(const RepeatedPair& pair, const GravityBody& first, const GravityBody& second, Vector3Double separation) {
    return pair.separationMeters == separation && pair.firstRadiusMeters == first.radiusMeters &&
           pair.secondRadiusMeters == second.radiusMeters &&
           pair.firstShape.cornersMeters == first.centeredVolume.cornersMeters &&
           pair.secondShape.cornersMeters == second.centeredVolume.cornersMeters;
}

bool scalable(const GravityInteraction& interaction) {
    const auto safe = [](double value) {
        return std::abs(value) >= 0x1p-512 && std::abs(value) <= 0x1p512;
    };
    for (auto vector :
         {interaction.forceOnFirstNewtons, interaction.firstTorqueNewtonMeters, interaction.secondTorqueNewtonMeters}) {
        for (double component : {vector.coordinateX, vector.coordinateY, vector.coordinateZ}) {
            if (component != 0 && !safe(component)) {
                return false;
            }
        }
    }
    return interaction.energyJoules < 0 && safe(interaction.energyJoules) &&
           interaction.forceOnFirstNewtons != Vector3Double{};
}

GravityInteraction withMasses(const GravityInteraction& unitInteraction, const GravityBody& first,
                              const GravityBody& second) {
    // The admitted masses guarantee a normal product between 2^-256 and 2^256.
    GravityInteraction result{};
    accumulateInteraction(result, unitInteraction, first.massKilograms * second.massKilograms);
    return result;
}
} // namespace

std::expected<GravityInteraction, std::string> repeatedInteraction(RepeatedGeometry& geometry, const GravityBody& first,
                                                                   const GravityBody& second,
                                                                   const MaterialVolume& firstExtent,
                                                                   const MaterialVolume& secondExtent) {
    const auto direct = [&] {
        return bodyInteraction(first, second, firstExtent, secondExtent);
    };
    const auto separation = subtractVectors(second.centroidMeters, first.centroidMeters);
    if (&first == &second || computeVectorLength(separation) > first.radiusMeters + second.radiusMeters ||
        !ordinaryScale(first) || !ordinaryScale(second) || first.radiusMeters > 2 * second.radiusMeters ||
        second.radiusMeters > 2 * first.radiusMeters ||
        !exactDifference(second.centroidMeters, first.centroidMeters, separation) || !exactShape(first, firstExtent) ||
        !exactShape(second, secondExtent)) {
        return direct();
    }

    constexpr std::size_t bucketCapacity = 8;
    auto& bucket = geometry.buckets[bucketIndex(geometry, first, second, separation)];
    std::size_t slot = 0;
    if (bucket) {
        while (slot < bucketCapacity && bucket[slot].firstRadiusMeters != 0) {
            if (matches(bucket[slot], first, second, separation)) {
                ++geometry.reusedInteractions;
                return withMasses(bucket[slot].unitInteraction, first, second);
            }
            ++slot;
        }
    }

    if (!compactShape(first) || !compactShape(second)) {
        return direct();
    }
    // A fixed normalization on both misses and hits keeps refinement independent of insertion order.
    auto firstUnit = first;
    auto secondUnit = second;
    firstUnit.massKilograms = 1;
    secondUnit.massKilograms = 1;
    const auto unitInteraction = bodyInteraction(firstUnit, secondUnit, firstExtent, secondExtent);
    if (!unitInteraction || !scalable(*unitInteraction)) {
        return direct();
    }
    if (!bucket) {
        bucket.reset(new (std::nothrow) RepeatedPair[bucketCapacity]);
        if (bucket) {
            geometry.peakBytes += bucketCapacity * sizeof(RepeatedPair);
        }
    }
    if (bucket) {
        // Keep the first entries and allow a new repeated pair even in a full bucket.
        bucket[std::min(slot, bucketCapacity - 1)] = {first.centeredVolume, second.centeredVolume, separation,
                                                      first.radiusMeters,   second.radiusMeters,   *unitInteraction};
    }
    return withMasses(*unitInteraction, first, second);
}
} // namespace derivean::simulation::gravity
