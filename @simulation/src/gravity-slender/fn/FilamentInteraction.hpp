#pragma once
#include "gravity-slender/schema/Crossing.hpp"
#include "gravity-slender/schema/Filament.hpp"
#include "gravity-slender/schema/FilamentIntegral.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::simulation::gravity::slender {

// The four boundary segments of the separation parallelogram supply its potential and field.
// See docs/gravity-slender.md for the signed angular flux and the mixed endpoint difference.
inline FilamentIntegral filamentInteraction(const Crossing& frame, const Filament& first, const Filament& second) {
    using namespace world;
    const auto offset =
        addVectors(frame.separationMeters, subtractVectors(second.midpointMeters, first.midpointMeters));
    const double height = computeDotProduct(offset, frame.normal);
    const double absoluteHeight = std::abs(height);
    const double firstCenter = computeDotProduct(offset, frame.firstOutward) / frame.sine;
    const double secondCenter = computeDotProduct(offset, frame.secondOutward) / frame.sine;
    const double firstLow = firstCenter - first.halfLengthMeters;
    const double firstHigh = firstCenter + first.halfLengthMeters;
    const double secondLow = secondCenter - second.halfLengthMeters;
    const double secondHigh = secondCenter + second.halfLengthMeters;
    const auto radius = [&](double alongFirst, double alongSecond) {
        const double along = alongFirst + frame.cosine * alongSecond;
        const double across = frame.sine * alongSecond;
        return std::sqrt(along * along + across * across + height * height);
    };
    const double lowerLeft = radius(firstLow, secondLow);
    const double lowerRight = radius(firstHigh, secondLow);
    const double upperLeft = radius(firstLow, secondHigh);
    const double upperRight = radius(firstHigh, secondHigh);

    double angle = 0;
    double boundaryMeters = 0;
    const auto edge = [&](double fixed, double start, double end, double startRadius, double endRadius, double sign) {
        const double distance = sign * frame.sine * fixed;
        const double transverse = std::sqrt(distance * distance + height * height);
        const double lower = start + frame.cosine * fixed;
        const double upper = end + frame.cosine * fixed;
        const double line = std::asinh(upper / transverse) - std::asinh(lower / transverse);
        boundaryMeters += distance * line;
        const double firstTangent = lower / (startRadius + transverse);
        const double secondTangent = upper / (endRadius + transverse);
        angle +=
            2 * std::atan2(distance * (secondTangent - firstTangent),
                           transverse + absoluteHeight + (transverse - absoluteHeight) * firstTangent * secondTangent);
        return line;
    };
    const double left = edge(firstLow, secondLow, secondHigh, lowerLeft, upperLeft, -1);
    const double right = edge(firstHigh, secondLow, secondHigh, lowerRight, upperRight, 1);
    const double bottom = edge(secondLow, firstLow, firstHigh, lowerLeft, lowerRight, -1);
    const double top = edge(secondHigh, firstLow, firstHigh, upperLeft, upperRight, 1);
    const double solidAngle = height < 0 ? -angle : angle;
    const auto force =
        addVectors(scaleVector(frame.normal, solidAngle), addVectors(scaleVector(frame.firstOutward, left - right),
                                                                     scaleVector(frame.secondOutward, bottom - top)));

    // The projected crossing points are origins on the infinite lines. The two finite
    // intervals supply additional first moments, even if the projected points lie outside.
    const auto firstArm = addVectors(first.midpointMeters, scaleVector(frame.first.direction, firstCenter));
    const auto secondArm = subtractVectors(second.midpointMeters, scaleVector(frame.second.direction, secondCenter));
    const double normalMoment =
        (upperRight - upperLeft) - (lowerRight - lowerLeft) - frame.cosine * height * solidAngle / frame.sine;
    const auto moment = [&](Vector3Double arm, Vector3Double along, Vector3Double across) {
        return addVectors(computeCrossProduct(arm, force),
                          addVectors(scaleVector(frame.normal, normalMoment),
                                     scaleVector(across, height * computeDotProduct(along, force) / frame.sine)));
    };
    return {height * solidAngle - boundaryMeters, force, moment(firstArm, frame.firstOutward, frame.secondOutward),
            scaleVector(moment(secondArm, frame.secondOutward, frame.firstOutward), -1)};
}
} // namespace derivean::simulation::gravity::slender
