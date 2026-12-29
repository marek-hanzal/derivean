#pragma once

#include "column-stratigraphy/schema/HorizonDominantLithology.hpp"

#include <cmath>

namespace derivean::simulation::columnStratigraphy::detail {

// Compact 5-scalar merge metadata evaluated directly on WorkingHorizonAccumulator without building 160-byte units or
// running circular-mean trigonometry during capacity compaction.
struct WorkingHorizonMergeKey {
    bool isCrystalline = true;
    HorizonDominantLithology dominantLithology = HorizonDominantLithology::Empty;
    float porosityFraction = 0.0F;
    float cementationFraction = 1.0F;
    float basalUnconformitySharpness = 0.0F;
};

// Exact circular vector mean state for axial fabric strike (angleMultiplier = 2.0) or directional transport azimuth
// (angleMultiplier = 1.0), avoiding all trigonometry when samples agree and deferring atan2 to one finalization.
struct CircularOrientationAccumulator {
    double cosineWeightedSum = 0.0;
    double sineWeightedSum = 0.0;
    double referenceWeight = 0.0;
    float firstAngleRadians = 0.0F;
    bool hasSample = false;
    bool isMixed = false;

    void accumulate(double angleMultiplier, float angleRadians, double weight) noexcept {
        if (!hasSample) {
            hasSample = true;
            firstAngleRadians = angleRadians;
            referenceWeight = weight;
        } else if (!isMixed && angleRadians == firstAngleRadians) {
            referenceWeight += weight;
        } else {
            if (!isMixed) {
                isMixed = true;
                const double scaledFirst = angleMultiplier * static_cast<double>(firstAngleRadians);
                cosineWeightedSum = referenceWeight * std::cos(scaledFirst);
                sineWeightedSum = referenceWeight * std::sin(scaledFirst);
            }
            const double scaledCurrent = angleMultiplier * static_cast<double>(angleRadians);
            cosineWeightedSum += weight * std::cos(scaledCurrent);
            sineWeightedSum += weight * std::sin(scaledCurrent);
        }
    }

    void mergeFrom(double angleMultiplier, const CircularOrientationAccumulator& upper) noexcept {
        if (!upper.hasSample) {
            return;
        }
        if (!hasSample) {
            *this = upper;
            return;
        }
        if (!isMixed && !upper.isMixed && firstAngleRadians == upper.firstAngleRadians) {
            referenceWeight += upper.referenceWeight;
            return;
        }
        if (!isMixed) {
            isMixed = true;
            const double scaledFirst = angleMultiplier * static_cast<double>(firstAngleRadians);
            cosineWeightedSum = referenceWeight * std::cos(scaledFirst);
            sineWeightedSum = referenceWeight * std::sin(scaledFirst);
        }
        if (upper.isMixed) {
            cosineWeightedSum += upper.cosineWeightedSum;
            sineWeightedSum += upper.sineWeightedSum;
        } else {
            const double scaledUpper = angleMultiplier * static_cast<double>(upper.firstAngleRadians);
            cosineWeightedSum += upper.referenceWeight * std::cos(scaledUpper);
            sineWeightedSum += upper.referenceWeight * std::sin(scaledUpper);
        }
    }

    [[nodiscard]] float finalizeAngleRadians(double inverseAngleMultiplier) const noexcept {
        if (!hasSample) {
            return 0.0F;
        }
        return isMixed ? static_cast<float>(inverseAngleMultiplier * std::atan2(sineWeightedSum, cosineWeightedSum))
                       : firstAngleRadians;
    }
};

} // namespace derivean::simulation::columnStratigraphy::detail
