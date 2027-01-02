#pragma once

#include "column-stratigraphy/schema/HorizonDominantLithology.hpp"

#include <algorithm>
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

    void initializeSingleSample(float angleRadians, double weight) noexcept {
        cosineWeightedSum = 0.0;
        sineWeightedSum = 0.0;
        referenceWeight = weight;
        firstAngleRadians = angleRadians;
        hasSample = true;
        isMixed = false;
    }

    void resetEmpty() noexcept {
        cosineWeightedSum = 0.0;
        sineWeightedSum = 0.0;
        referenceWeight = 0.0;
        firstAngleRadians = 0.0F;
        hasSample = false;
        isMixed = false;
    }

    void accumulate(double angleMultiplier, float angleRadians, double weight) noexcept {
        if (!hasSample) {
            hasSample = true;
            firstAngleRadians = angleRadians;
            referenceWeight = weight;
        } else if (!isMixed && angleRadians == firstAngleRadians) {
            referenceWeight += weight;
        } else {
            const float multiplierFloat = static_cast<float>(angleMultiplier);
            if (!isMixed) {
                isMixed = true;
                if (firstAngleRadians == 0.0F) {
                    cosineWeightedSum = referenceWeight;
                    sineWeightedSum = 0.0;
                } else {
                    const float scaledFirst = multiplierFloat * firstAngleRadians;
                    cosineWeightedSum = referenceWeight * static_cast<double>(std::cos(scaledFirst));
                    sineWeightedSum = referenceWeight * static_cast<double>(std::sin(scaledFirst));
                }
            }
            if (angleRadians == 0.0F) {
                cosineWeightedSum += weight;
            } else {
                const float scaledCurrent = multiplierFloat * angleRadians;
                cosineWeightedSum += weight * static_cast<double>(std::cos(scaledCurrent));
                sineWeightedSum += weight * static_cast<double>(std::sin(scaledCurrent));
            }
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
        const float multiplierFloat = static_cast<float>(angleMultiplier);
        if (!isMixed) {
            isMixed = true;
            if (firstAngleRadians == 0.0F) {
                cosineWeightedSum = referenceWeight;
                sineWeightedSum = 0.0;
            } else {
                const float scaledFirst = multiplierFloat * firstAngleRadians;
                cosineWeightedSum = referenceWeight * static_cast<double>(std::cos(scaledFirst));
                sineWeightedSum = referenceWeight * static_cast<double>(std::sin(scaledFirst));
            }
        }
        if (upper.isMixed) {
            cosineWeightedSum += upper.cosineWeightedSum;
            sineWeightedSum += upper.sineWeightedSum;
        } else if (upper.firstAngleRadians == 0.0F) {
            cosineWeightedSum += upper.referenceWeight;
        } else {
            const float scaledUpper = multiplierFloat * upper.firstAngleRadians;
            cosineWeightedSum += upper.referenceWeight * static_cast<double>(std::cos(scaledUpper));
            sineWeightedSum += upper.referenceWeight * static_cast<double>(std::sin(scaledUpper));
        }
    }

    [[nodiscard]] float finalizeAngleRadians(double inverseAngleMultiplier) const noexcept {
        if (!hasSample) {
            return 0.0F;
        }
        if (!isMixed) {
            return firstAngleRadians;
        }
        const double maximumComponent = std::max(std::abs(sineWeightedSum), std::abs(cosineWeightedSum));
        if (maximumComponent >= 1.0e-30 && maximumComponent <= 1.0e30) {
            return static_cast<float>(inverseAngleMultiplier) *
                   std::atan2(static_cast<float>(sineWeightedSum), static_cast<float>(cosineWeightedSum));
        }
        return static_cast<float>(inverseAngleMultiplier * std::atan2(sineWeightedSum, cosineWeightedSum));
    }
};

} // namespace derivean::simulation::columnStratigraphy::detail
