#pragma once

#include "regional-crust-cascade/fn/EvaluateFieldConduitAffinity.hpp"
#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"
#include "vector/fn/GeographicTangents.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

struct FieldFluidQuadratureResult {
    double partitionIntegralSquareMeters = 0.0;
    double weightedIntegralSquareMeters = 0.0;
    bool hasSpatialContrast = false;
};

[[nodiscard]] inline double evaluateCompactPartitionBump(const core::Vector3Double& pointDirection,
                                                         const core::Vector3Double& centerDirection,
                                                         double planetRadiusMeters,
                                                         double inverseBlendRadiusSquared) noexcept {
    const core::Vector3Double chordMeters =
        core::scaleVector(core::subtractVectors(pointDirection, centerDirection), planetRadiusMeters);
    const double distanceSquared = core::computeDotProduct(chordMeters, chordMeters);
    const double normalizedSquared = distanceSquared * inverseBlendRadiusSquared;
    if (!(normalizedSquared < 1.0)) {
        return 0.0;
    }
    const double envelope = 1.0 - normalizedSquared;
    return envelope * envelope * envelope;
}

[[nodiscard]] inline double evaluateFluidPermeabilityWeight(double geologyAffinity, double plasticDamage,
                                                            double baselineFloor, double focusExponent) noexcept {
    const double score = std::clamp(0.70 * geologyAffinity + 0.30 * plasticDamage, 0.0, 1.0);
    return baselineFloor + (score > 0.0 ? std::pow(score, focusExponent) : 0.0);
}

// World-fixed deterministic tangent-plane quadrature of one Voronoi cell's smooth partition-of-unity support and
// field-driven permeability weight (100% cube-face and tile independent -> exact zero tile seams).
[[nodiscard]] inline FieldFluidQuadratureResult integrateVoronoiFluidPermeabilitySupport(
    const core::Vector3Double& cellDirection, std::span<const VoronoiBrittleFieldSample> allSamples,
    double planetRadiusMeters, double cellSpacingMeters, double blendRadiusMeters, double inverseBlendRadiusSquared,
    double minimumDotProduct, double conduitFeatureWidthMeters, double baselineFloor, double focusExponent,
    std::vector<VoronoiBrittleFieldSample>& localSamplesScratch) {
    constexpr int quadratureGridResolution = 16;
    const double quadratureStepMeters = (2.0 * blendRadiusMeters) / static_cast<double>(quadratureGridResolution);
    const double quadratureCellArea = quadratureStepMeters * quadratureStepMeters;
    const double neighborFilterRadiusMeters = 2.05 * blendRadiusMeters;
    const double neighborFilterRatio = std::min(neighborFilterRadiusMeters / planetRadiusMeters, 2.0);
    const double minimumNeighborDotProduct = 1.0 - 0.5 * neighborFilterRatio * neighborFilterRatio;

    core::Vector3Double eastUnit{};
    core::Vector3Double northUnit{};
    core::computeGeographicEastNorthTangents(cellDirection, eastUnit, northUnit);

    localSamplesScratch.clear();
    for (const auto& sample : allSamples) {
        if (core::computeDotProduct(sample.unitDirection, cellDirection) >= minimumNeighborDotProduct) {
            localSamplesScratch.push_back(sample);
        }
    }
    if (localSamplesScratch.empty()) {
        return {};
    }

    double partitionIntegral = 0.0;
    double weightedIntegral = 0.0;
    double minimumWeight = 1.0e30;
    double maximumWeight = 0.0;

    for (int rowIndex = 0; rowIndex < quadratureGridResolution; ++rowIndex) {
        const double offsetNorth = -blendRadiusMeters + (static_cast<double>(rowIndex) + 0.5) * quadratureStepMeters;
        for (int columnIndex = 0; columnIndex < quadratureGridResolution; ++columnIndex) {
            const double offsetEast =
                -blendRadiusMeters + (static_cast<double>(columnIndex) + 0.5) * quadratureStepMeters;
            if (offsetEast * offsetEast + offsetNorth * offsetNorth >= blendRadiusMeters * blendRadiusMeters) {
                continue;
            }
            const double tangentRatioX = offsetEast / planetRadiusMeters;
            const double tangentRatioY = offsetNorth / planetRadiusMeters;
            const double radialFactorSquared = 1.0 + tangentRatioX * tangentRatioX + tangentRatioY * tangentRatioY;
            const double inverseRadialFactor = 1.0 / std::sqrt(radialFactorSquared);
            const core::Vector3Double rawPoint =
                core::addVectors(cellDirection, core::addVectors(core::scaleVector(eastUnit, tangentRatioX),
                                                                 core::scaleVector(northUnit, tangentRatioY)));
            const core::Vector3Double pointDirection = core::scaleVector(rawPoint, inverseRadialFactor);

            const double rawBump = evaluateCompactPartitionBump(pointDirection, cellDirection, planetRadiusMeters,
                                                                inverseBlendRadiusSquared);
            if (!(rawBump > 0.0)) {
                continue;
            }
            core::Vector3Double localEast{};
            core::Vector3Double localNorth{};
            core::computeGeographicEastNorthTangents(pointDirection, localEast, localNorth);
            const auto evaluation =
                evaluateSmoothVoronoiBrittleFields(localSamplesScratch, pointDirection, localEast, localNorth,
                                                   planetRadiusMeters, inverseBlendRadiusSquared, minimumDotProduct);
            if (!evaluation.valid || !(evaluation.totalPartitionWeight > 1.0e-12)) {
                continue;
            }

            const double partitionWeight = rawBump / evaluation.totalPartitionWeight;
            const double geologyAffinity = evaluateContinuousFieldConduitAffinity(
                evaluation, cellSpacingMeters, planetRadiusMeters, conduitFeatureWidthMeters);
            const double permeabilityWeight = evaluateFluidPermeabilityWeight(geologyAffinity, evaluation.plasticDamage,
                                                                              baselineFloor, focusExponent);
            const double sphericalAreaElement =
                quadratureCellArea * (inverseRadialFactor * inverseRadialFactor * inverseRadialFactor);
            partitionIntegral += partitionWeight * sphericalAreaElement;
            weightedIntegral += partitionWeight * permeabilityWeight * sphericalAreaElement;
            minimumWeight = std::min(minimumWeight, permeabilityWeight);
            maximumWeight = std::max(maximumWeight, permeabilityWeight);
        }
    }

    return FieldFluidQuadratureResult{
        .partitionIntegralSquareMeters = partitionIntegral,
        .weightedIntegralSquareMeters = weightedIntegral,
        .hasSpatialContrast = (maximumWeight - minimumWeight) > 1.0e-6 * std::max(maximumWeight, 1.0e-6),
    };
}

} // namespace derivean::engine::regionalCrustCascade
