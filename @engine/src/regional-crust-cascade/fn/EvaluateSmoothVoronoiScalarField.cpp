#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::regionalCrustCascade {
namespace {

struct JetAccumulator {
    double weightedValue = 0.0;
    double weightedGradientA = 0.0;
    double weightedGradientB = 0.0;
    double weightedHessianAA = 0.0;
    double weightedHessianBB = 0.0;
    double weightedHessianAB = 0.0;

    void accumulateQuadratic(double weight, double weightGradientA, double weightGradientB, double weightHessianAA,
                             double weightHessianBB, double weightHessianAB, double centerValue, double baseGradientA,
                             double baseGradientB, double localHessianAA, double localHessianBB, double localHessianAB,
                             double offsetA, double offsetB) noexcept {
        const double localGradientA = baseGradientA + localHessianAA * offsetA + localHessianAB * offsetB;
        const double localGradientB = baseGradientB + localHessianAB * offsetA + localHessianBB * offsetB;
        const double localValue = centerValue + baseGradientA * offsetA + baseGradientB * offsetB +
                                  0.5 * (localHessianAA * offsetA * offsetA + 2.0 * localHessianAB * offsetA * offsetB +
                                         localHessianBB * offsetB * offsetB);
        weightedValue += weight * localValue;
        weightedGradientA += weightGradientA * localValue + weight * localGradientA;
        weightedGradientB += weightGradientB * localValue + weight * localGradientB;
        weightedHessianAA +=
            weightHessianAA * localValue + 2.0 * weightGradientA * localGradientA + weight * localHessianAA;
        weightedHessianBB +=
            weightHessianBB * localValue + 2.0 * weightGradientB * localGradientB + weight * localHessianBB;
        weightedHessianAB += weightHessianAB * localValue + weightGradientA * localGradientB +
                             weightGradientB * localGradientA + weight * localHessianAB;
    }

    [[nodiscard]] SmoothScalarJet2D finalize(double totalWeight, double weightGradientA, double weightGradientB,
                                             double weightHessianAA, double weightHessianBB,
                                             double weightHessianAB) const noexcept {
        const double inverseWeight = 1.0 / totalWeight;
        const double value = weightedValue * inverseWeight;
        const double gradientA = (weightedGradientA - value * weightGradientA) * inverseWeight;
        const double gradientB = (weightedGradientB - value * weightGradientB) * inverseWeight;
        const double hessianAA =
            (weightedHessianAA - value * weightHessianAA - 2.0 * gradientA * weightGradientA) * inverseWeight;
        const double hessianBB =
            (weightedHessianBB - value * weightHessianBB - 2.0 * gradientB * weightGradientB) * inverseWeight;
        const double hessianAB =
            (weightedHessianAB - value * weightHessianAB - gradientA * weightGradientB - gradientB * weightGradientA) *
            inverseWeight;
        return SmoothScalarJet2D{
            .value = value,
            .gradientAxisA = gradientA,
            .gradientAxisB = gradientB,
            .hessianAxisAA = hessianAA,
            .hessianAxisBB = hessianBB,
            .hessianAxisAB = hessianAB,
        };
    }
};

inline void projectHessianToBasis(const VoronoiTangentHessian2D& hessian, double basisAEast, double basisANorth,
                                  double basisBEast, double basisBNorth, double& hessianAAOut, double& hessianBBOut,
                                  double& hessianABOut) noexcept {
    hessianAAOut = basisAEast * basisAEast * hessian.eastEast + 2.0 * basisAEast * basisANorth * hessian.eastNorth +
                   basisANorth * basisANorth * hessian.northNorth;
    hessianBBOut = basisBEast * basisBEast * hessian.eastEast + 2.0 * basisBEast * basisBNorth * hessian.eastNorth +
                   basisBNorth * basisBNorth * hessian.northNorth;
    hessianABOut = basisAEast * basisBEast * hessian.eastEast +
                   (basisAEast * basisBNorth + basisANorth * basisBEast) * hessian.eastNorth +
                   basisANorth * basisBNorth * hessian.northNorth;
}

} // namespace

SmoothVoronoiBrittleFieldEvaluation evaluateSmoothVoronoiBrittleFields(
    std::span<const VoronoiBrittleFieldSample> samples, const core::Vector3Double& pointDirection,
    const core::Vector3Double& tangentBasisA, const core::Vector3Double& tangentBasisB, double planetRadiusMeters,
    double inverseBlendRadiusSquared, double minimumDotProduct) noexcept {
    double totalWeight = 0.0;
    double weightGradientA = 0.0;
    double weightGradientB = 0.0;
    double weightHessianAA = 0.0;
    double weightHessianBB = 0.0;
    double weightHessianAB = 0.0;

    JetAccumulator elevationAccumulator{};
    JetAccumulator crustalThicknessAccumulator{};
    JetAccumulator compressionAccumulator{};
    JetAccumulator riftAccumulator{};
    double thicknessGradientSumA = 0.0;
    double thicknessGradientSumB = 0.0;
    double compressionThrowSum = 0.0;
    double riftThrowSum = 0.0;
    double plasticDamageSum = 0.0;
    double escarpmentActivitySum = 0.0;
    double throwCapacitySum = 0.0;
    double flexuralSpacingSum = 0.0;
    double caprockCompetenceSum = 0.0;

    for (const auto& sample : samples) {
        if (core::computeDotProduct(pointDirection, sample.unitDirection) < minimumDotProduct) {
            continue;
        }
        const core::Vector3Double chordMeters =
            core::scaleVector(core::subtractVectors(pointDirection, sample.unitDirection), planetRadiusMeters);
        const double offsetA = core::computeDotProduct(chordMeters, tangentBasisA);
        const double offsetB = core::computeDotProduct(chordMeters, tangentBasisB);
        const double normalizedRadiusSquared = (offsetA * offsetA + offsetB * offsetB) * inverseBlendRadiusSquared;
        if (!(normalizedRadiusSquared < 1.0)) {
            continue;
        }

        const double envelope = 1.0 - normalizedRadiusSquared;
        const double envelopeSquared = envelope * envelope;
        const double weight = envelopeSquared * envelope;
        const double firstDerivativeFactor = -6.0 * inverseBlendRadiusSquared * envelopeSquared;
        const double secondDerivativeFactor = 24.0 * inverseBlendRadiusSquared * inverseBlendRadiusSquared * envelope;
        const double kernelGradientA = firstDerivativeFactor * offsetA;
        const double kernelGradientB = firstDerivativeFactor * offsetB;
        const double kernelHessianAA = firstDerivativeFactor + secondDerivativeFactor * offsetA * offsetA;
        const double kernelHessianBB = firstDerivativeFactor + secondDerivativeFactor * offsetB * offsetB;
        const double kernelHessianAB = secondDerivativeFactor * offsetA * offsetB;

        totalWeight += weight;
        weightGradientA += kernelGradientA;
        weightGradientB += kernelGradientB;
        weightHessianAA += kernelHessianAA;
        weightHessianBB += kernelHessianBB;
        weightHessianAB += kernelHessianAB;

        const double basisAEast = core::computeDotProduct(tangentBasisA, sample.eastUnit);
        const double basisANorth = core::computeDotProduct(tangentBasisA, sample.northUnit);
        const double basisBEast = core::computeDotProduct(tangentBasisB, sample.eastUnit);
        const double basisBNorth = core::computeDotProduct(tangentBasisB, sample.northUnit);

        double localHessianAA = 0.0;
        double localHessianBB = 0.0;
        double localHessianAB = 0.0;

        projectHessianToBasis(sample.elevationHessian, basisAEast, basisANorth, basisBEast, basisBNorth, localHessianAA,
                              localHessianBB, localHessianAB);
        elevationAccumulator.accumulateQuadratic(weight, kernelGradientA, kernelGradientB, kernelHessianAA,
                                                 kernelHessianBB, kernelHessianAB, sample.elevationMeters,
                                                 core::computeDotProduct(sample.elevationGradient, tangentBasisA),
                                                 core::computeDotProduct(sample.elevationGradient, tangentBasisB),
                                                 localHessianAA, localHessianBB, localHessianAB, offsetA, offsetB);

        projectHessianToBasis(sample.crustalThicknessHessian, basisAEast, basisANorth, basisBEast, basisBNorth,
                              localHessianAA, localHessianBB, localHessianAB);
        crustalThicknessAccumulator.accumulateQuadratic(
            weight, kernelGradientA, kernelGradientB, kernelHessianAA, kernelHessianBB, kernelHessianAB,
            sample.crustalThicknessMeters, core::computeDotProduct(sample.crustalThicknessGradient, tangentBasisA),
            core::computeDotProduct(sample.crustalThicknessGradient, tangentBasisB), localHessianAA, localHessianBB,
            localHessianAB, offsetA, offsetB);

        projectHessianToBasis(sample.compressionActivityHessian, basisAEast, basisANorth, basisBEast, basisBNorth,
                              localHessianAA, localHessianBB, localHessianAB);
        compressionAccumulator.accumulateQuadratic(
            weight, kernelGradientA, kernelGradientB, kernelHessianAA, kernelHessianBB, kernelHessianAB,
            sample.compressionActivity, core::computeDotProduct(sample.compressionActivityGradient, tangentBasisA),
            core::computeDotProduct(sample.compressionActivityGradient, tangentBasisB), localHessianAA, localHessianBB,
            localHessianAB, offsetA, offsetB);

        projectHessianToBasis(sample.riftActivityHessian, basisAEast, basisANorth, basisBEast, basisBNorth,
                              localHessianAA, localHessianBB, localHessianAB);
        riftAccumulator.accumulateQuadratic(weight, kernelGradientA, kernelGradientB, kernelHessianAA, kernelHessianBB,
                                            kernelHessianAB, sample.riftActivity,
                                            core::computeDotProduct(sample.riftActivityGradient, tangentBasisA),
                                            core::computeDotProduct(sample.riftActivityGradient, tangentBasisB),
                                            localHessianAA, localHessianBB, localHessianAB, offsetA, offsetB);

        thicknessGradientSumA += weight * core::computeDotProduct(sample.crustalThicknessGradient, tangentBasisA);
        thicknessGradientSumB += weight * core::computeDotProduct(sample.crustalThicknessGradient, tangentBasisB);
        compressionThrowSum += weight * sample.compressionThrowActivity;
        riftThrowSum += weight * sample.riftThrowActivity;
        plasticDamageSum += weight * sample.plasticDamage;
        escarpmentActivitySum += weight * sample.escarpmentActivity;
        throwCapacitySum += weight * sample.throwCapacityMeters;
        flexuralSpacingSum += weight * sample.flexuralSpacingMeters;
        caprockCompetenceSum += weight * sample.caprockCompetence;
    }

    SmoothVoronoiBrittleFieldEvaluation evaluation{};
    if (!(totalWeight > 1.0e-12)) {
        return evaluation;
    }

    const double inverseWeight = 1.0 / totalWeight;
    evaluation.elevation = elevationAccumulator.finalize(totalWeight, weightGradientA, weightGradientB, weightHessianAA,
                                                         weightHessianBB, weightHessianAB);
    evaluation.crustalThickness = crustalThicknessAccumulator.finalize(
        totalWeight, weightGradientA, weightGradientB, weightHessianAA, weightHessianBB, weightHessianAB);
    evaluation.compressionActivity = compressionAccumulator.finalize(totalWeight, weightGradientA, weightGradientB,
                                                                     weightHessianAA, weightHessianBB, weightHessianAB);
    evaluation.riftActivity = riftAccumulator.finalize(totalWeight, weightGradientA, weightGradientB, weightHessianAA,
                                                       weightHessianBB, weightHessianAB);
    evaluation.crustalThicknessGradientAxisA = thicknessGradientSumA * inverseWeight;
    evaluation.crustalThicknessGradientAxisB = thicknessGradientSumB * inverseWeight;
    evaluation.compressionThrowActivity = std::clamp(compressionThrowSum * inverseWeight, 0.0, 1.0);
    evaluation.riftThrowActivity = std::clamp(riftThrowSum * inverseWeight, 0.0, 1.0);
    evaluation.plasticDamage = std::clamp(plasticDamageSum * inverseWeight, 0.0, 1.0);
    evaluation.escarpmentActivity = std::clamp(escarpmentActivitySum * inverseWeight, 0.0, 1.0);
    evaluation.throwCapacityMeters = std::max(throwCapacitySum * inverseWeight, 0.0);
    evaluation.flexuralSpacingMeters = std::clamp(flexuralSpacingSum * inverseWeight, 3'200.0, 7'000.0);
    evaluation.caprockCompetence = std::clamp(caprockCompetenceSum * inverseWeight, 0.15, 1.0);
    evaluation.totalPartitionWeight = totalWeight;
    evaluation.valid = true;
    return evaluation;
}

} // namespace derivean::engine::regionalCrustCascade
