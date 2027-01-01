// Cohesive multiscale-field unit test suite (595 lines): validates pure-function determinism, pole/antimeridian
// smoothness, Gauss-theorem zero-mean mesoscale relief conservation, deep-water attenuation, and intra-cell diversity.
#include "multiscale-field/MultiscaleFieldTests.hpp"

#include "multiscale-field/RegionalWindAndImpactBasinTests.hpp"
#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "multiscale-field/fn/BuildPlanetaryTruthSample.hpp"
#include "multiscale-field/fn/EvaluateMesoField.hpp"
#include "multiscale-field/fn/EvaluateMultiscaleFieldContext.hpp"
#include "multiscale-field/fn/EvaluateRegionalField.hpp"
#include "multiscale-field/fn/EvaluateSiteField.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::engine::test {
namespace {

using namespace multiscaleField;
using namespace terrainArchetypes;

[[nodiscard]] core::Vector3Double offsetUnitDirectionOnSphere(const core::Vector3Double& originUnit,
                                                              const core::Vector3Double& eastTangent,
                                                              const core::Vector3Double& northTangent,
                                                              double eastMeters, double northMeters,
                                                              double planetRadiusMeters) noexcept {
    const core::Vector3Double shifted = core::addVectors(
        originUnit, core::addVectors(core::scaleVector(eastTangent, eastMeters / planetRadiusMeters),
                                     core::scaleVector(northTangent, northMeters / planetRadiusMeters)));
    return core::normalizeVector(shifted);
}

[[nodiscard]] bool verifyUnitWeightRange(double value) noexcept {
    return std::isfinite(value) && value >= 0.0 && value <= 1.0;
}

[[nodiscard]] bool verifyFiniteAndBoundedContext(const MultiscaleFieldContext& context,
                                                 const core::Vector3Double& unitNormal) noexcept {
    const double strikeLength = core::computeVectorLength(context.regional.strikeDirectionTangent);
    const double strikeOrthogonality =
        std::abs(core::computeDotProduct(context.regional.strikeDirectionTangent, unitNormal));
    const double windLength = core::computeVectorLength(context.regional.prevailingWindTangent);
    const double windOrthogonality =
        std::abs(core::computeDotProduct(context.regional.prevailingWindTangent, unitNormal));
    const double windEastNorthNormSquared =
        context.regional.prevailingWindEastComponent * context.regional.prevailingWindEastComponent +
        context.regional.prevailingWindNorthComponent * context.regional.prevailingWindNorthComponent;
    const double basinOffsetOrthogonality =
        std::abs(core::computeDotProduct(context.regional.preservedImpactBasinOffsetTangent, unitNormal));
    return std::abs(strikeLength - 1.0) < 1.0e-9 && strikeOrthogonality < 1.0e-9 &&
           std::abs(windLength - 1.0) < 1.0e-9 && windOrthogonality < 1.0e-9 &&
           std::abs(windEastNorthNormSquared - 1.0) < 1.0e-9 &&
           std::isfinite(context.regional.prevailingWindSpeedMetersPerSecond) &&
           context.regional.prevailingWindSpeedMetersPerSecond >= 0.0 &&
           verifyUnitWeightRange(context.regional.preservedImpactBasinWeight) &&
           std::isfinite(context.regional.preservedImpactBasinRadiusMeters) &&
           context.regional.preservedImpactBasinRadiusMeters >= 0.0 &&
           std::isfinite(context.regional.preservedImpactBasinRadialNormalized) &&
           context.regional.preservedImpactBasinRadialNormalized >= 0.0 &&
           core::finitePosition(context.regional.preservedImpactBasinOffsetTangent) &&
           basinOffsetOrthogonality <= 1.0e-9 * std::max(context.regional.preservedImpactBasinRadiusMeters, 1.0) &&
           verifyUnitWeightRange(context.regional.orogenicBeltEnvelope) &&
           verifyUnitWeightRange(context.regional.watershedConvergenceFactor) &&
           verifyUnitWeightRange(context.regional.macroStructuralIntensity) &&
           verifyUnitWeightRange(context.meso.ridgeSpineFactor) &&
           verifyUnitWeightRange(context.meso.midslopeGradientFactor) &&
           verifyUnitWeightRange(context.meso.valleyFloorWeight) &&
           verifyUnitWeightRange(context.meso.plateauEscarpmentWeight) &&
           verifyUnitWeightRange(context.meso.drainageChannelProximity) &&
           verifyUnitWeightRange(context.meso.enclosedBasinWeight) &&
           std::isfinite(context.meso.signedMesoReliefMeters) &&
           verifyUnitWeightRange(context.site.outcropExposureWeight) &&
           verifyUnitWeightRange(context.site.escarpmentRimWeight) &&
           verifyUnitWeightRange(context.site.footslopeApronWeight) &&
           verifyUnitWeightRange(context.site.channelBenchWeight) &&
           verifyUnitWeightRange(context.site.coastalPromontoryWeight);
}

[[nodiscard]] bool areDoublesBitwiseEqual(double firstValue, double secondValue) noexcept {
    return std::bit_cast<std::uint64_t>(firstValue) == std::bit_cast<std::uint64_t>(secondValue);
}

[[nodiscard]] bool areMultiscaleContextsBitwiseEqual(const MultiscaleFieldContext& firstContext,
                                                     const MultiscaleFieldContext& secondContext) noexcept {
    return areDoublesBitwiseEqual(firstContext.regional.strikeDirectionTangent.coordinateX,
                                  secondContext.regional.strikeDirectionTangent.coordinateX) &&
           areDoublesBitwiseEqual(firstContext.regional.strikeDirectionTangent.coordinateY,
                                  secondContext.regional.strikeDirectionTangent.coordinateY) &&
           areDoublesBitwiseEqual(firstContext.regional.strikeDirectionTangent.coordinateZ,
                                  secondContext.regional.strikeDirectionTangent.coordinateZ) &&
           areDoublesBitwiseEqual(firstContext.regional.orogenicBeltEnvelope,
                                  secondContext.regional.orogenicBeltEnvelope) &&
           areDoublesBitwiseEqual(firstContext.regional.watershedConvergenceFactor,
                                  secondContext.regional.watershedConvergenceFactor) &&
           areDoublesBitwiseEqual(firstContext.regional.macroStructuralIntensity,
                                  secondContext.regional.macroStructuralIntensity) &&
           areDoublesBitwiseEqual(firstContext.regional.prevailingWindTangent.coordinateX,
                                  secondContext.regional.prevailingWindTangent.coordinateX) &&
           areDoublesBitwiseEqual(firstContext.regional.prevailingWindTangent.coordinateY,
                                  secondContext.regional.prevailingWindTangent.coordinateY) &&
           areDoublesBitwiseEqual(firstContext.regional.prevailingWindTangent.coordinateZ,
                                  secondContext.regional.prevailingWindTangent.coordinateZ) &&
           areDoublesBitwiseEqual(firstContext.regional.prevailingWindEastComponent,
                                  secondContext.regional.prevailingWindEastComponent) &&
           areDoublesBitwiseEqual(firstContext.regional.prevailingWindNorthComponent,
                                  secondContext.regional.prevailingWindNorthComponent) &&
           areDoublesBitwiseEqual(firstContext.regional.prevailingWindSpeedMetersPerSecond,
                                  secondContext.regional.prevailingWindSpeedMetersPerSecond) &&
           areDoublesBitwiseEqual(firstContext.regional.preservedImpactBasinWeight,
                                  secondContext.regional.preservedImpactBasinWeight) &&
           areDoublesBitwiseEqual(firstContext.regional.preservedImpactBasinRadiusMeters,
                                  secondContext.regional.preservedImpactBasinRadiusMeters) &&
           areDoublesBitwiseEqual(firstContext.regional.preservedImpactBasinRadialNormalized,
                                  secondContext.regional.preservedImpactBasinRadialNormalized) &&
           areDoublesBitwiseEqual(firstContext.regional.preservedImpactBasinOffsetTangent.coordinateX,
                                  secondContext.regional.preservedImpactBasinOffsetTangent.coordinateX) &&
           areDoublesBitwiseEqual(firstContext.regional.preservedImpactBasinOffsetTangent.coordinateY,
                                  secondContext.regional.preservedImpactBasinOffsetTangent.coordinateY) &&
           areDoublesBitwiseEqual(firstContext.regional.preservedImpactBasinOffsetTangent.coordinateZ,
                                  secondContext.regional.preservedImpactBasinOffsetTangent.coordinateZ) &&
           areDoublesBitwiseEqual(firstContext.meso.ridgeSpineFactor, secondContext.meso.ridgeSpineFactor) &&
           areDoublesBitwiseEqual(firstContext.meso.midslopeGradientFactor,
                                  secondContext.meso.midslopeGradientFactor) &&
           areDoublesBitwiseEqual(firstContext.meso.valleyFloorWeight, secondContext.meso.valleyFloorWeight) &&
           areDoublesBitwiseEqual(firstContext.meso.plateauEscarpmentWeight,
                                  secondContext.meso.plateauEscarpmentWeight) &&
           areDoublesBitwiseEqual(firstContext.meso.drainageChannelProximity,
                                  secondContext.meso.drainageChannelProximity) &&
           areDoublesBitwiseEqual(firstContext.meso.enclosedBasinWeight, secondContext.meso.enclosedBasinWeight) &&
           areDoublesBitwiseEqual(firstContext.meso.signedMesoReliefMeters,
                                  secondContext.meso.signedMesoReliefMeters) &&
           areDoublesBitwiseEqual(firstContext.site.outcropExposureWeight, secondContext.site.outcropExposureWeight) &&
           areDoublesBitwiseEqual(firstContext.site.escarpmentRimWeight, secondContext.site.escarpmentRimWeight) &&
           areDoublesBitwiseEqual(firstContext.site.footslopeApronWeight, secondContext.site.footslopeApronWeight) &&
           areDoublesBitwiseEqual(firstContext.site.channelBenchWeight, secondContext.site.channelBenchWeight) &&
           areDoublesBitwiseEqual(firstContext.site.coastalPromontoryWeight,
                                  secondContext.site.coastalPromontoryWeight);
}

[[nodiscard]] bool verifyBitwiseDeterminismAndSensitivity() {
    constexpr double planetRadiusMeters = referencePlanetRadiusMeters;
    const std::array<core::Vector3Double, 8U> probeDirections{{
        core::normalizeVector({0.0, 1.0, 0.0}),
        core::normalizeVector({0.0, -1.0, 0.0}),
        core::normalizeVector({1.0, 0.0, 0.0}),
        core::normalizeVector({-1.0, 0.0, 0.0}),
        core::normalizeVector({0.0, 0.0, 1.0}),
        core::normalizeVector({0.48, 0.72, 0.50}),
        core::normalizeVector({-0.61, -0.35, 0.71}),
        core::normalizeVector({0.22, -0.88, -0.42}),
    }};

    int seedChangedCount = 0;
    for (const core::Vector3Double& unitNormal : probeDirections) {
        const core::Vector3Double surfacePointMeters = core::scaleVector(unitNormal, planetRadiusMeters);
        const PlanetaryTruthSample syntheticTruth{
            .elevationAboveSeaLevelMeters = 1'650.0,
            .surfaceSlopeTangent = 0.075,
            .regionalReliefMeters = 1'100.0,
            .tectonicStrainRate = 1.8e-15,
            .crustalThicknessMeters = 45'000.0,
            .annualPrecipitationMeters = 1.35,
            .surfaceRunoffIntensity = 0.65,
            .sedimentThicknessMeters = 120.0,
            .lithifiedStrataFraction = 0.78,
            .surfaceTemperatureKelvin = 280.0,
            .waterDepthMeters = 0.0,
            .surfaceUnitNormal = unitNormal,
            .brittleDamageFraction = 0.36,
        };

        const RegionalFieldSample regionalDirect = evaluateRegionalField(syntheticTruth, surfacePointMeters, 42U);
        const MesoFieldSample mesoDirect = evaluateMesoField(syntheticTruth, regionalDirect, surfacePointMeters, 42U);
        const SiteFieldSample siteDirect =
            evaluateSiteField(syntheticTruth, regionalDirect, mesoDirect, surfacePointMeters, 42U);
        const MultiscaleFieldContext chainedContext{.regional = regionalDirect, .meso = mesoDirect, .site = siteDirect};
        const MultiscaleFieldContext combinedFirst =
            evaluateMultiscaleFieldContext(syntheticTruth, surfacePointMeters, 42U);
        const MultiscaleFieldContext combinedSecond =
            evaluateMultiscaleFieldContext(syntheticTruth, surfacePointMeters, 42U);

        if (!verifyFiniteAndBoundedContext(combinedFirst, unitNormal) ||
            !areMultiscaleContextsBitwiseEqual(chainedContext, combinedFirst) ||
            !areMultiscaleContextsBitwiseEqual(combinedFirst, combinedSecond)) {
            std::fprintf(stderr, "[FAIL] MultiscaleFieldTests: bitwise determinism or bounds failed\n");
            return false;
        }

        const MultiscaleFieldContext alternateSeed =
            evaluateMultiscaleFieldContext(syntheticTruth, surfacePointMeters, 1'337U);
        if (!areMultiscaleContextsBitwiseEqual(combinedFirst, alternateSeed)) {
            ++seedChangedCount;
        }
    }

    // Verify SurfaceMaterialSample adapter produces valid truth sample and bounded context.
    surfaceExplorer::SurfaceMaterialSample materialSample{};
    materialSample.column = surfaceExplorer::makeSurfaceVoxelColumn(320.0);
    materialSample.surfaceTemperatureKelvin = 287.0f;
    materialSample.landformEvaluation.combinedSlopeMagnitude = 0.05;
    materialSample.landformEvaluation.regionalSedimentAlluviumDepthMeters = 45.0f;
    const core::Vector3Double adapterNormal = core::normalizeVector({0.6, 0.5, 0.62});
    const PlanetaryTruthSample adapterTruth =
        buildPlanetaryTruthSampleFromSurfaceMaterial(materialSample, adapterNormal);
    const MultiscaleFieldContext adapterContext =
        evaluateMultiscaleFieldContext(adapterTruth, core::scaleVector(adapterNormal, planetRadiusMeters), 42U);
    if (seedChangedCount < 8 || !verifyFiniteAndBoundedContext(adapterContext, adapterNormal)) {
        std::fprintf(stderr, "[FAIL] MultiscaleFieldTests: seed sensitivity or material adapter failed\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifySmoothnessAcrossSphereSeamsAndPoles() {
    constexpr double planetRadiusMeters = referencePlanetRadiusMeters;
    const std::array<std::pair<const char*, core::Vector3Double>, 4U> transectCenters{{
        {"equator", {1.0, 0.0, 0.0}},
        {"antimeridian", {-1.0, 0.0, 0.0}},
        {"north-pole", {0.0, 1.0, 0.0}},
        {"mid-latitude", core::normalizeVector({0.58, 0.46, -0.67})},
    }};

    for (const auto& [label, originUnit] : transectCenters) {
        const core::Vector3Double referenceAxis = std::abs(originUnit.coordinateY) < 0.9
                                                      ? core::Vector3Double{0.0, 1.0, 0.0}
                                                      : core::Vector3Double{1.0, 0.0, 0.0};
        const core::Vector3Double tangentAxis =
            core::normalizeVector(core::computeCrossProduct(referenceAxis, originUnit));
        const core::Vector3Double bitangentAxis = core::computeCrossProduct(originUnit, tangentAxis);

        const auto measureMaximumStep = [&](double stepMeters, int halfSampleCount, double& maximumMesoOut,
                                            double& maximumSiteOut, double& maximumReliefOut,
                                            double& minimumStrikeDotOut,
                                            double& maximumWindVelocityStepOut) noexcept -> bool {
            MultiscaleFieldContext previousContext{};
            maximumMesoOut = 0.0;
            maximumSiteOut = 0.0;
            maximumReliefOut = 0.0;
            minimumStrikeDotOut = 1.0;
            maximumWindVelocityStepOut = 0.0;
            for (int stepIndex = -halfSampleCount; stepIndex <= halfSampleCount; ++stepIndex) {
                const double offsetMeters = static_cast<double>(stepIndex) * stepMeters;
                const core::Vector3Double unitNormal = offsetUnitDirectionOnSphere(
                    originUnit, tangentAxis, bitangentAxis, offsetMeters, 0.35 * offsetMeters, planetRadiusMeters);
                const PlanetaryTruthSample truth{
                    .elevationAboveSeaLevelMeters = 1'400.0,
                    .surfaceSlopeTangent = 0.06,
                    .regionalReliefMeters = 900.0,
                    .tectonicStrainRate = 1.5e-15,
                    .crustalThicknessMeters = 44'000.0,
                    .annualPrecipitationMeters = 1.1,
                    .surfaceRunoffIntensity = 0.5,
                    .sedimentThicknessMeters = 140.0,
                    .lithifiedStrataFraction = 0.85,
                    .surfaceTemperatureKelvin = 282.0,
                    .waterDepthMeters = 0.0,
                    .surfaceUnitNormal = unitNormal,
                    .brittleDamageFraction = 0.30,
                };
                const MultiscaleFieldContext currentContext =
                    evaluateMultiscaleFieldContext(truth, core::scaleVector(unitNormal, planetRadiusMeters), 42U);
                if (!verifyFiniteAndBoundedContext(currentContext, unitNormal)) {
                    return false;
                }
                if (stepIndex > -halfSampleCount) {
                    maximumMesoOut = std::max({
                        maximumMesoOut,
                        std::abs(currentContext.regional.orogenicBeltEnvelope -
                                 previousContext.regional.orogenicBeltEnvelope),
                        std::abs(currentContext.meso.ridgeSpineFactor - previousContext.meso.ridgeSpineFactor),
                        std::abs(currentContext.meso.valleyFloorWeight - previousContext.meso.valleyFloorWeight),
                        std::abs(currentContext.meso.plateauEscarpmentWeight -
                                 previousContext.meso.plateauEscarpmentWeight),
                    });
                    maximumSiteOut = std::max({
                        maximumSiteOut,
                        std::abs(currentContext.site.outcropExposureWeight -
                                 previousContext.site.outcropExposureWeight),
                        std::abs(currentContext.site.escarpmentRimWeight - previousContext.site.escarpmentRimWeight),
                        std::abs(currentContext.site.footslopeApronWeight - previousContext.site.footslopeApronWeight),
                        std::abs(currentContext.site.channelBenchWeight - previousContext.site.channelBenchWeight),
                    });
                    maximumReliefOut =
                        std::max(maximumReliefOut, std::abs(currentContext.meso.signedMesoReliefMeters -
                                                            previousContext.meso.signedMesoReliefMeters));
                    minimumStrikeDotOut =
                        std::min(minimumStrikeDotOut,
                                 std::abs(core::computeDotProduct(currentContext.regional.strikeDirectionTangent,
                                                                  previousContext.regional.strikeDirectionTangent)));
                    const core::Vector3Double currentWindVelocity =
                        core::scaleVector(currentContext.regional.prevailingWindTangent,
                                          currentContext.regional.prevailingWindSpeedMetersPerSecond);
                    const core::Vector3Double previousWindVelocity =
                        core::scaleVector(previousContext.regional.prevailingWindTangent,
                                          previousContext.regional.prevailingWindSpeedMetersPerSecond);
                    maximumWindVelocityStepOut = std::max(
                        maximumWindVelocityStepOut,
                        core::computeVectorLength(core::subtractVectors(currentWindVelocity, previousWindVelocity)));
                }
                previousContext = currentContext;
            }
            return true;
        };

        double coarseMesoStep = 0.0;
        double coarseSiteStep = 0.0;
        double coarseReliefStep = 0.0;
        double coarseStrikeDot = 1.0;
        double coarseWindStep = 0.0;
        double fineMesoStep = 0.0;
        double fineSiteStep = 0.0;
        double fineReliefStep = 0.0;
        double fineStrikeDot = 1.0;
        double fineWindStep = 0.0;
        if (!measureMaximumStep(20.0, 40, coarseMesoStep, coarseSiteStep, coarseReliefStep, coarseStrikeDot,
                                coarseWindStep) ||
            !measureMaximumStep(2.0, 40, fineMesoStep, fineSiteStep, fineReliefStep, fineStrikeDot, fineWindStep)) {
            std::fprintf(stderr, "[FAIL] MultiscaleFieldTests (%s): non-finite or out-of-range sample\n", label);
            return false;
        }
        if (coarseMesoStep > 0.08 || coarseSiteStep > 0.24 || coarseReliefStep > 8.0 || coarseStrikeDot < 0.995 ||
            coarseWindStep > 0.05 || fineMesoStep > 0.012 || fineSiteStep > 0.030 || fineReliefStep > 1.0 ||
            fineStrikeDot < 0.9999 || fineWindStep > 0.005) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleFieldTests (%s): discontinuity (coarseMeso=%.4f fineMeso=%.4f "
                         "coarseSite=%.4f fineSite=%.4f coarseRelief=%.2f fineRelief=%.2f strikeDot=%.5f "
                         "coarseWind=%.4f fineWind=%.4f)\n",
                         label, coarseMesoStep, fineMesoStep, coarseSiteStep, fineSiteStep, coarseReliefStep,
                         fineReliefStep, fineStrikeDot, coarseWindStep, fineWindStep);
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyZeroMeanElevationConservationAndDeepWaterZero() {
    constexpr double planetRadiusMeters = referencePlanetRadiusMeters;
    const std::array<std::pair<const char*, core::Vector3Double>, 3U> patches{{
        {"mid-latitude", core::normalizeVector({0.48, 0.72, 0.50})},
        {"equator", {1.0, 0.0, 0.0}},
        {"antimeridian", {-1.0, 0.0, 0.0}},
    }};

    for (const auto& [label, originUnit] : patches) {
        core::Vector3Double eastTangent{};
        core::Vector3Double northTangent{};
        core::computeLocalEastNorthTangents(originUnit, eastTangent, northTangent);
        constexpr int samplesPerAxis = 41;
        constexpr double patchExtentMeters = 100'000.0;
        double reliefSumMeters = 0.0;
        double maximumAbsoluteReliefMeters = 0.0;
        for (int rowIndex = 0; rowIndex < samplesPerAxis; ++rowIndex) {
            const double northMeters =
                ((static_cast<double>(rowIndex) / static_cast<double>(samplesPerAxis - 1)) - 0.5) * patchExtentMeters;
            for (int columnIndex = 0; columnIndex < samplesPerAxis; ++columnIndex) {
                const double eastMeters =
                    ((static_cast<double>(columnIndex) / static_cast<double>(samplesPerAxis - 1)) - 0.5) *
                    patchExtentMeters;
                const core::Vector3Double unitNormal = offsetUnitDirectionOnSphere(
                    originUnit, eastTangent, northTangent, eastMeters, northMeters, planetRadiusMeters);
                const PlanetaryTruthSample mountainTruth{
                    .elevationAboveSeaLevelMeters = 2'100.0,
                    .surfaceSlopeTangent = 0.09,
                    .regionalReliefMeters = 1'250.0,
                    .tectonicStrainRate = 2.4e-15,
                    .crustalThicknessMeters = 46'000.0,
                    .annualPrecipitationMeters = 1.2,
                    .surfaceRunoffIntensity = 0.6,
                    .surfaceTemperatureKelvin = 276.0,
                    .waterDepthMeters = 0.0,
                    .surfaceUnitNormal = unitNormal,
                    .brittleDamageFraction = 0.44,
                };
                const MultiscaleFieldContext sample = evaluateMultiscaleFieldContext(
                    mountainTruth, core::scaleVector(unitNormal, planetRadiusMeters), 42U);
                reliefSumMeters += sample.meso.signedMesoReliefMeters;
                maximumAbsoluteReliefMeters =
                    std::max(maximumAbsoluteReliefMeters, std::abs(sample.meso.signedMesoReliefMeters));
            }
        }
        const double meanReliefMeters = reliefSumMeters / static_cast<double>(samplesPerAxis * samplesPerAxis);
        const double relativeMeanFraction =
            maximumAbsoluteReliefMeters > 1.0e-6 ? (std::abs(meanReliefMeters) / maximumAbsoluteReliefMeters) : 1.0;
        std::printf("  [multiscale-field] 100 km patch (%s): mean=%.3f m maxAmp=%.1f m |mean|/amp=%.3f%%\n", label,
                    meanReliefMeters, maximumAbsoluteReliefMeters, relativeMeanFraction * 100.0);
        // Justified by Gauss's Divergence Theorem over a 100 km patch for 2.55..10.8 km Laplacian octaves (< 2% bound).
        if (!(maximumAbsoluteReliefMeters > 120.0) || !(relativeMeanFraction < 0.02)) {
            std::fprintf(stderr,
                         "[FAIL] MultiscaleFieldTests (%s): zero-mean elevation conservation violated "
                         "(mean=%.3f m maxAmp=%.1f m ratio=%.4f)\n",
                         label, meanReliefMeters, maximumAbsoluteReliefMeters, relativeMeanFraction);
            return false;
        }
    }

    // Deep water must smoothly attenuate mesoscale relief and site/meso weights to exact 0.0.
    const core::Vector3Double oceanNormal = core::normalizeVector({0.31, -0.78, 0.54});
    const PlanetaryTruthSample deepWaterTruth{
        .elevationAboveSeaLevelMeters = -2'400.0,
        .surfaceSlopeTangent = 0.005,
        .regionalReliefMeters = 200.0,
        .crustalThicknessMeters = 8'000.0,
        .waterDepthMeters = 2'400.0,
        .surfaceUnitNormal = oceanNormal,
    };
    const MultiscaleFieldContext deepWaterContext =
        evaluateMultiscaleFieldContext(deepWaterTruth, core::scaleVector(oceanNormal, planetRadiusMeters), 42U);
    if (deepWaterContext.meso.signedMesoReliefMeters != 0.0 || deepWaterContext.meso.ridgeSpineFactor != 0.0 ||
        deepWaterContext.meso.valleyFloorWeight != 0.0 || deepWaterContext.site.outcropExposureWeight != 0.0 ||
        deepWaterContext.regional.orogenicBeltEnvelope != 0.0) {
        std::fprintf(stderr, "[FAIL] MultiscaleFieldTests: deep-water zero attenuation failed\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyUniformHundredKilometerArchetypeDiversity() {
    constexpr double planetRadiusMeters = defaultPlanetRadiusMeters;
    constexpr int samplesPerAxis = 33;
    constexpr double patchExtentMeters = 100'000.0;
    const core::Vector3Double patchOrigin = core::normalizeVector({0.55, 0.52, -0.65});
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(patchOrigin, eastTangent, northTangent);

    // 1. Uniform 100 km high-relief convergent mountain cell: ridges -> OrogenicFoldBelt, valley floors -> HumusCanopy.
    WorldArchetypeContext mountainBase{};
    mountainBase.planetRadiusMeters = planetRadiusMeters;
    mountainBase.elevationMeters = 1'820.0;
    mountainBase.solidSeabedElevationMeters = 1'820.0;
    mountainBase.crustalTotalThicknessMeters = 46'000.0;
    mountainBase.brittleDamage = 0.42;
    mountainBase.localSlopeGradient = 0.08;
    mountainBase.surfaceTemperatureKelvin = 277.5;
    mountainBase.soilThicknessMeters = 0.38;
    mountainBase.vegetationCarbonKilogramsPerSquareMeter = 0.92;
    mountainBase.budykoAridityIndex = 0.78;
    mountainBase.runoffDischargeCubicMetersPerSecond = 85.0;
    mountainBase.felsicFraction = 0.74;
    mountainBase.basaltFraction = 0.20;
    mountainBase.carbonateFraction = 0.06;
    mountainBase.planetSeed = 42U;

    int mountainOrogenicCount = 0;
    int mountainValleyMeadowCount = 0;
    int mountainFallbackCount = 0;
    double ridgeOrogenicWeightSum = 0.0;
    int ridgeSampleCount = 0;
    double valleyMeadowWeightSum = 0.0;
    int valleySampleCount = 0;
    for (int rowIndex = 0; rowIndex < samplesPerAxis; ++rowIndex) {
        const double northMeters =
            ((static_cast<double>(rowIndex) / static_cast<double>(samplesPerAxis - 1)) - 0.5) * patchExtentMeters;
        for (int columnIndex = 0; columnIndex < samplesPerAxis; ++columnIndex) {
            const double eastMeters =
                ((static_cast<double>(columnIndex) / static_cast<double>(samplesPerAxis - 1)) - 0.5) *
                patchExtentMeters;
            WorldArchetypeContext sampleContext = mountainBase;
            sampleContext.unitDirection = offsetUnitDirectionOnSphere(patchOrigin, eastTangent, northTangent,
                                                                      eastMeters, northMeters, planetRadiusMeters);
            sampleContext.worldPositionMeters =
                core::scaleVector(sampleContext.unitDirection, planetRadiusMeters + sampleContext.elevationMeters);
            const MultiscaleFieldContext field = evaluateWorldArchetypeMultiscaleField(sampleContext);
            const RegionalArchetypeWeights weights = evaluateRegionalArchetype(sampleContext, field, {}, false);
            if (weights.isFallback) {
                ++mountainFallbackCount;
            }
            if (weights.primaryIdentifier == ArchetypeIdentifier::OrogenicFoldBelt) {
                ++mountainOrogenicCount;
            } else if (weights.primaryIdentifier == ArchetypeIdentifier::HumusCanopyFloor) {
                ++mountainValleyMeadowCount;
            }
            if (field.meso.ridgeSpineFactor > 0.50) {
                ridgeOrogenicWeightSum += static_cast<double>(
                    weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::OrogenicFoldBelt)]);
                ++ridgeSampleCount;
            }
            if (field.meso.valleyFloorWeight > 0.62 && field.meso.ridgeSpineFactor < 0.20) {
                valleyMeadowWeightSum += static_cast<double>(
                    weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::HumusCanopyFloor)]);
                ++valleySampleCount;
            }
        }
    }
    const double meanRidgeOrogenic = ridgeSampleCount > 0 ? (ridgeOrogenicWeightSum / ridgeSampleCount) : 0.0;
    const double meanValleyMeadow = valleySampleCount > 0 ? (valleyMeadowWeightSum / valleySampleCount) : 0.0;
    std::printf("  [multiscale-field] 100 km mountain cell: orogenic=%d meadowValley=%d fallback=%d | "
                "ridgeOrog=%.2f valleyMeadow=%.2f\n",
                mountainOrogenicCount, mountainValleyMeadowCount, mountainFallbackCount, meanRidgeOrogenic,
                meanValleyMeadow);
    if (mountainFallbackCount != 0 || mountainOrogenicCount < 450 || mountainValleyMeadowCount < 100 ||
        meanRidgeOrogenic < 0.85 || meanValleyMeadow < 0.55) {
        std::fprintf(stderr, "[FAIL] MultiscaleFieldTests: mountain 100 km intra-cell diversity check failed\n");
        return false;
    }

    // 2. Uniform 100 km lithified quartz-arenite plateau cell: pillars cluster on escarpments, valleys open to meadow.
    WorldArchetypeContext plateauBase{};
    plateauBase.planetRadiusMeters = planetRadiusMeters;
    plateauBase.elevationMeters = 420.0;
    plateauBase.solidSeabedElevationMeters = 420.0;
    plateauBase.crustalTotalThicknessMeters = 34'000.0;
    plateauBase.brittleDamage = 0.18;
    plateauBase.localSlopeGradient = 0.04;
    plateauBase.surfaceTemperatureKelvin = 286.5;
    plateauBase.coarseSiliciclasticThicknessMeters = 165.0;
    plateauBase.fineSiliciclasticThicknessMeters = 28.0;
    plateauBase.carbonateThicknessMeters = 10.0;
    plateauBase.sedimentLithificationFraction = 0.88;
    plateauBase.soilThicknessMeters = 0.45;
    plateauBase.vegetationCarbonKilogramsPerSquareMeter = 0.58;
    plateauBase.budykoAridityIndex = 0.85;
    plateauBase.runoffDischargeCubicMetersPerSecond = 35.0;
    plateauBase.felsicFraction = 0.70;
    plateauBase.basaltFraction = 0.24;
    plateauBase.carbonateFraction = 0.06;
    plateauBase.planetSeed = 42U;

    int plateauPillarCount = 0;
    int plateauMeadowCount = 0;
    int plateauFallbackCount = 0;
    double escarpmentPillarWeightSum = 0.0;
    int escarpmentSampleCount = 0;
    double valleyPillarWeightSum = 0.0;
    int plateauValleyCount = 0;
    for (int rowIndex = 0; rowIndex < samplesPerAxis; ++rowIndex) {
        const double northMeters =
            ((static_cast<double>(rowIndex) / static_cast<double>(samplesPerAxis - 1)) - 0.5) * patchExtentMeters;
        for (int columnIndex = 0; columnIndex < samplesPerAxis; ++columnIndex) {
            const double eastMeters =
                ((static_cast<double>(columnIndex) / static_cast<double>(samplesPerAxis - 1)) - 0.5) *
                patchExtentMeters;
            WorldArchetypeContext sampleContext = plateauBase;
            sampleContext.unitDirection = offsetUnitDirectionOnSphere(patchOrigin, eastTangent, northTangent,
                                                                      eastMeters, northMeters, planetRadiusMeters);
            sampleContext.worldPositionMeters =
                core::scaleVector(sampleContext.unitDirection, planetRadiusMeters + sampleContext.elevationMeters);
            const MultiscaleFieldContext field = evaluateWorldArchetypeMultiscaleField(sampleContext);
            const RegionalArchetypeWeights weights = evaluateRegionalArchetype(sampleContext, field, {}, false);
            if (weights.isFallback) {
                ++plateauFallbackCount;
            }
            if (weights.primaryIdentifier == ArchetypeIdentifier::JointedArenitePillarField) {
                ++plateauPillarCount;
            } else if (weights.primaryIdentifier == ArchetypeIdentifier::HumusCanopyFloor) {
                ++plateauMeadowCount;
            }
            const double pillarWeight = static_cast<double>(
                weights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::JointedArenitePillarField)]);
            if (field.meso.plateauEscarpmentWeight > 0.50 && field.meso.valleyFloorWeight < 0.35) {
                escarpmentPillarWeightSum += pillarWeight;
                ++escarpmentSampleCount;
            }
            if (field.meso.valleyFloorWeight > 0.60 && field.meso.plateauEscarpmentWeight < 0.25) {
                valleyPillarWeightSum += pillarWeight;
                ++plateauValleyCount;
            }
        }
    }
    const double meanEscarpmentPillar =
        escarpmentSampleCount > 0 ? (escarpmentPillarWeightSum / escarpmentSampleCount) : 0.0;
    const double meanValleyPillar = plateauValleyCount > 0 ? (valleyPillarWeightSum / plateauValleyCount) : 1.0;
    std::printf("  [multiscale-field] 100 km plateau cell: pillars=%d meadowValley=%d fallback=%d | "
                "escarpmentPillar=%.2f valleyPillar=%.2f\n",
                plateauPillarCount, plateauMeadowCount, plateauFallbackCount, meanEscarpmentPillar, meanValleyPillar);
    if (plateauFallbackCount != 0 || plateauPillarCount < 180 || plateauMeadowCount < 180 ||
        (meanEscarpmentPillar - meanValleyPillar) < 0.45) {
        std::fprintf(stderr, "[FAIL] MultiscaleFieldTests: plateau 100 km intra-cell diversity check failed\n");
        return false;
    }
    return true;
}

} // namespace

bool checkMultiscaleField() {
    const bool determinism = verifyBitwiseDeterminismAndSensitivity();
    const bool smoothness = verifySmoothnessAcrossSphereSeamsAndPoles();
    const bool conservation = verifyZeroMeanElevationConservationAndDeepWaterZero();
    const bool diversity = verifyUniformHundredKilometerArchetypeDiversity();
    const bool windBands = verifyPlanetaryCirculationWindBandsAndPoles();
    const bool impactBasins = verifyRarePreservedImpactBasins();
    return determinism && smoothness && conservation && diversity && windBands && impactBasins;
}

} // namespace derivean::engine::test
