// Cohesive single-owner Stage A non-periodic brittle localization pass (~276 lines): evaluates the three conservative
// flux terms (Airy-anchored escarpment shock-sharpening, rift graben, thrust ridge), applies flux divergence, and
// updates scarp rock damage and stratigraphic exhumation in one self-contained unit.
#include "regional-crust-cascade/fn/ApplyStageABrittleShearLocalization.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateFieldConduitAffinity.hpp"
#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"
#include "regional-crust-cascade/fn/FilterLocalVoronoiSamples.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCellsConstant = regionalTileTotalSideCells;
constexpr std::size_t totalCellsConstant = regionalTileTotalCellCount;
constexpr double squareRootOfEulerConstant = 1.6487212707001282;

struct TangentFluxVector2D {
    double fluxSquareMetersA = 0.0;
    double fluxSquareMetersB = 0.0;
};

[[nodiscard]] inline double evaluateDirectionalCurvature(double unitA, double unitB,
                                                         const SmoothScalarJet2D& jet) noexcept {
    return unitA * unitA * jet.hessianAxisAA + 2.0 * unitA * unitB * jet.hessianAxisAB +
           unitB * unitB * jet.hessianAxisBB;
}

[[nodiscard]] inline TangentFluxVector2D evaluateNonPeriodicBrittleFlux2D(
    const SmoothVoronoiBrittleFieldEvaluation& evaluation, double cellSpacingMeters,
    double planetRadiusMeters) noexcept {
    TangentFluxVector2D totalFlux{};
    const double featureHalfWidthMeters = std::clamp(0.28 * evaluation.flexuralSpacingMeters, 950.0, 1'650.0);
    const double maximumScarpSlope = dryCoulombReposeSlope * (0.95 + 0.45 * evaluation.caprockCompetence);

    // A) Non-periodic brittle escarpment shock-sharpening strictly along real L_surface crustal/elevation ramp
    // inflections. Airy-isostatic crustal-thickness steps anchor permanent mountain fronts so escarpments persist when
    // tectonic strain slows down while remaining Lipschitz-bounded under millimeter surface perturbations.
    const double elevationSlopeMagnitude =
        std::hypot(evaluation.elevation.gradientAxisA, evaluation.elevation.gradientAxisB);
    const double localElevationJumpMeters = elevationSlopeMagnitude * cellSpacingMeters;
    const double riftSuppression =
        1.0 - 0.90 * std::clamp(2.5 * std::max(evaluation.riftActivity.value, 0.0), 0.0, 1.0);
    const double effectiveEscarpmentActivity =
        riftSuppression * evaluateStructuralEscarpmentActivity(evaluation, localElevationJumpMeters, cellSpacingMeters);
    if (localElevationJumpMeters > 10.0 && effectiveEscarpmentActivity > 1.0e-4) {
        double locatorUnitA = evaluation.elevation.gradientAxisA / elevationSlopeMagnitude;
        double locatorUnitB = evaluation.elevation.gradientAxisB / elevationSlopeMagnitude;
        double locatorCurvature = evaluateDirectionalCurvature(locatorUnitA, locatorUnitB, evaluation.elevation);
        const double airyGradientA = 0.18 * evaluation.crustalThickness.gradientAxisA;
        const double airyGradientB = 0.18 * evaluation.crustalThickness.gradientAxisB;
        const double airySlopeMagnitude = std::hypot(airyGradientA, airyGradientB);
        if (airySlopeMagnitude > 1.0e-12) {
            const double alignment =
                std::max(0.0, (airyGradientA * locatorUnitA + airyGradientB * locatorUnitB) / airySlopeMagnitude);
            const double slopeFloor = 20.0 / cellSpacingMeters;
            const double anchorWeight =
                (alignment * alignment) * (airySlopeMagnitude * airySlopeMagnitude) /
                (airySlopeMagnitude * airySlopeMagnitude + 0.20 * elevationSlopeMagnitude * elevationSlopeMagnitude +
                 slopeFloor * slopeFloor);
            const double airyUnitA = airyGradientA / airySlopeMagnitude;
            const double airyUnitB = airyGradientB / airySlopeMagnitude;
            const double airyCurvature =
                0.18 * evaluateDirectionalCurvature(airyUnitA, airyUnitB, evaluation.crustalThickness);
            locatorCurvature = (1.0 - anchorWeight) * locatorCurvature +
                               anchorWeight * airyCurvature * (elevationSlopeMagnitude / airySlopeMagnitude);
            const double blendedA = (1.0 - anchorWeight) * locatorUnitA + anchorWeight * airyUnitA;
            const double blendedB = (1.0 - anchorWeight) * locatorUnitB + anchorWeight * airyUnitB;
            const double blendedLength = std::hypot(blendedA, blendedB);
            if (blendedLength > 1.0e-12) {
                locatorUnitA = blendedA / blendedLength;
                locatorUnitB = blendedB / blendedLength;
            }
        }
        const double scarpHalfWidthMeters = std::clamp(0.36 * featureHalfWidthMeters, 420.0, 620.0);
        const double focusScaleMeters = (1.15 * cellSpacingMeters * cellSpacingMeters) / scarpHalfWidthMeters;
        const double regularizedSlopeDenominator = std::hypot(elevationSlopeMagnitude, 70.0 / cellSpacingMeters);
        const double inflectionRatio = (focusScaleMeters * locatorCurvature) / regularizedSlopeDenominator;
        const double inflectionRatioSquared = inflectionRatio * inflectionRatio;
        if (inflectionRatioSquared < 24.0) {
            const double inflectionEnvelope = std::exp(-0.5 * inflectionRatioSquared);
            const double jumpRatio = localElevationJumpMeters / 85.0;
            const double reliefActivation = (jumpRatio * jumpRatio) / (1.0 + jumpRatio * jumpRatio);
            const double rawHalfStepMeters =
                1.25 * localElevationJumpMeters * effectiveEscarpmentActivity * reliefActivation;
            const double cappedHalfStepMeters =
                std::min({rawHalfStepMeters, 0.85 * evaluation.throwCapacityMeters * effectiveEscarpmentActivity,
                          (maximumScarpSlope / squareRootOfEulerConstant) * scarpHalfWidthMeters});
            const double fluxMagnitude =
                cappedHalfStepMeters * scarpHalfWidthMeters * squareRootOfEulerConstant * inflectionEnvelope;
            totalFlux.fluxSquareMetersA += fluxMagnitude * locatorUnitA;
            totalFlux.fluxSquareMetersB += fluxMagnitude * locatorUnitB;
        }
    }

    // B) Non-periodic rift-axis graben subsidence pushing mass strictly outward onto flanking rift shoulders.
    const auto riftEstimate = evaluateRidgeOffsetEstimate(evaluation.riftActivity, planetRadiusMeters);
    if (riftEstimate.active) {
        const double grabenHalfWidthMeters = 1.08 * featureHalfWidthMeters;
        const double distanceSquared = riftEstimate.offsetFromCrestAxisA * riftEstimate.offsetFromCrestAxisA +
                                       riftEstimate.offsetFromCrestAxisB * riftEstimate.offsetFromCrestAxisB;
        const double normalizedSquared = distanceSquared / (grabenHalfWidthMeters * grabenHalfWidthMeters);
        if (normalizedSquared < 16.0) {
            const double grabenEnvelope =
                std::exp(-0.35 * normalizedSquared - 0.15 * normalizedSquared * normalizedSquared);
            const double rawAmplitudeMeters =
                0.88 * evaluation.throwCapacityMeters * evaluation.riftActivity.value * riftEstimate.crestActivation;
            const double amplitudeMeters =
                std::min(rawAmplitudeMeters, (maximumScarpSlope / 2.09) * grabenHalfWidthMeters) /
                riftEstimate.dimensionNormalization;
            totalFlux.fluxSquareMetersA += amplitudeMeters * grabenEnvelope * riftEstimate.offsetFromCrestAxisA;
            totalFlux.fluxSquareMetersB += amplitudeMeters * grabenEnvelope * riftEstimate.offsetFromCrestAxisB;
        }
    }

    // C) Non-periodic convergent suture compression pushing mass strictly inward into an asymmetric thrust ridge.
    const auto compressionEstimate = evaluateRidgeOffsetEstimate(evaluation.compressionActivity, planetRadiusMeters);
    if (compressionEstimate.active) {
        const double ridgeHalfWidthMeters = 0.90 * featureHalfWidthMeters;
        const double distanceSquared =
            compressionEstimate.offsetFromCrestAxisA * compressionEstimate.offsetFromCrestAxisA +
            compressionEstimate.offsetFromCrestAxisB * compressionEstimate.offsetFromCrestAxisB;
        const double polarityA = evaluation.elevation.gradientAxisA + 0.15 * evaluation.crustalThicknessGradientAxisA;
        const double polarityB = evaluation.elevation.gradientAxisB + 0.15 * evaluation.crustalThicknessGradientAxisB;
        const double polarityNorm = std::hypot(polarityA, polarityB);
        double asymmetryWidthScale = 1.0;
        if (polarityNorm > 1.0e-6) {
            const double signedSide = (compressionEstimate.offsetFromCrestAxisA * polarityA +
                                       compressionEstimate.offsetFromCrestAxisB * polarityB) /
                                      (polarityNorm * (std::sqrt(distanceSquared) + ridgeHalfWidthMeters));
            asymmetryWidthScale = 1.0 + 0.30 * signedSide;
        }
        const double effectiveHalfWidthMeters = ridgeHalfWidthMeters * asymmetryWidthScale;
        const double normalizedSquared = distanceSquared / (effectiveHalfWidthMeters * effectiveHalfWidthMeters);
        if (normalizedSquared < 20.0) {
            const double ridgeEnvelope = std::exp(-0.5 * normalizedSquared);
            const double rawAmplitudeMeters = 1.12 * evaluation.throwCapacityMeters *
                                              evaluation.compressionActivity.value *
                                              compressionEstimate.crestActivation;
            const double amplitudeMeters =
                std::min(rawAmplitudeMeters, (maximumScarpSlope / 1.62) * ridgeHalfWidthMeters) /
                compressionEstimate.dimensionNormalization;
            totalFlux.fluxSquareMetersA -= amplitudeMeters * ridgeEnvelope * compressionEstimate.offsetFromCrestAxisA;
            totalFlux.fluxSquareMetersB -= amplitudeMeters * ridgeEnvelope * compressionEstimate.offsetFromCrestAxisB;
        }
    }
    return totalFlux;
}

} // namespace

void applyStageABrittleShearLocalization(const RegionalCrustSourceView& sourceView,
                                         std::span<const core::Vector3Double> cellUnitDirections,
                                         std::span<const std::uint32_t> touchedVoronoiCells,
                                         const StageAKinematicFields& kinematic, RegionalCrustTile& tileInOut,
                                         core::WorkQueue* workQueue) {
    if (sourceView.surfaceGrid == nullptr || touchedVoronoiCells.empty() ||
        cellUnitDirections.size() != totalCellsConstant || tileInOut.elevationMeters.size() != totalCellsConstant) {
        return;
    }

    const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
        sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                            : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                  simulation::thermodynamics::defaultComponentLaws());
    const auto sampleBuild = buildVoronoiBrittleFieldSamples(sourceView, ownedSpeciesLookup, touchedVoronoiCells);
    if (!sampleBuild.anyActiveBrittleCell || sampleBuild.samples.empty()) {
        return;
    }

    const auto& surfaceGrid = *sourceView.surfaceGrid;
    const double radiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    const double cellSpacingMeters =
        sourceView.characteristicCellSpacingMeters > 1'000.0
            ? sourceView.characteristicCellSpacingMeters
            : radiusMeters *
                  std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(std::max(surfaceGrid.totalCellCount, 1U)));
    const double blendRadiusMeters = 1.42 * cellSpacingMeters;
    const double inverseBlendRadiusSquared = 1.0 / (blendRadiusMeters * blendRadiusMeters);
    const double blendRatio = std::min(blendRadiusMeters / radiusMeters, 1.4);
    const double minimumDotProduct = 1.0 - 0.52 * blendRatio * blendRatio;

    core::Vector3Double tileCenterDirection{};
    double tileBoundingChordMeters = 0.0;
    computeTileBoundingChord(cellUnitDirections, radiusMeters, tileCenterDirection, tileBoundingChordMeters);
    std::vector<VoronoiBrittleFieldSample> tileLocalSamples;
    filterVoronoiBrittleSamplesByChord(sampleBuild.samples, tileCenterDirection, radiusMeters,
                                       tileBoundingChordMeters + 1.05 * blendRadiusMeters, tileLocalSamples);
    if (tileLocalSamples.empty()) {
        return;
    }

    std::vector<glm::vec3> brittleFluxVectors(totalCellsConstant, glm::vec3{0.0f});
    runRegionalTileRowBatches(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const core::Vector3Double pointDirection = cellUnitDirections[cellIndex];
                const glm::vec3 rawTangent = kinematic.tangentUnitU[cellIndex];
                core::Vector3Double tangentBasisA{static_cast<double>(rawTangent.x), static_cast<double>(rawTangent.y),
                                                  static_cast<double>(rawTangent.z)};
                tangentBasisA = core::subtractVectors(
                    tangentBasisA,
                    core::scaleVector(pointDirection, core::computeDotProduct(tangentBasisA, pointDirection)));
                const double basisLength = core::computeVectorLength(tangentBasisA);
                if (!(basisLength > 1.0e-12)) {
                    continue;
                }
                tangentBasisA = core::scaleVector(tangentBasisA, 1.0 / basisLength);
                const core::Vector3Double tangentBasisB = core::computeCrossProduct(pointDirection, tangentBasisA);
                const auto evaluation =
                    evaluateSmoothVoronoiBrittleFields(tileLocalSamples, pointDirection, tangentBasisA, tangentBasisB,
                                                       radiusMeters, inverseBlendRadiusSquared, minimumDotProduct);
                if (!evaluation.valid) {
                    continue;
                }
                const auto flux2D = evaluateNonPeriodicBrittleFlux2D(evaluation, cellSpacingMeters, radiusMeters);
                const core::Vector3Double fluxVector3D =
                    core::addVectors(core::scaleVector(tangentBasisA, flux2D.fluxSquareMetersA),
                                     core::scaleVector(tangentBasisB, flux2D.fluxSquareMetersB));
                brittleFluxVectors[cellIndex] = glm::vec3{static_cast<float>(fluxVector3D.coordinateX),
                                                          static_cast<float>(fluxVector3D.coordinateY),
                                                          static_cast<float>(fluxVector3D.coordinateZ)};
            }
        }
    });

    std::vector<float> deltaElevationMeters;
    applyConservativeVectorFluxDivergence(sideCellsConstant, kinematic.spacingU, kinematic.spacingV, kinematic.cellArea,
                                          kinematic.tangentUnitU, kinematic.tangentUnitV, brittleFluxVectors, false,
                                          tileInOut.elevationMeters, deltaElevationMeters, workQueue);

    const bool hasIntactLayer = tileInOut.intactElevationMeters.size() == totalCellsConstant;
    runRegionalTileRowBatches(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::size_t center = rowOffset + column;
                const float deltaThrow = deltaElevationMeters[center];
                if (hasIntactLayer) {
                    tileInOut.intactElevationMeters[center] += deltaThrow;
                }
                const float horizonCut =
                    std::max(0.0f, kinematic.horizonElevationMeters[center] - tileInOut.elevationMeters[center]);
                float exhumation =
                    std::max({tileInOut.exhumationDepthMeters[center], horizonCut, std::max(0.0f, -deltaThrow)});
                if (row > 0U && row + 1U < sideCellsConstant && column > 0U && column + 1U < sideCellsConstant) {
                    const float slopeU =
                        0.5f * (tileInOut.elevationMeters[center + 1U] - tileInOut.elevationMeters[center - 1U]) /
                        std::max(kinematic.spacingU[center], 1.0f);
                    const float slopeV = 0.5f *
                                         (tileInOut.elevationMeters[center + sideCellsConstant] -
                                          tileInOut.elevationMeters[center - sideCellsConstant]) /
                                         std::max(kinematic.spacingV[center], 1.0f);
                    const float scarpFactor = std::clamp((std::hypot(slopeU, slopeV) - 0.18f) / 0.50f, 0.0f, 1.0f);
                    if (scarpFactor > 0.0f) {
                        const float currentDamage = tileInOut.rockDamage[center];
                        tileInOut.rockDamage[center] =
                            std::clamp(currentDamage + (1.0f - currentDamage) * 0.48f * scarpFactor, 0.0f, 1.0f);
                        exhumation = std::max(exhumation, 0.90f * std::abs(deltaThrow) * scarpFactor);
                    }
                }
                tileInOut.exhumationDepthMeters[center] = exhumation;
            }
        }
    });
}

} // namespace derivean::engine::regionalCrustCascade
