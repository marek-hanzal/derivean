// Cohesive single-owner Stage A non-periodic brittle localization pass (~316 lines): combines the 2x2 Hessian ridge
// offset estimator, the three conservative flux terms (escarpment shock-sharpening, rift graben, thrust ridge), flux
// divergence application, and scarp damage/exhumation update in one self-contained unit.
#include "regional-crust-cascade/fn/ApplyStageABrittleShearLocalization.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"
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

template <typename Body> void runBrittleRowBands(std::uint32_t rowCount, core::WorkQueue* workQueue, Body&& body) {
    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(rowCount) + rowsPerBatch - 1U) / rowsPerBatch;
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, [&](std::size_t batchIndex) noexcept {
            const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
            const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, rowCount);
            body(beginRow, endRow);
        });
    } else {
        body(0U, rowCount);
    }
}

struct RidgeOffsetEstimate {
    double offsetFromCrestAxisA = 0.0;
    double offsetFromCrestAxisB = 0.0;
    double crestActivation = 0.0;
    double dimensionNormalization = 1.0;
    bool active = false;
};

// Computes singularity-free signed perpendicular offset in meters from a continuous 1D ridge or 2D peak of a smooth
// tectonic activity field via 2x2 Hessian eigen-projection (zero periodic functions, exact zero on constant or linear
// fields, zero pinch-off at along-strike saddles).
[[nodiscard]] inline RidgeOffsetEstimate evaluateRidgeOffsetEstimate(const SmoothScalarJet2D& activityJet,
                                                                     double planetRadiusMeters) noexcept {
    RidgeOffsetEstimate estimate{};
    if (!(activityJet.value > 1.0e-4)) {
        return estimate;
    }

    const double trace = activityJet.hessianAxisAA + activityJet.hessianAxisBB;
    const double halfDifference = 0.5 * (activityJet.hessianAxisAA - activityJet.hessianAxisBB);
    const double eigenvalueRadius = std::hypot(halfDifference, activityJet.hessianAxisAB);
    const double minimumEigenvalue = 0.5 * trace - eigenvalueRadius;
    const double maximumEigenvalue = 0.5 * trace + eigenvalueRadius;

    const double acrossCrestCurvature = std::max(0.0, -minimumEigenvalue);
    const double alongCrestCurvature = std::max(0.0, -maximumEigenvalue);
    // Reject spherical-metric / uniform-field roundoff (<~ 2 / R^2) while keeping planet-scale and L=7 sutures at 100%.
    const double curvatureFloor = 2.0 * activityJet.value / (planetRadiusMeters * planetRadiusMeters);
    if (!(acrossCrestCurvature > 0.05 * curvatureFloor)) {
        return estimate;
    }

    double minimumEigenvectorA = 1.0;
    double minimumEigenvectorB = 0.0;
    if (eigenvalueRadius > 1.0e-18) {
        if (halfDifference >= 0.0) {
            minimumEigenvectorA = -activityJet.hessianAxisAB;
            minimumEigenvectorB = eigenvalueRadius + halfDifference;
        } else {
            minimumEigenvectorA = eigenvalueRadius - halfDifference;
            minimumEigenvectorB = -activityJet.hessianAxisAB;
        }
        const double vectorLength = std::hypot(minimumEigenvectorA, minimumEigenvectorB);
        if (vectorLength > 1.0e-18) {
            minimumEigenvectorA /= vectorLength;
            minimumEigenvectorB /= vectorLength;
        }
    }

    const double isotropicRatio = std::clamp(alongCrestCurvature / acrossCrestCurvature, 0.0, 1.0);
    const double isotropicBlend = isotropicRatio * isotropicRatio;
    const double gradientAlongMinimum =
        activityJet.gradientAxisA * minimumEigenvectorA + activityJet.gradientAxisB * minimumEigenvectorB;
    const double projectedGradientA = (1.0 - isotropicBlend) * gradientAlongMinimum * minimumEigenvectorA +
                                      isotropicBlend * activityJet.gradientAxisA;
    const double projectedGradientB = (1.0 - isotropicBlend) * gradientAlongMinimum * minimumEigenvectorB +
                                      isotropicBlend * activityJet.gradientAxisB;
    const double inverseCurvature = 1.0 / acrossCrestCurvature;

    const double curvatureRatio = acrossCrestCurvature / (2.0 * curvatureFloor);
    const double curvatureRatioSquared = curvatureRatio * curvatureRatio;
    const double curvatureRatioFourth = curvatureRatioSquared * curvatureRatioSquared;
    estimate.offsetFromCrestAxisA = -projectedGradientA * inverseCurvature;
    estimate.offsetFromCrestAxisB = -projectedGradientB * inverseCurvature;
    estimate.crestActivation = curvatureRatioFourth / (1.0 + curvatureRatioFourth);
    estimate.dimensionNormalization = 1.0 + isotropicBlend;
    estimate.active = true;
    return estimate;
}

struct TangentFluxVector2D {
    double fluxSquareMetersA = 0.0;
    double fluxSquareMetersB = 0.0;
};

[[nodiscard]] inline TangentFluxVector2D evaluateNonPeriodicBrittleFlux2D(
    const SmoothVoronoiBrittleFieldEvaluation& evaluation, double cellSpacingMeters,
    double planetRadiusMeters) noexcept {
    TangentFluxVector2D totalFlux{};
    const double featureHalfWidthMeters = std::clamp(0.30 * evaluation.flexuralSpacingMeters, 1'050.0, 1'850.0);
    // Physical rock cliff stability envelope scaling smoothly from dry Coulomb repose (tan 34 deg) to competent rock.
    const double maximumScarpSlope = dryCoulombReposeSlope * (0.95 + 0.45 * evaluation.caprockCompetence);

    // A) Non-periodic brittle escarpment shock-sharpening strictly along real L_surface elevation ramp inflections.
    const double elevationSlopeMagnitude =
        std::hypot(evaluation.elevation.gradientAxisA, evaluation.elevation.gradientAxisB);
    const double localElevationJumpMeters = elevationSlopeMagnitude * cellSpacingMeters;
    if (localElevationJumpMeters > 5.0 && evaluation.escarpmentActivity > 1.0e-4) {
        const double uphillUnitA = evaluation.elevation.gradientAxisA / elevationSlopeMagnitude;
        const double uphillUnitB = evaluation.elevation.gradientAxisB / elevationSlopeMagnitude;
        const double curvatureAlongSlope = uphillUnitA * uphillUnitA * evaluation.elevation.hessianAxisAA +
                                           2.0 * uphillUnitA * uphillUnitB * evaluation.elevation.hessianAxisAB +
                                           uphillUnitB * uphillUnitB * evaluation.elevation.hessianAxisBB;
        const double scarpHalfWidthMeters = 0.76 * featureHalfWidthMeters;
        const double focusScaleMeters = (2.5 * cellSpacingMeters * cellSpacingMeters) / (2.0 * scarpHalfWidthMeters);
        const double inflectionRatio = (focusScaleMeters * curvatureAlongSlope) / elevationSlopeMagnitude;
        const double inflectionRatioSquared = inflectionRatio * inflectionRatio;
        if (inflectionRatioSquared < 24.0) {
            const double inflectionEnvelope = std::exp(-0.5 * inflectionRatioSquared);
            const double reliefActivation = localElevationJumpMeters / (localElevationJumpMeters + 140.0);
            const double rawHalfStepMeters =
                0.52 * localElevationJumpMeters * evaluation.escarpmentActivity * reliefActivation;
            const double cappedHalfStepMeters =
                std::min({rawHalfStepMeters, 0.85 * evaluation.throwCapacityMeters * evaluation.escarpmentActivity,
                          (maximumScarpSlope / squareRootOfEulerConstant) * scarpHalfWidthMeters});
            const double fluxMagnitude =
                cappedHalfStepMeters * scarpHalfWidthMeters * squareRootOfEulerConstant * inflectionEnvelope;
            totalFlux.fluxSquareMetersA += fluxMagnitude * uphillUnitA;
            totalFlux.fluxSquareMetersB += fluxMagnitude * uphillUnitB;
        }
    }

    // B) Non-periodic rift-axis graben subsidence pushing mass strictly outward onto flanking rift shoulders.
    const auto riftEstimate = evaluateRidgeOffsetEstimate(evaluation.riftActivity, planetRadiusMeters);
    if (riftEstimate.active) {
        const double grabenHalfWidthMeters = 1.12 * featureHalfWidthMeters;
        const double distanceSquared = riftEstimate.offsetFromCrestAxisA * riftEstimate.offsetFromCrestAxisA +
                                       riftEstimate.offsetFromCrestAxisB * riftEstimate.offsetFromCrestAxisB;
        const double normalizedSquared = distanceSquared / (grabenHalfWidthMeters * grabenHalfWidthMeters);
        if (normalizedSquared < 16.0) {
            const double grabenEnvelope =
                std::exp(-0.35 * normalizedSquared - 0.15 * normalizedSquared * normalizedSquared);
            const double rawAmplitudeMeters =
                0.92 * evaluation.throwCapacityMeters * evaluation.riftActivity.value * riftEstimate.crestActivation;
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
        const double ridgeHalfWidthMeters = 0.92 * featureHalfWidthMeters;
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
            const double rawAmplitudeMeters = 1.08 * evaluation.throwCapacityMeters *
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

    std::vector<glm::vec3> brittleFluxVectors(totalCellsConstant, glm::vec3{0.0f});
    runBrittleRowBands(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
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

                const auto evaluation = evaluateSmoothVoronoiBrittleFields(
                    sampleBuild.samples, pointDirection, tangentBasisA, tangentBasisB, radiusMeters,
                    inverseBlendRadiusSquared, minimumDotProduct);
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

    // Focus brittle shear damage along newly sharpened fault scarps & expose stratigraphic rock strata on cliff walls.
    runBrittleRowBands(sideCellsConstant, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCellsConstant;
            for (std::uint32_t column = 0U; column < sideCellsConstant; ++column) {
                const std::size_t center = rowOffset + column;
                const float deltaThrow = deltaElevationMeters[center];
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
