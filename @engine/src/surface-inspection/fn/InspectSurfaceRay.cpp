// Cohesive read-only surface raycast & bisection unit (511 lines): combines Band A 3D SDF raymarch, live Meso
// elevation delta, analytical far-field/relief support, water surface hits, and finite-difference normal/curvature.
#include "surface-inspection/fn/InspectSurfaceRay.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "surface-explorer/fn/SampleFarFieldAimSupportElevation.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"
#include "surface-inspection/fn/SurfaceInspectionCamera.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <optional>

namespace derivean::engine::surfaceInspection {
namespace {

constexpr double outerReliefEnvelopeFloorMeters = 25'000.0;
constexpr double archetypePeakEnvelopeMarginMeters = 3'000.0;
constexpr double liveMesoActivePoolMaximumDistanceMeters = 24'000.0;
constexpr double bandABoxStepMinimumMeters = 0.12;
constexpr double bandABoxStepMaximumMeters = 1.50;
constexpr int bandAMaximumSteps = 320;
constexpr int bandABisectionIterations = 16;

struct ColumnSupportEvaluation {
    double solidElevationMeters = 0.0;
    double fluidSurfaceElevationMeters = 0.0;
    double mesoElevationDeltaMeters = 0.0;
    bool hasFluidSurface = false;
    bool planetaryArchetypeSurface = false;
    bool mesoDeltaApplied = false;

    [[nodiscard]] double supportElevationMeters() const noexcept {
        return (hasFluidSurface && fluidSurfaceElevationMeters > solidElevationMeters) ? fluidSurfaceElevationMeters
                                                                                       : solidElevationMeters;
    }
};

struct RayPointSample {
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    double rayElevationMeters = 0.0;
    ColumnSupportEvaluation support{};
};

struct BandASdfIntersection {
    bool hit = false;
    double hitDistanceMeters = 0.0;
    glm::dvec3 hitWorldPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 surfaceNormalWorldUnit{0.0, 1.0, 0.0};
    int stepCount = 0;
};

[[nodiscard]] double computeExactRayElevationMeters(double planetRadiusMeters, double originElevationMeters,
                                                    double originRadialMeters, double radialProjection,
                                                    double distanceMeters) noexcept {
    const double deltaRadiusSquared = originElevationMeters * (2.0 * planetRadiusMeters + originElevationMeters) +
                                      2.0 * distanceMeters * originRadialMeters * radialProjection +
                                      distanceMeters * distanceMeters;
    const double radialLengthMeters =
        std::sqrt(std::max(0.0, planetRadiusMeters * planetRadiusMeters + deltaRadiusSquared));
    return deltaRadiusSquared / (radialLengthMeters + planetRadiusMeters);
}

[[nodiscard]] ColumnSupportEvaluation evaluateColumnSupport(const SurfacePointInspectionQuery& query,
                                                            const surfaceExplorer::SurfaceRelief* relief,
                                                            glm::dvec3 unitDirection, double distanceMeters,
                                                            std::uint32_t& hintTriangleIndexInOut) noexcept {
    const surfaceExplorer::FarFieldSupportColumnSample baseColumn =
        surfaceExplorer::detail::sampleFarFieldAimSupportColumn(relief, unitDirection, query.planetRadiusMeters,
                                                                distanceMeters, hintTriangleIndexInOut);
    ColumnSupportEvaluation evaluation{
        .solidElevationMeters = std::isfinite(baseColumn.solidElevationMeters) ? baseColumn.solidElevationMeters : 0.0,
        .fluidSurfaceElevationMeters =
            std::isfinite(baseColumn.fluidSurfaceElevationMeters) ? baseColumn.fluidSurfaceElevationMeters : 0.0,
        .mesoElevationDeltaMeters = 0.0,
        .hasFluidSurface = baseColumn.hasFluidSurface && std::isfinite(baseColumn.fluidSurfaceElevationMeters),
        .planetaryArchetypeSurface = baseColumn.planetaryArchetypeSurface,
        .mesoDeltaApplied = false,
    };
    if (query.liveMesoSampler.available()) {
        if (const auto chartMeters =
                convertWorldDirectionToChartMeters(query.explorer, query.planetRadiusMeters, unitDirection);
            chartMeters.has_value()) {
            const double offsetEast = std::abs(chartMeters->x - query.explorer.chartMeters.x);
            const double offsetSouth = std::abs(chartMeters->y - query.explorer.chartMeters.y);
            if (std::max(offsetEast, offsetSouth) <= liveMesoActivePoolMaximumDistanceMeters) {
                double elevationDeltaMeters = 0.0;
                if (query.liveMesoSampler.sampleElevationDeltaMeters(query.liveMesoSampler.context, chartMeters->x,
                                                                     chartMeters->y, elevationDeltaMeters) &&
                    std::isfinite(elevationDeltaMeters)) {
                    evaluation.solidElevationMeters += elevationDeltaMeters;
                    evaluation.mesoElevationDeltaMeters = elevationDeltaMeters;
                    evaluation.mesoDeltaApplied = true;
                }
            }
        }
    }
    return evaluation;
}

[[nodiscard]] BandASdfIntersection intersectBandASignedDistanceField(const SurfacePointInspectionQuery& query,
                                                                     const SurfaceInspectionRay& ray,
                                                                     double maximumDistanceMeters) noexcept {
    BandASdfIntersection result{};
    const surfaceExplorer::LocalSignedDistanceCollisionField* field = query.bandASignedDistanceField;
    if (field == nullptr || !field->isReady()) {
        return result;
    }
    const double fieldMaxDistanceMeters = std::min(maximumDistanceMeters, surfaceInspectionBandAMaximumDistanceMeters);
    if (fieldMaxDistanceMeters <= surfaceInspectionMinimumStartDistanceMeters) {
        return result;
    }
    const glm::dvec3 fieldSouth = glm::cross(field->chartEast, field->chartUp);
    const double safeRadiusMeters =
        field->planetRadiusMeters > 1.0 ? field->planetRadiusMeters : query.planetRadiusMeters;

    const auto worldPointToFieldChart = [&](glm::dvec3 worldPointMeters) noexcept -> glm::dvec3 {
        const glm::dvec3 explorerChart =
            convertWorldPointToSurfaceChart(query.explorer, query.planetRadiusMeters, worldPointMeters);
        return field->transformChartPointToFieldFrame(explorerChart, query.explorer.up, query.explorer.east,
                                                      query.explorer.south);
    };

    const glm::dvec3 originFieldChart = worldPointToFieldChart(ray.originWorldMeters);
    const glm::dvec3 nextPointFieldChart = worldPointToFieldChart(ray.originWorldMeters + ray.directionWorldUnit);
    const glm::dvec3 rayDirectionFieldChart = nextPointFieldChart - originFieldChart;
    const double directionLength = glm::length(rayDirectionFieldChart);
    if (!std::isfinite(directionLength) || directionLength <= 1.0e-8) {
        return result;
    }
    const glm::dvec3 unitDirectionField = rayDirectionFieldChart / directionLength;

    const glm::dvec3 boxMinimum = field->originChartMeters + glm::dvec3{0.5 * field->voxelSpacingMeters};
    const glm::dvec3 boxMaximum =
        field->originChartMeters +
        glm::dvec3{
            static_cast<double>(field->samplesX - 1U) * field->voxelSpacingMeters - 0.5 * field->voxelSpacingMeters,
            static_cast<double>(field->samplesY - 1U) * field->voxelSpacingMeters - 0.5 * field->voxelSpacingMeters,
            static_cast<double>(field->samplesZ - 1U) * field->voxelSpacingMeters - 0.5 * field->voxelSpacingMeters,
        };

    double enterDistanceMeters = surfaceInspectionMinimumStartDistanceMeters;
    double exitDistanceMeters = fieldMaxDistanceMeters;
    for (int axis = 0; axis < 3; ++axis) {
        const double originComponent = originFieldChart[axis];
        const double directionComponent = unitDirectionField[axis];
        if (std::abs(directionComponent) <= 1.0e-9) {
            if (originComponent < boxMinimum[axis] || originComponent > boxMaximum[axis]) {
                return result;
            }
        } else {
            double slabNear = (boxMinimum[axis] - originComponent) / directionComponent;
            double slabFar = (boxMaximum[axis] - originComponent) / directionComponent;
            if (slabNear > slabFar) {
                std::swap(slabNear, slabFar);
            }
            enterDistanceMeters = std::max(enterDistanceMeters, slabNear);
            exitDistanceMeters = std::min(exitDistanceMeters, slabFar);
            if (enterDistanceMeters > exitDistanceMeters) {
                return result;
            }
        }
    }

    double previousDistanceMeters = enterDistanceMeters;
    double currentDistanceMeters = enterDistanceMeters;
    const double initialSignedDistance =
        field->sampleSignedDistanceMeters(originFieldChart + unitDirectionField * currentDistanceMeters);
    if (!std::isfinite(initialSignedDistance) || initialSignedDistance <= 0.0) {
        return result;
    }

    bool bracketFound = false;
    for (int stepIndex = 0; stepIndex < bandAMaximumSteps && currentDistanceMeters <= exitDistanceMeters; ++stepIndex) {
        ++result.stepCount;
        const double signedDistanceMeters =
            field->sampleSignedDistanceMeters(originFieldChart + unitDirectionField * currentDistanceMeters);
        if (!std::isfinite(signedDistanceMeters)) {
            return {};
        }
        if (signedDistanceMeters <= 0.0) {
            bracketFound = true;
            break;
        }
        const double stepMeters =
            std::clamp(0.5 * signedDistanceMeters, bandABoxStepMinimumMeters, bandABoxStepMaximumMeters);
        previousDistanceMeters = currentDistanceMeters;
        currentDistanceMeters = std::min(exitDistanceMeters + 1.0e-4, currentDistanceMeters + stepMeters);
    }
    if (!bracketFound) {
        return {};
    }

    double lowDistanceMeters = previousDistanceMeters;
    double highDistanceMeters = std::min(currentDistanceMeters, exitDistanceMeters);
    for (int iteration = 0; iteration < bandABisectionIterations; ++iteration) {
        const double middleDistanceMeters = 0.5 * (lowDistanceMeters + highDistanceMeters);
        const double middleSignedDistance =
            field->sampleSignedDistanceMeters(originFieldChart + unitDirectionField * middleDistanceMeters);
        if (middleSignedDistance <= 0.0) {
            highDistanceMeters = middleDistanceMeters;
        } else {
            lowDistanceMeters = middleDistanceMeters;
        }
    }

    const glm::dvec3 hitFieldChart = originFieldChart + unitDirectionField * highDistanceMeters;
    const surfaceExplorer::SignedDistanceGradientSample gradientSample =
        field->sampleSignedDistanceAndGradientMeters(hitFieldChart);
    const glm::dvec3 gradientWorld = field->chartEast * gradientSample.gradient.x +
                                     field->chartUp * gradientSample.gradient.y +
                                     fieldSouth * gradientSample.gradient.z;
    const double gradientLength = glm::length(gradientWorld);
    const glm::dvec3 hitWorldMeters = ray.originWorldMeters + ray.directionWorldUnit * highDistanceMeters;
    const glm::dvec3 fallbackUp = glm::normalize(hitWorldMeters);
    static_cast<void>(safeRadiusMeters);

    result.hit = true;
    result.hitDistanceMeters = highDistanceMeters;
    result.hitWorldPositionMeters = hitWorldMeters;
    result.surfaceNormalWorldUnit = gradientLength > 1.0e-6 ? (gradientWorld / gradientLength) : fallbackUp;
    return result;
}

void computeSurfaceNormalAndCurvature(const SurfacePointInspectionQuery& query,
                                      const surfaceExplorer::SurfaceRelief* relief, glm::dvec3 unitDirection,
                                      double centerElevationMeters, double hitDistanceMeters, bool isWaterSurface,
                                      std::uint32_t& hintTriangleIndexInOut, glm::dvec3& surfaceNormalWorldUnitOut,
                                      double& curvaturePerMeterOut) noexcept {
    if (isWaterSurface) {
        surfaceNormalWorldUnitOut = unitDirection;
        curvaturePerMeterOut = 0.0;
        return;
    }
    const double spanMeters =
        std::clamp(hitDistanceMeters * surfaceInspectionNormalRangeRatio, surfaceInspectionNormalMinimumSpanMeters,
                   surfaceInspectionNormalMaximumSpanMeters);
    const double safeRadiusMeters = std::max(query.planetRadiusMeters, 1.0);
    const double angularOffsetRadians = spanMeters / safeRadiusMeters;

    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(unitDirection, eastAxis, northAxis);

    const auto sampleSolidAt = [&](glm::dvec3 offsetDirection) noexcept -> double {
        return evaluateColumnSupport(query, relief, glm::normalize(offsetDirection), hitDistanceMeters,
                                     hintTriangleIndexInOut)
            .solidElevationMeters;
    };
    const double elevationPlusEast = sampleSolidAt(unitDirection + eastAxis * angularOffsetRadians);
    const double elevationMinusEast = sampleSolidAt(unitDirection - eastAxis * angularOffsetRadians);
    const double elevationPlusNorth = sampleSolidAt(unitDirection + northAxis * angularOffsetRadians);
    const double elevationMinusNorth = sampleSolidAt(unitDirection - northAxis * angularOffsetRadians);

    const double slopeEast = (elevationPlusEast - elevationMinusEast) / (2.0 * spanMeters);
    const double slopeNorth = (elevationPlusNorth - elevationMinusNorth) / (2.0 * spanMeters);
    const glm::dvec3 normalWorld = unitDirection - eastAxis * slopeEast - northAxis * slopeNorth;
    const double normalLength = glm::length(normalWorld);
    surfaceNormalWorldUnitOut =
        (std::isfinite(normalLength) && normalLength > 1.0e-8) ? (normalWorld / normalLength) : unitDirection;

    const double secondDerivativeEast =
        (elevationPlusEast - 2.0 * centerElevationMeters + elevationMinusEast) / (spanMeters * spanMeters);
    const double secondDerivativeNorth =
        (elevationPlusNorth - 2.0 * centerElevationMeters + elevationMinusNorth) / (spanMeters * spanMeters);
    const double meanCurvature = -0.5 * (secondDerivativeEast + secondDerivativeNorth);
    curvaturePerMeterOut = std::isfinite(meanCurvature) ? meanCurvature : 0.0;
}

} // namespace

SurfaceRayHit inspectSurfaceRay(const SurfacePointInspectionQuery& query,
                                const surfaceExplorer::SurfaceRelief* relief) noexcept {
    SurfaceRayHit result{};
    if (!std::isfinite(query.planetRadiusMeters) || !(query.planetRadiusMeters > 0.0)) {
        return result;
    }

    const SurfaceInspectionRay cameraCenterRay =
        buildSurfaceInspectionScreenRay(query.explorer, query.planetRadiusMeters, relief, 0.5, 0.5,
                                        query.viewportAspectRatio, query.verticalFieldOfViewRadians);

    if (query.targetKind == SurfaceInspectionTargetKind::GeographicPoint) {
        if (!std::isfinite(query.latitudeDegrees) || !std::isfinite(query.longitudeDegrees)) {
            return result;
        }
        const core::Vector3Double unitCore =
            simulation::sphere::computeDirectionFromGeographicDegrees(query.latitudeDegrees, query.longitudeDegrees);
        const glm::dvec3 unitDirection{unitCore.coordinateX, unitCore.coordinateY, unitCore.coordinateZ};
        std::uint32_t hintTriangleIndex = surfaceExplorer::invalidDelaunayTriangleHint;
        const ColumnSupportEvaluation support =
            evaluateColumnSupport(query, relief, unitDirection, 0.0, hintTriangleIndex);
        const bool hitWater =
            support.hasFluidSurface && support.fluidSurfaceElevationMeters > support.solidElevationMeters;
        const double hitElevationMeters = support.supportElevationMeters();
        const glm::dvec3 hitWorldMeters = unitDirection * (query.planetRadiusMeters + hitElevationMeters);
        const glm::dvec3 deltaWorldMeters = hitWorldMeters - cameraCenterRay.originWorldMeters;
        const double distanceMeters = glm::length(deltaWorldMeters);

        result.hit = true;
        result.hitSource =
            hitWater ? SurfaceInspectionHitSource::WaterSurface
                     : (support.mesoDeltaApplied
                            ? SurfaceInspectionHitSource::LiveMesoTilePool
                            : (support.planetaryArchetypeSurface ? SurfaceInspectionHitSource::FarFieldSupport
                                                                 : SurfaceInspectionHitSource::SurfaceReliefField));
        result.rayOriginWorldMeters = cameraCenterRay.originWorldMeters;
        result.rayDirectionWorldUnit =
            distanceMeters > 1.0e-8 ? (deltaWorldMeters / distanceMeters) : cameraCenterRay.directionWorldUnit;
        result.hitWorldPositionMeters = hitWorldMeters;
        result.hitUnitDirection = unitDirection;
        result.hitDistanceMeters = distanceMeters;
        result.hitElevationMeters = hitElevationMeters;
        result.solidElevationMeters = support.solidElevationMeters;
        result.fluidSurfaceElevationMeters = support.fluidSurfaceElevationMeters;
        result.mesoElevationDeltaMeters = support.mesoElevationDeltaMeters;
        result.hasFluidSurface = support.hasFluidSurface;
        result.mesoDeltaApplied = support.mesoDeltaApplied;
        result.raymarchStepCount = 1;
        computeSurfaceNormalAndCurvature(query, relief, unitDirection, support.solidElevationMeters, distanceMeters,
                                         hitWater, hintTriangleIndex, result.surfaceNormalWorldUnit,
                                         result.curvaturePerMeter);
        return result;
    }

    SurfaceInspectionRay ray =
        query.targetKind == SurfaceInspectionTargetKind::ScreenRay
            ? buildSurfaceInspectionScreenRay(query.explorer, query.planetRadiusMeters, relief, query.screenNormalizedX,
                                              query.screenNormalizedY, query.viewportAspectRatio,
                                              query.verticalFieldOfViewRadians)
            : SurfaceInspectionRay{
                  .originWorldMeters = query.rayOriginWorldMeters,
                  .directionWorldUnit = glm::normalize(query.rayDirectionWorldUnit),
              };
    result.rayOriginWorldMeters = ray.originWorldMeters;
    result.rayDirectionWorldUnit = ray.directionWorldUnit;
    if (!std::isfinite(ray.originWorldMeters.x) || !std::isfinite(ray.originWorldMeters.y) ||
        !std::isfinite(ray.originWorldMeters.z) || !std::isfinite(ray.directionWorldUnit.x) ||
        !std::isfinite(ray.directionWorldUnit.y) || !std::isfinite(ray.directionWorldUnit.z)) {
        return result;
    }

    const double clampedMaximumDistanceMeters =
        std::clamp(std::isfinite(query.maximumDistanceMeters) ? query.maximumDistanceMeters
                                                              : defaultSurfaceInspectionMaximumDistanceMeters,
                   1.0, absoluteSurfaceInspectionMaximumDistanceMeters);

    const BandASdfIntersection bandAHit = intersectBandASignedDistanceField(query, ray, clampedMaximumDistanceMeters);

    const double originRadialMeters = glm::length(ray.originWorldMeters);
    if (!std::isfinite(originRadialMeters) || !(originRadialMeters > 0.0)) {
        return result;
    }
    const glm::dvec3 originRadialUnit = ray.originWorldMeters / originRadialMeters;
    const double originElevationMeters = originRadialMeters - query.planetRadiusMeters;
    const double radialProjection = glm::dot(originRadialUnit, ray.directionWorldUnit);
    const double outerReliefMeters =
        std::max(outerReliefEnvelopeFloorMeters,
                 surfaceExplorer::maximumReliefElevationMeters(relief) + archetypePeakEnvelopeMarginMeters);

    double nearDistanceMeters = 0.0;
    double farDistanceMeters = 0.0;
    const bool entersReliefEnvelope = surfaceExplorer::detail::intersectOuterReliefSphere(
        query.planetRadiusMeters, originElevationMeters, outerReliefMeters, radialProjection,
        surfaceInspectionMinimumStartDistanceMeters, nearDistanceMeters, farDistanceMeters);

    std::uint32_t hintTriangleIndex = surfaceExplorer::invalidDelaunayTriangleHint;
    bool heightfieldHitFound = false;
    double heightfieldHitDistanceMeters = clampedMaximumDistanceMeters;
    RayPointSample heightfieldHitSample{};
    int heightfieldSteps = 0;

    if (entersReliefEnvelope) {
        const double startDistanceMeters = std::max(surfaceInspectionMinimumStartDistanceMeters, nearDistanceMeters);
        const double searchLimitMeters = bandAHit.hit
                                             ? std::min(clampedMaximumDistanceMeters, bandAHit.hitDistanceMeters)
                                             : clampedMaximumDistanceMeters;
        const double endDistanceMeters = std::min(farDistanceMeters, searchLimitMeters);

        const auto evaluateRayAt = [&](double distanceMeters) noexcept -> RayPointSample {
            const glm::dvec3 pointWorldMeters = ray.originWorldMeters + ray.directionWorldUnit * distanceMeters;
            const glm::dvec3 unitDirection = glm::normalize(pointWorldMeters);
            const double rayElevationMeters = computeExactRayElevationMeters(
                query.planetRadiusMeters, originElevationMeters, originRadialMeters, radialProjection, distanceMeters);
            return RayPointSample{
                .unitDirection = unitDirection,
                .rayElevationMeters = rayElevationMeters,
                .support = evaluateColumnSupport(query, relief, unitDirection, distanceMeters, hintTriangleIndex),
            };
        };

        if (startDistanceMeters <= endDistanceMeters) {
            double previousDistanceMeters =
                startDistanceMeters > surfaceInspectionMinimumStartDistanceMeters ? startDistanceMeters : 0.0;
            double currentDistanceMeters = startDistanceMeters;
            for (int stepIndex = 0; stepIndex < surfaceInspectionMaximumRaymarchSteps; ++stepIndex) {
                ++heightfieldSteps;
                const RayPointSample sample = evaluateRayAt(currentDistanceMeters);
                const double clearanceMeters = sample.rayElevationMeters - sample.support.supportElevationMeters();
                if (clearanceMeters <= 0.0) {
                    heightfieldHitFound = true;
                    heightfieldHitSample = sample;
                    heightfieldHitDistanceMeters = currentDistanceMeters;
                    break;
                }
                if (currentDistanceMeters >= endDistanceMeters) {
                    break;
                }
                const double minimumStepMeters =
                    std::clamp(surfaceInspectionMinimumStepRangeRatio * currentDistanceMeters,
                               surfaceInspectionMinimumStepFloorMeters, surfaceInspectionMinimumStepCeilingMeters);
                const double maximumStepMeters =
                    std::clamp(surfaceInspectionMaximumStepRangeRatio * currentDistanceMeters,
                               surfaceInspectionMaximumStepFloorMeters, surfaceInspectionMaximumStepCeilingMeters);
                const double adaptiveStepMeters =
                    std::clamp(surfaceInspectionClearanceStepFraction * clearanceMeters, minimumStepMeters,
                               std::max(minimumStepMeters, maximumStepMeters));
                previousDistanceMeters = currentDistanceMeters;
                currentDistanceMeters = std::min(endDistanceMeters, currentDistanceMeters + adaptiveStepMeters);
            }

            if (heightfieldHitFound) {
                double lowDistanceMeters = previousDistanceMeters;
                double highDistanceMeters = heightfieldHitDistanceMeters;
                for (int iteration = 0; iteration < surfaceInspectionBisectionIterations; ++iteration) {
                    const double middleDistanceMeters = 0.5 * (lowDistanceMeters + highDistanceMeters);
                    const RayPointSample middleSample = evaluateRayAt(middleDistanceMeters);
                    if (middleSample.rayElevationMeters <= middleSample.support.supportElevationMeters()) {
                        highDistanceMeters = middleDistanceMeters;
                        heightfieldHitSample = middleSample;
                    } else {
                        lowDistanceMeters = middleDistanceMeters;
                    }
                }
                heightfieldHitDistanceMeters = highDistanceMeters;
            }
        }
    }

    // Prefer Band A 3D SDF if it struck closer than the heightfield/water surface (overhangs, cliffs, arches).
    const bool heightfieldWaterBeforeBandA =
        heightfieldHitFound && heightfieldHitSample.support.hasFluidSurface &&
        heightfieldHitSample.support.fluidSurfaceElevationMeters > heightfieldHitSample.support.solidElevationMeters &&
        (!bandAHit.hit || heightfieldHitDistanceMeters < bandAHit.hitDistanceMeters - 0.05);

    if (bandAHit.hit && !heightfieldWaterBeforeBandA) {
        const glm::dvec3 unitDirection = glm::normalize(bandAHit.hitWorldPositionMeters);
        const double hitElevationMeters = glm::length(bandAHit.hitWorldPositionMeters) - query.planetRadiusMeters;
        const ColumnSupportEvaluation support =
            evaluateColumnSupport(query, relief, unitDirection, bandAHit.hitDistanceMeters, hintTriangleIndex);
        result.hit = true;
        result.hitSource = SurfaceInspectionHitSource::BandASparseSdf;
        result.hitWorldPositionMeters = bandAHit.hitWorldPositionMeters;
        result.hitUnitDirection = unitDirection;
        result.surfaceNormalWorldUnit = bandAHit.surfaceNormalWorldUnit;
        result.hitDistanceMeters = bandAHit.hitDistanceMeters;
        result.hitElevationMeters = hitElevationMeters;
        result.solidElevationMeters = support.solidElevationMeters;
        result.fluidSurfaceElevationMeters = support.fluidSurfaceElevationMeters;
        result.mesoElevationDeltaMeters = support.mesoElevationDeltaMeters;
        result.hasFluidSurface = support.hasFluidSurface;
        result.mesoDeltaApplied = support.mesoDeltaApplied;
        result.raymarchStepCount = bandAHit.stepCount;
        glm::dvec3 ignoredNormal{};
        computeSurfaceNormalAndCurvature(query, relief, unitDirection, support.solidElevationMeters,
                                         bandAHit.hitDistanceMeters, false, hintTriangleIndex, ignoredNormal,
                                         result.curvaturePerMeter);
        return result;
    }

    if (!heightfieldHitFound) {
        result.raymarchStepCount = heightfieldSteps + bandAHit.stepCount;
        return result;
    }

    const ColumnSupportEvaluation& support = heightfieldHitSample.support;
    const bool hitWater = support.hasFluidSurface && support.fluidSurfaceElevationMeters > support.solidElevationMeters;
    const double hitElevationMeters = support.supportElevationMeters();
    const glm::dvec3 hitWorldMeters =
        heightfieldHitSample.unitDirection * (query.planetRadiusMeters + hitElevationMeters);

    result.hit = true;
    result.hitSource = hitWater ? SurfaceInspectionHitSource::WaterSurface
                                : (support.mesoDeltaApplied ? SurfaceInspectionHitSource::LiveMesoTilePool
                                                            : (support.planetaryArchetypeSurface
                                                                   ? SurfaceInspectionHitSource::FarFieldSupport
                                                                   : SurfaceInspectionHitSource::SurfaceReliefField));
    result.hitWorldPositionMeters = hitWorldMeters;
    result.hitUnitDirection = heightfieldHitSample.unitDirection;
    result.hitDistanceMeters = heightfieldHitDistanceMeters;
    result.hitElevationMeters = hitElevationMeters;
    result.solidElevationMeters = support.solidElevationMeters;
    result.fluidSurfaceElevationMeters = support.fluidSurfaceElevationMeters;
    result.mesoElevationDeltaMeters = support.mesoElevationDeltaMeters;
    result.hasFluidSurface = support.hasFluidSurface;
    result.mesoDeltaApplied = support.mesoDeltaApplied;
    result.raymarchStepCount = heightfieldSteps + bandAHit.stepCount;
    computeSurfaceNormalAndCurvature(query, relief, heightfieldHitSample.unitDirection, support.solidElevationMeters,
                                     heightfieldHitDistanceMeters, hitWater, hintTriangleIndex,
                                     result.surfaceNormalWorldUnit, result.curvaturePerMeter);
    return result;
}

} // namespace derivean::engine::surfaceInspection
