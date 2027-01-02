// Cohesive 3D signed-distance ray sphere-tracer (#708/#809): unified sampling and marching across analytical callbacks,
// local binary16 signed-distance collision fields, far-field surface relief, and reference ground planes (261 lines).
#include "surface-occlusion/fn/TraceSignedDistanceRay.hpp"

#include "surface-occlusion/constant/SurfaceOcclusionConstants.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceOcclusion {
namespace {

constexpr double localFieldContainmentMarginMeters = 0.05;
constexpr double analyticalGradientStepMeters = 0.04;
constexpr double minimumUnitVectorLength = 1.0e-9;

[[nodiscard]] glm::dvec3 normalizeOrFallback(glm::dvec3 vector, glm::dvec3 fallback) noexcept {
    const double length = glm::length(vector);
    if (!std::isfinite(length) || length <= minimumUnitVectorLength) {
        return fallback;
    }
    return vector / length;
}

[[nodiscard]] glm::dvec3 chartPointToUnitSphereDirection(const SignedDistanceFieldQuery& query,
                                                         glm::dvec3 chartPointMeters) noexcept {
    const double safeRadiusMeters = query.planetRadiusMeters > 1.0 ? query.planetRadiusMeters : 6'371'000.0;
    const glm::dvec3 rawDirection = query.chartUp + query.chartEast * (chartPointMeters.x / safeRadiusMeters) +
                                    query.chartSouth * (chartPointMeters.z / safeRadiusMeters);
    return normalizeOrFallback(rawDirection, query.chartUp);
}

[[nodiscard]] glm::dvec3 evaluateAnalyticalGradientUnit(SignedDistanceEvaluatorCallback evaluator, const void* context,
                                                        glm::dvec3 chartPointMeters) noexcept {
    // Symmetric 4-tap tetrahedral finite-difference gradient (exact for linear signed-distance fields).
    const glm::dvec3 offsetZero{1.0, -1.0, -1.0};
    const glm::dvec3 offsetOne{-1.0, -1.0, 1.0};
    const glm::dvec3 offsetTwo{-1.0, 1.0, -1.0};
    const glm::dvec3 offsetThree{1.0, 1.0, 1.0};
    const double sampleZero = evaluator(context, chartPointMeters + offsetZero * analyticalGradientStepMeters);
    const double sampleOne = evaluator(context, chartPointMeters + offsetOne * analyticalGradientStepMeters);
    const double sampleTwo = evaluator(context, chartPointMeters + offsetTwo * analyticalGradientStepMeters);
    const double sampleThree = evaluator(context, chartPointMeters + offsetThree * analyticalGradientStepMeters);
    const glm::dvec3 gradient =
        offsetZero * sampleZero + offsetOne * sampleOne + offsetTwo * sampleTwo + offsetThree * sampleThree;
    return normalizeOrFallback(gradient, {0.0, 1.0, 0.0});
}

[[nodiscard]] glm::dvec3 rotateFieldNormalToCurrentChart(
    const SignedDistanceFieldQuery& query, const surfaceExplorer::LocalSignedDistanceCollisionField& field,
    glm::dvec3 fieldNormalUnit) noexcept {
    if (glm::dot(field.chartUp, query.chartUp) >= 1.0 - 1.0e-12 &&
        glm::dot(field.chartEast, query.chartEast) >= 1.0 - 1.0e-12) {
        return fieldNormalUnit;
    }
    const glm::dvec3 fieldSouth = glm::cross(field.chartEast, field.chartUp);
    const glm::dvec3 worldNormal =
        field.chartEast * fieldNormalUnit.x + field.chartUp * fieldNormalUnit.y + fieldSouth * fieldNormalUnit.z;
    return normalizeOrFallback({glm::dot(worldNormal, query.chartEast), glm::dot(worldNormal, query.chartUp),
                                glm::dot(worldNormal, query.chartSouth)},
                               {0.0, 1.0, 0.0});
}

[[nodiscard]] bool sampleLocalFieldSignedDistance(const SignedDistanceFieldQuery& query, glm::dvec3 chartPointMeters,
                                                  double& signedDistanceMetersOut,
                                                  glm::dvec3* normalChartUnitOut) noexcept {
    const auto* field = query.localSignedDistanceField;
    if (field == nullptr || !field->isReady()) {
        return false;
    }
    const glm::dvec3 fieldPointMeters =
        field->transformChartPointToFieldFrame(chartPointMeters, query.chartUp, query.chartEast, query.chartSouth);
    if (!field->containsChartPoint(fieldPointMeters, localFieldContainmentMarginMeters)) {
        return false;
    }
    const auto sample = field->sampleSignedDistanceAndGradientMeters(fieldPointMeters);
    if (!std::isfinite(sample.signedDistanceMeters)) {
        return false;
    }
    signedDistanceMetersOut = sample.signedDistanceMeters;
    if (normalChartUnitOut != nullptr) {
        const glm::dvec3 fieldNormalUnit = normalizeOrFallback(sample.gradient, {0.0, 1.0, 0.0});
        *normalChartUnitOut = rotateFieldNormalToCurrentChart(query, *field, fieldNormalUnit);
    }
    return true;
}

[[nodiscard]] bool sampleHeightfieldFallback(const SignedDistanceFieldQuery& query, glm::dvec3 chartPointMeters,
                                             double& signedDistanceMetersOut, glm::dvec3* normalChartUnitOut) noexcept {
    if (query.allowFarFieldReliefContinuation && query.surfaceRelief != nullptr) {
        const glm::dvec3 unitDirection = chartPointToUnitSphereDirection(query, chartPointMeters);
        const double groundElevationMeters = surfaceExplorer::sampleSurfaceReliefElevationMeters(
            *query.surfaceRelief, unitDirection, query.planetRadiusMeters);
        if (std::isfinite(groundElevationMeters)) {
            signedDistanceMetersOut =
                (chartPointMeters.y - groundElevationMeters) * signedDistanceHeightfieldLipschitzScale;
            if (normalChartUnitOut != nullptr) {
                constexpr double slopeProbeMeters = 1.5;
                const glm::dvec3 eastDirection =
                    chartPointToUnitSphereDirection(query, chartPointMeters + glm::dvec3{slopeProbeMeters, 0.0, 0.0});
                const glm::dvec3 southDirection =
                    chartPointToUnitSphereDirection(query, chartPointMeters + glm::dvec3{0.0, 0.0, slopeProbeMeters});
                const double eastElevation = surfaceExplorer::sampleSurfaceReliefElevationMeters(
                    *query.surfaceRelief, eastDirection, query.planetRadiusMeters);
                const double southElevation = surfaceExplorer::sampleSurfaceReliefElevationMeters(
                    *query.surfaceRelief, southDirection, query.planetRadiusMeters);
                const double derivativeEast = (eastElevation - groundElevationMeters) / slopeProbeMeters;
                const double derivativeSouth = (southElevation - groundElevationMeters) / slopeProbeMeters;
                *normalChartUnitOut = normalizeOrFallback({-derivativeEast, 1.0, -derivativeSouth}, {0.0, 1.0, 0.0});
            }
            return true;
        }
    }
    if (query.hasReferenceGroundPlane) {
        signedDistanceMetersOut = chartPointMeters.y - query.referenceGroundElevationMeters;
        if (normalChartUnitOut != nullptr) {
            *normalChartUnitOut = {0.0, 1.0, 0.0};
        }
        return true;
    }
    return false;
}

[[nodiscard]] bool tryIntersectReferenceGroundPlane(const SignedDistanceFieldQuery& query, glm::dvec3 originChartMeters,
                                                    glm::dvec3 unitDirection, double minimumDistanceMeters,
                                                    double maximumRangeMeters, SignedDistanceRayHit& hitOut) noexcept {
    if (!query.hasReferenceGroundPlane || unitDirection.y >= -1.0e-5) {
        return false;
    }
    const double intersectionDistanceMeters =
        (query.referenceGroundElevationMeters - originChartMeters.y) / unitDirection.y;
    if (intersectionDistanceMeters < minimumDistanceMeters || intersectionDistanceMeters > maximumRangeMeters) {
        return false;
    }
    hitOut.hit = true;
    hitOut.distanceMeters = intersectionDistanceMeters;
    hitOut.hitPositionChartMeters = originChartMeters + unitDirection * intersectionDistanceMeters;
    hitOut.hitNormalChartUnit = {0.0, 1.0, 0.0};
    return true;
}

} // namespace

bool sampleSignedDistanceAndNormalChart(const SignedDistanceFieldQuery& query, glm::dvec3 chartPointMeters,
                                        double& signedDistanceMetersOut, glm::dvec3& normalChartUnitOut,
                                        bool& insideLocalFieldOut) noexcept {
    insideLocalFieldOut = false;
    if (query.customSignedDistanceEvaluator != nullptr) {
        const double distanceMeters = query.customSignedDistanceEvaluator(query.customContext, chartPointMeters);
        if (!std::isfinite(distanceMeters)) {
            return false;
        }
        signedDistanceMetersOut = distanceMeters;
        normalChartUnitOut =
            evaluateAnalyticalGradientUnit(query.customSignedDistanceEvaluator, query.customContext, chartPointMeters);
        insideLocalFieldOut = true;
        return true;
    }
    if (sampleLocalFieldSignedDistance(query, chartPointMeters, signedDistanceMetersOut, &normalChartUnitOut)) {
        insideLocalFieldOut = true;
        return true;
    }
    return sampleHeightfieldFallback(query, chartPointMeters, signedDistanceMetersOut, &normalChartUnitOut);
}

SignedDistanceRayHit traceSignedDistanceRay(const SignedDistanceFieldQuery& query, glm::dvec3 originChartMeters,
                                            glm::dvec3 directionChartUnit, double maximumRangeMeters,
                                            double startOffsetMeters, std::uint32_t maximumStepCount) noexcept {
    SignedDistanceRayHit result{};
    const double safeMaximumRangeMeters = std::max(maximumRangeMeters, 0.0);
    result.distanceMeters = safeMaximumRangeMeters;
    const double directionLength = glm::length(directionChartUnit);
    if (!std::isfinite(directionLength) || directionLength <= minimumUnitVectorLength ||
        !(safeMaximumRangeMeters > 0.0)) {
        return result;
    }
    const glm::dvec3 unitDirection = directionChartUnit / directionLength;
    double traveledMeters = std::clamp(startOffsetMeters, 0.0, safeMaximumRangeMeters);
    std::uint32_t farFieldStepCount = 0U;

    for (std::uint32_t stepIndex = 0U; stepIndex < maximumStepCount && traveledMeters < safeMaximumRangeMeters;
         ++stepIndex) {
        result.stepCount = stepIndex + 1U;
        const glm::dvec3 samplePointMeters = originChartMeters + unitDirection * traveledMeters;

        if (query.customSignedDistanceEvaluator != nullptr) {
            const double distanceMeters = query.customSignedDistanceEvaluator(query.customContext, samplePointMeters);
            if (!std::isfinite(distanceMeters)) {
                break;
            }
            if (distanceMeters <= signedDistanceSurfaceHitThresholdMeters) {
                result.hit = true;
                result.distanceMeters = traveledMeters;
                result.hitPositionChartMeters = samplePointMeters;
                result.hitNormalChartUnit = evaluateAnalyticalGradientUnit(query.customSignedDistanceEvaluator,
                                                                           query.customContext, samplePointMeters);
                return result;
            }
            traveledMeters += std::max(distanceMeters * 0.95, signedDistanceMinimumAdvanceStepMeters);
            continue;
        }

        double localDistanceMeters = 0.0;
        if (sampleLocalFieldSignedDistance(query, samplePointMeters, localDistanceMeters, nullptr)) {
            if (localDistanceMeters <= signedDistanceSurfaceHitThresholdMeters) {
                glm::dvec3 hitNormal{0.0, 1.0, 0.0};
                static_cast<void>(
                    sampleLocalFieldSignedDistance(query, samplePointMeters, localDistanceMeters, &hitNormal));
                result.hit = true;
                result.distanceMeters = traveledMeters;
                result.hitPositionChartMeters = samplePointMeters;
                result.hitNormalChartUnit = hitNormal;
                return result;
            }
            traveledMeters += std::max(localDistanceMeters * 0.92, signedDistanceMinimumAdvanceStepMeters);
            continue;
        }

        result.exitedLocalFieldBounds = true;
        if (query.allowFarFieldReliefContinuation && query.surfaceRelief != nullptr) {
            if (farFieldStepCount >= signedDistanceMaximumFarFieldReliefSteps) {
                break;
            }
            ++farFieldStepCount;
            double reliefDistanceMeters = 0.0;
            if (!sampleHeightfieldFallback(query, samplePointMeters, reliefDistanceMeters, nullptr)) {
                break;
            }
            if (reliefDistanceMeters <= signedDistanceSurfaceHitThresholdMeters * 2.0) {
                glm::dvec3 hitNormal{0.0, 1.0, 0.0};
                static_cast<void>(
                    sampleHeightfieldFallback(query, samplePointMeters, reliefDistanceMeters, &hitNormal));
                result.hit = true;
                result.distanceMeters = traveledMeters;
                result.hitPositionChartMeters = samplePointMeters;
                result.hitNormalChartUnit = hitNormal;
                return result;
            }
            const double remainingMeters = safeMaximumRangeMeters - traveledMeters;
            const double minimumFarStepMeters =
                remainingMeters /
                static_cast<double>(signedDistanceMaximumFarFieldReliefSteps - farFieldStepCount + 1U);
            traveledMeters += std::max(reliefDistanceMeters, minimumFarStepMeters);
            continue;
        }

        if (tryIntersectReferenceGroundPlane(query, originChartMeters, unitDirection, traveledMeters,
                                             safeMaximumRangeMeters, result)) {
            return result;
        }
        break;
    }

    result.distanceMeters = safeMaximumRangeMeters;
    result.hitPositionChartMeters = originChartMeters + unitDirection * safeMaximumRangeMeters;
    return result;
}

} // namespace derivean::engine::surfaceOcclusion
