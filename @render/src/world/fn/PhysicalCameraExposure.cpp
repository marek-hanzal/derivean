#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::render::world {
namespace {

constexpr double blackbodyReferenceLinearLuminanceAt1800Kelvin = 5.8013436e-5;
constexpr double blackbodyExposureLuminanceAtReference = 1.78;
constexpr double blackbodyVisibilityStartKelvin = 550.0;
constexpr double blackbodyVisibilityFullKelvin = 650.0;
// Scene-referred luminance mapping to ~18% mid-gray through AgX Punchy (CameraDisplayTransform.slang).
constexpr double overcastDaylightTargetLinearLuminance = 0.064;
constexpr float minimumCameraExposureScale = 1.0e-5f;
constexpr double peripheralTaperStartFraction = 0.65;

[[nodiscard]] double evaluateAngularMeteringWeight(double horizontalNormalized, double verticalAngleRadians,
                                                   double maximumVerticalAngleRadians) noexcept {
    const double normalizedVertical =
        maximumVerticalAngleRadians > 0.0 ? (verticalAngleRadians / maximumVerticalAngleRadians) : 0.0;
    const double absoluteVertical = std::abs(normalizedVertical);
    if (absoluteVertical >= 1.0) {
        return 0.0;
    }
    double peripheralWindow = 1.0;
    if (absoluteVertical > peripheralTaperStartFraction) {
        const double taperProgress =
            (absoluteVertical - peripheralTaperStartFraction) / (1.0 - peripheralTaperStartFraction);
        peripheralWindow = 0.5 * (1.0 + std::cos(std::numbers::pi * taperProgress));
    }
    const double squaredRadius = horizontalNormalized * horizontalNormalized + normalizedVertical * normalizedVertical;
    const double centerBias = 0.55 + 0.45 * std::exp(-0.8 * squaredRadius);
    return peripheralWindow * centerBias;
}

struct BlackbodySpectralBin {
    double secondRadiationRatioKelvin;
    double weightX;
    double weightY;
    double weightZ;
};

// Exact 16-bin 25 nanometer midpoint quadrature over 380-780 nanometers matching PhysicalBlackbodyCommon.slang.
constexpr std::array<BlackbodySpectralBin, 16U> blackbodyCie1931SpectralWeights{{
    {36656.7357, 0.3294709, 0.0763930, 2.8689831},
    {34461.7216, 8.8691979, 0.3596069, 39.6657970},
    {32514.7317, 21.2828236, 1.2979502, 103.7061776},
    {30775.9760, 9.6426892, 3.5916375, 63.2640952},
    {29213.7437, 0.7060517, 8.1825908, 14.0049797},
    {27802.4517, 1.4272762, 17.6757217, 2.6828207},
    {26521.2328, 6.7680012, 20.6112307, 0.3510853},
    {25352.8965, 12.4279528, 16.3689830, 0.0286710},
    {24283.1541, 14.1937033, 10.0207935, 0.0014585},
    {23300.0304, 9.9885495, 4.5009259, 0.0000462},
    {22393.4144, 3.7259443, 1.4342810, 0.0000009},
    {21554.7098, 0.7295826, 0.3174679, 0.0000000},
    {20776.5614, 0.0749508, 0.0484292, 0.0000000},
    {20052.6394, 0.0040376, 0.0050803, 0.0000000},
    {19377.4664, 0.0001140, 0.0003662, 0.0000000},
    {18746.2785, 0.0000017, 0.0000181, 0.0000000},
}};

} // namespace

double computeRec709LinearLuminance(const glm::vec3& linearColor) noexcept {
    return 0.2126 * static_cast<double>(std::max(linearColor.r, 0.0f)) +
           0.7152 * static_cast<double>(std::max(linearColor.g, 0.0f)) +
           0.0722 * static_cast<double>(std::max(linearColor.b, 0.0f));
}

double evaluateCenterMeteringWeight(double horizontalNormalized, double verticalNormalized) noexcept {
    const double squaredRadius = horizontalNormalized * horizontalNormalized + verticalNormalized * verticalNormalized;
    return 0.35 + 0.65 * std::exp(-2.0 * squaredRadius);
}

double integrateAngularMeteringWeight(double horizontalNormalized, double startAngleRadians, double endAngleRadians,
                                      double maximumVerticalAngleRadians) noexcept {
    const double spanRadians = endAngleRadians - startAngleRadians;
    if (!(spanRadians > 0.0)) {
        return 0.0;
    }
    const double midpointAngleRadians = 0.5 * (startAngleRadians + endAngleRadians);
    return (spanRadians / 6.0) *
           (evaluateAngularMeteringWeight(horizontalNormalized, startAngleRadians, maximumVerticalAngleRadians) +
            4.0 *
                evaluateAngularMeteringWeight(horizontalNormalized, midpointAngleRadians, maximumVerticalAngleRadians) +
            evaluateAngularMeteringWeight(horizontalNormalized, endAngleRadians, maximumVerticalAngleRadians));
}

bool intersectVerticalBandWithGroundArc(double bandStartAngleRadians, double bandEndAngleRadians,
                                        double nadirCenterAngleRadians, double groundHalfArcAngleRadians,
                                        double& groundStartAngleOut, double& groundEndAngleOut) noexcept {
    constexpr std::array<double, 3> periodShifts{-2.0 * std::numbers::pi, 0.0, 2.0 * std::numbers::pi};
    for (const double shiftRadians : periodShifts) {
        const double arcStartRadians = nadirCenterAngleRadians - groundHalfArcAngleRadians + shiftRadians;
        const double arcEndRadians = nadirCenterAngleRadians + groundHalfArcAngleRadians + shiftRadians;
        const double overlapStartRadians = std::max(bandStartAngleRadians, arcStartRadians);
        const double overlapEndRadians = std::min(bandEndAngleRadians, arcEndRadians);
        if (overlapEndRadians > overlapStartRadians) {
            groundStartAngleOut = overlapStartRadians;
            groundEndAngleOut = overlapEndRadians;
            return true;
        }
    }
    return false;
}

bool intersectOriginCenteredSphere(const glm::dvec3& rayOrigin, const glm::dvec3& rayDirectionUnit, double sphereRadius,
                                   double& hitDistanceOut) noexcept {
    const double projectedDistance = -glm::dot(rayOrigin, rayDirectionUnit);
    const double closestApproachSquared = glm::dot(rayOrigin, rayOrigin) - projectedDistance * projectedDistance;
    const double discriminant = sphereRadius * sphereRadius - closestApproachSquared;
    if (!(projectedDistance > 0.0) || !(discriminant >= 0.0)) {
        return false;
    }
    const double nearHitDistance = projectedDistance - std::sqrt(discriminant);
    if (!(nearHitDistance > 0.0)) {
        return false;
    }
    hitDistanceOut = nearHitDistance;
    return true;
}

glm::vec3 computePhysicalBlackbodyLinearColor(double temperatureKelvin) noexcept {
    if (!std::isfinite(temperatureKelvin) || temperatureKelvin <= blackbodyVisibilityStartKelvin) {
        return glm::vec3{0.0f, 0.0f, 0.0f};
    }
    const double normalizedVisibility = std::clamp((temperatureKelvin - blackbodyVisibilityStartKelvin) /
                                                       (blackbodyVisibilityFullKelvin - blackbodyVisibilityStartKelvin),
                                                   0.0, 1.0);
    const double visibilityTaper = normalizedVisibility * normalizedVisibility * (3.0 - 2.0 * normalizedVisibility);
    const double inverseTemperatureKelvin = 1.0 / temperatureKelvin;
    double tristimulusX = 0.0, tristimulusY = 0.0, tristimulusZ = 0.0;
    for (const auto& bin : blackbodyCie1931SpectralWeights) {
        const double exponent = bin.secondRadiationRatioKelvin * inverseTemperatureKelvin;
        if (exponent < 80.0) {
            const double inverseDenominator = 1.0 / (std::exp(exponent) - 1.0);
            tristimulusX += bin.weightX * inverseDenominator;
            tristimulusY += bin.weightY * inverseDenominator;
            tristimulusZ += bin.weightZ * inverseDenominator;
        }
    }
    const double exposureFactor =
        (blackbodyExposureLuminanceAtReference / blackbodyReferenceLinearLuminanceAt1800Kelvin) * visibilityTaper;
    return glm::vec3{
        static_cast<float>(std::max(3.2406 * tristimulusX - 1.5372 * tristimulusY - 0.4986 * tristimulusZ, 0.0) *
                           exposureFactor),
        static_cast<float>(std::max(-0.9689 * tristimulusX + 1.8758 * tristimulusY + 0.0415 * tristimulusZ, 0.0) *
                           exposureFactor),
        static_cast<float>(std::max(0.0557 * tristimulusX - 0.2040 * tristimulusY + 1.0570 * tristimulusZ, 0.0) *
                           exposureFactor),
    };
}

double computePhysicalBlackbodyLinearLuminance(double temperatureKelvin) noexcept {
    return computeRec709LinearLuminance(computePhysicalBlackbodyLinearColor(temperatureKelvin));
}

float computePhysicalAutoExposureScale(double meteredLinearLuminance, float maximumExposureScale) noexcept {
    const float safeMaximumExposure =
        std::isfinite(maximumExposureScale)
            ? std::clamp(maximumExposureScale, minimumCameraExposureScale, maximumOvercastDaylightCameraExposureScale)
            : nominalCameraExposureScale;
    if (!std::isfinite(meteredLinearLuminance) || !(meteredLinearLuminance > 0.0)) {
        return safeMaximumExposure;
    }
    const double nominalScale = static_cast<double>(nominalCameraExposureScale);
    const double highRatio = (nominalScale * meteredLinearLuminance) / targetAdaptedLinearLuminance;
    if (highRatio >= 2.0) {
        return std::clamp(static_cast<float>(targetAdaptedLinearLuminance / meteredLinearLuminance),
                          minimumCameraExposureScale, safeMaximumExposure);
    }
    if (highRatio > 0.5) {
        // C1 quadratic base-2 stop-down shoulder between 0.5x and 2.0x of high-luminance target (magma/glare).
        const double logRatio = std::log2(highRatio);
        const double stopDownExponent = 0.25 * (logRatio + 1.0) * (logRatio + 1.0);
        return std::clamp(static_cast<float>(nominalScale * std::exp2(-stopDownExponent)), minimumCameraExposureScale,
                          safeMaximumExposure);
    }
    if (safeMaximumExposure <= nominalCameraExposureScale) {
        return safeMaximumExposure;
    }
    // Symmetric C1 quadratic base-2 upward photopic adaptation toward overcast daylight mid-tone, bounded by
    // safeMaximumExposure (only active under sunlit optically-thick overcast atmospheres).
    const double lowRatio = (nominalScale * meteredLinearLuminance) / overcastDaylightTargetLinearLuminance;
    if (lowRatio >= 2.0) {
        return nominalCameraExposureScale;
    }
    double boostedExposure = overcastDaylightTargetLinearLuminance / meteredLinearLuminance;
    if (lowRatio > 0.5) {
        const double logRatio = std::log2(lowRatio);
        const double boostExponent = 0.25 * (1.0 - logRatio) * (1.0 - logRatio);
        boostedExposure = nominalScale * std::exp2(boostExponent);
    }
    return std::clamp(static_cast<float>(boostedExposure), nominalCameraExposureScale, safeMaximumExposure);
}

float advanceAdaptedCameraExposureScale(CameraExposureAdaptationState& state, float targetExposureScale,
                                        double frameDeltaSeconds, std::uint64_t sourceRunIdentity,
                                        std::uint64_t sourceMatterRevision,
                                        const glm::dvec3& observerWorldPositionMeters, bool daylightEnabled,
                                        double adaptationTimeConstantSeconds, float maximumExposureScale) noexcept {
    const float safeMaximumExposure =
        std::isfinite(maximumExposureScale)
            ? std::clamp(maximumExposureScale, minimumCameraExposureScale, maximumOvercastDaylightCameraExposureScale)
            : nominalCameraExposureScale;
    const float clampedTarget = std::isfinite(targetExposureScale)
                                    ? std::clamp(targetExposureScale, minimumCameraExposureScale, safeMaximumExposure)
                                    : safeMaximumExposure;
    const double targetLogarithmicExposure = std::log2(static_cast<double>(clampedTarget));
    const double teleportDistanceMeters =
        state.initialized ? glm::length(observerWorldPositionMeters - state.lastObserverWorldPositionMeters) : 0.0;

    const bool shouldSnap = !state.initialized || sourceRunIdentity != state.lastSourceRunIdentity ||
                            sourceMatterRevision != state.lastSourceMatterRevision ||
                            daylightEnabled != state.lastDaylightEnabled || !std::isfinite(teleportDistanceMeters) ||
                            teleportDistanceMeters > cameraExposureTeleportSnapDistanceMeters ||
                            !std::isfinite(frameDeltaSeconds) || !(frameDeltaSeconds > 0.0) ||
                            frameDeltaSeconds > maximumContinuousExposureDeltaSeconds ||
                            !std::isfinite(adaptationTimeConstantSeconds) || !(adaptationTimeConstantSeconds > 0.0);

    state.lastSourceRunIdentity = sourceRunIdentity;
    state.lastSourceMatterRevision = sourceMatterRevision;
    state.lastObserverWorldPositionMeters = observerWorldPositionMeters;
    state.lastDaylightEnabled = daylightEnabled;

    if (shouldSnap) {
        state.initialized = true;
        state.adaptedLogarithmicExposure = targetLogarithmicExposure;
        return clampedTarget;
    }

    const double blendFactor = 1.0 - std::exp(-frameDeltaSeconds / adaptationTimeConstantSeconds);
    state.adaptedLogarithmicExposure += blendFactor * (targetLogarithmicExposure - state.adaptedLogarithmicExposure);
    if (std::abs(state.adaptedLogarithmicExposure - targetLogarithmicExposure) <= 1.0e-7) {
        state.adaptedLogarithmicExposure = targetLogarithmicExposure;
        return clampedTarget;
    }
    return std::clamp(static_cast<float>(std::exp2(state.adaptedLogarithmicExposure)), minimumCameraExposureScale,
                      maximumOvercastDaylightCameraExposureScale);
}

} // namespace derivean::render::world
