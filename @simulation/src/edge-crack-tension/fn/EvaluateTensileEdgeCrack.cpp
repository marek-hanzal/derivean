#include "edge-crack-tension/fn/EvaluateTensileEdgeCrack.hpp"

#include "edge-crack-tension/constant/EdgeCrackTensionGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::simulation::edgeCrackTension {
namespace {

[[nodiscard]] double normalizedIntensity(double fraction) noexcept {
    double factor = 0.0;
    for (auto coefficient = tensileGeometryCoefficients.rbegin(); coefficient != tensileGeometryCoefficients.rend(); ++coefficient)
        factor = factor * fraction + *coefficient;
    return std::sqrt(fraction) * factor;
}

[[nodiscard]] std::optional<double> criticalFraction(double intensityScale, double toughness) noexcept {
    if (intensityScale * normalizedIntensity(maximumCalibratedCrackDepthFraction) < toughness) return std::nullopt;

    // x*Y(x)^2 increases throughout this tensile fit interval.
    double lower = 0.0;
    double upper = maximumCalibratedCrackDepthFraction;
    for (int step = 0; step < std::numeric_limits<double>::digits + 1; ++step) {
        const double middle = std::midpoint(lower, upper);
        if (middle == lower || middle == upper) break;
        if (intensityScale * normalizedIntensity(middle) >= toughness) upper = middle;
        else lower = middle;
    }
    return upper;
}

[[nodiscard]] double integratedIntensitySquared(double start, double end) noexcept {
    constexpr auto antiderivative = [] {
        std::array<double, 2 * tensileGeometryCoefficients.size() + 1> coefficients{};
        for (std::size_t first = 0; first < tensileGeometryCoefficients.size(); ++first) {
            for (std::size_t second = 0; second < tensileGeometryCoefficients.size(); ++second) {
                const std::size_t power = first + second + 2;
                coefficients[power] += tensileGeometryCoefficients[first] * tensileGeometryCoefficients[second] /
                    static_cast<double>(power);
            }
        }
        return coefficients;
    }();
    // Horner's divided difference avoids subtracting two nearly equal antiderivative values.
    double differenceQuotient = 0.0;
    double valueAtStart = 0.0;
    for (auto coefficient = antiderivative.rbegin(); coefficient != antiderivative.rend(); ++coefficient) {
        differenceQuotient = differenceQuotient * end + valueAtStart;
        valueAtStart = valueAtStart * start + *coefficient;
    }
    return (end - start) * differenceQuotient;
}

} // namespace

std::optional<TensileEdgeCrackResponse> evaluateTensileEdgeCrack(
    const TensileEdgeCrackSpecimen& specimen, double axialForceNewtons) noexcept {
    const auto positiveFinite = [](double value) { return value > 0.0 && std::isfinite(value); };
    const double area = specimen.thicknessMeters * specimen.frontWidthMeters;
    if (!positiveFinite(specimen.thicknessMeters) || !positiveFinite(specimen.frontWidthMeters) ||
        !positiveFinite(area) || !positiveFinite(specimen.toughnessPascalRootMeters) ||
        !positiveFinite(specimen.planeStrainModulusPascals) || !std::isfinite(axialForceNewtons) ||
        !(specimen.startingDepthFraction > 0.0 && specimen.startingDepthFraction <= maximumCalibratedCrackDepthFraction))
        return std::nullopt;

    const double tensileStress = std::max(0.0, axialForceNewtons) / area;
    const double intensityScale = tensileStress * std::sqrt(std::numbers::pi * specimen.thicknessMeters);
    if (!std::isfinite(intensityScale * normalizedIntensity(maximumCalibratedCrackDepthFraction))) return std::nullopt;

    const double startDepth = specimen.startingDepthFraction * specimen.thicknessMeters;
    TensileEdgeCrackResponse result{
        .initialDepthMeters = startDepth,
        .finalDepthMeters = startDepth,
        .initialIntensityPascalRootMeters = intensityScale * normalizedIntensity(specimen.startingDepthFraction),
        .criticalDepthMeters = std::nullopt,
    };
    if (const auto fraction = criticalFraction(intensityScale, specimen.toughnessPascalRootMeters))
        result.criticalDepthMeters = *fraction * specimen.thicknessMeters;
    if (result.initialIntensityPascalRootMeters < specimen.toughnessPascalRootMeters ||
        specimen.startingDepthFraction == maximumCalibratedCrackDepthFraction) return result;

    // Once the tip meets toughness at fixed tension, the increasing K keeps it driven up to the fit boundary.
    const double end = maximumCalibratedCrackDepthFraction;
    result.finalDepthMeters = end * specimen.thicknessMeters;
    const double release = ((intensityScale / specimen.planeStrainModulusPascals) * intensityScale) *
        (area * integratedIntensitySquared(specimen.startingDepthFraction, end));
    const double fracture = ((specimen.toughnessPascalRootMeters / specimen.planeStrainModulusPascals) *
        specimen.toughnessPascalRootMeters) * (area * (end - specimen.startingDepthFraction));
    const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * std::max(release, fracture);
    if (!std::isfinite(2.0 * release) || !std::isfinite(fracture) || release + tolerance < fracture) return std::nullopt;

    // At fixed force, half the actuator work increases elastic storage and half drives fracture.
    result.externalWorkJoules = 2.0 * release;
    result.elasticEnergyIncreaseJoules = release;
    result.fractureWorkJoules = std::min(fracture, release);
    result.excessReleaseJoules = release - result.fractureWorkJoules;
    return result;
}

} // namespace derivean::simulation::edgeCrackTension
