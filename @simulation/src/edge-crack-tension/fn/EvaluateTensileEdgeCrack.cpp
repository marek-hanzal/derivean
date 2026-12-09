#include "edge-crack-tension/fn/EvaluateTensileEdgeCrack.hpp"

#include "edge-crack-tension/constant/EdgeCrackTensionGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::simulation::edgeCrackTension {
namespace {

[[nodiscard]] bool positiveFinite(double value) noexcept {
    return value > 0.0 && std::isfinite(value);
}

[[nodiscard]] bool validSpecimen(const TensileEdgeCrackSpecimen& specimen, double area) noexcept {
    return positiveFinite(specimen.thicknessMeters) && positiveFinite(specimen.frontWidthMeters) &&
        positiveFinite(area) && positiveFinite(specimen.toughnessPascalRootMeters) &&
        positiveFinite(specimen.planeStrainModulusPascals) &&
        specimen.startingDepthFraction > 0.0 && specimen.startingDepthFraction <= maximumCalibratedCrackDepthFraction;
}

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

// Bower §9.4.4. Integrate dC/da = 2 b (K/F)^2 / E' using the finite-width tensile geometry.
[[nodiscard]] double edgeCrackComplianceScale(double frontWidthMeters, double planeStrainModulusPascals) noexcept {
    return (2.0 * std::numbers::pi / planeStrainModulusPascals) / frontWidthMeters;
}

} // namespace

std::optional<double> measureTensileEdgeCrackComplianceMetersPerNewton(
    double frontWidthMeters, double planeStrainModulusPascals, double depthFraction) noexcept {
    if (!positiveFinite(frontWidthMeters) || !positiveFinite(planeStrainModulusPascals) ||
        !(depthFraction >= 0.0 && depthFraction <= maximumCalibratedCrackDepthFraction)) return std::nullopt;
    if (depthFraction == 0.0) return 0.0;
    const double compliance = edgeCrackComplianceScale(frontWidthMeters, planeStrainModulusPascals) *
        integratedIntensitySquared(0.0, depthFraction);
    if (!std::isfinite(compliance)) return std::nullopt;
    return compliance;
}

std::optional<TensileEdgeCrackResponse> evaluateTensileEdgeCrack(
    const TensileEdgeCrackSpecimen& specimen, double axialForceNewtons) noexcept {
    const double area = specimen.thicknessMeters * specimen.frontWidthMeters;
    if (!validSpecimen(specimen, area) || !std::isfinite(axialForceNewtons)) return std::nullopt;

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

std::optional<RestrainedTensileEdgeCrackResponse> evaluateRestrainedTensileEdgeCrack(
    const TensileEdgeCrackSpecimen& specimen, double uncrackedAxialForceNewtons,
    double uncrackedFrameComplianceMetersPerNewton) noexcept {
    using Status = RestrainedTensileEdgeCrackResponse::Status;
    const double area = specimen.thicknessMeters * specimen.frontWidthMeters;
    if (!validSpecimen(specimen, area) || !std::isfinite(uncrackedAxialForceNewtons) ||
        !positiveFinite(uncrackedFrameComplianceMetersPerNewton)) return std::nullopt;

    const double complianceScale = edgeCrackComplianceScale(specimen.frontWidthMeters, specimen.planeStrainModulusPascals);
    const double openingForce = std::max(0.0, uncrackedAxialForceNewtons);
    const double intensityPerNewton = std::sqrt(std::numbers::pi * specimen.thicknessMeters) / area;
    const auto frameComplianceAt = [&](double depthFraction) {
        return uncrackedFrameComplianceMetersPerNewton + complianceScale * integratedIntensitySquared(0.0, depthFraction);
    };
    const auto forceAt = [&](double depthFraction) {
        return openingForce * (uncrackedFrameComplianceMetersPerNewton / frameComplianceAt(depthFraction));
    };
    const auto intensityAt = [&](double depthFraction) {
        return forceAt(depthFraction) * intensityPerNewton * normalizedIntensity(depthFraction);
    };
    const double cap = maximumCalibratedCrackDepthFraction;
    if (!positiveFinite(frameComplianceAt(cap)) || !positiveFinite(intensityPerNewton)) return std::nullopt;

    const double start = specimen.startingDepthFraction;
    const double startDepth = start * specimen.thicknessMeters;
    const double initialIntensity = intensityAt(start);
    const double capIntensity = intensityAt(cap);
    if (!std::isfinite(initialIntensity) || !std::isfinite(capIntensity)) return std::nullopt;
    RestrainedTensileEdgeCrackResponse result{Status::Held, startDepth, startDepth, start, initialIntensity,
        initialIntensity, forceAt(start)};
    if (initialIntensity < specimen.toughnessPascalRootMeters) return result;

    // K at fixed ends can have a maximum, but no intervening minimum for this fit. If
    // both endpoints are driven the whole interval is driven. See the fit proof in architecture.md.
    double end = cap;
    result.status = Status::FitLimit;
    if (capIntensity < specimen.toughnessPascalRootMeters) {
        double lower = start;
        double upper = cap;
        for (int step = 0; step < std::numeric_limits<double>::digits + 1; ++step) {
            const double middle = std::midpoint(lower, upper);
            if (middle == lower || middle == upper) break;
            if (intensityAt(middle) >= specimen.toughnessPascalRootMeters) lower = middle;
            else upper = middle;
        }
        end = lower;
        result.status = end > start ? Status::Arrested : Status::Held;
    }

    const double complianceIncrease = complianceScale * integratedIntensitySquared(start, end);
    const double finalForce = forceAt(end);
    result.finalDepthMeters = end * specimen.thicknessMeters;
    result.finalDepthFraction = end;
    result.finalIntensityPascalRootMeters = intensityAt(end);
    result.forceDropNewtons = result.initialOpeningForceNewtons * (complianceIncrease / frameComplianceAt(end));
    // Fixed ends do no work. Use the exact stored-energy difference without subtracting nearly equal energies.
    const double release = (0.5 * (finalForce * complianceIncrease)) * result.initialOpeningForceNewtons;
    const double fracture = ((specimen.toughnessPascalRootMeters / specimen.planeStrainModulusPascals) *
        specimen.toughnessPascalRootMeters) * (area * (end - start));
    const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * std::max(release, fracture);
    if (!std::isfinite(release) || !std::isfinite(fracture) || release + tolerance < fracture) return std::nullopt;
    result.elasticEnergyReleasedJoules = release;
    result.fractureWorkJoules = std::min(fracture, release);
    result.excessReleaseJoules = release - result.fractureWorkJoules;
    return result;
}

} // namespace derivean::simulation::edgeCrackTension
