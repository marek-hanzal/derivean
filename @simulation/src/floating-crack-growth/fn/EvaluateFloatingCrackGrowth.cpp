#include "floating-crack-growth/fn/EvaluateFloatingCrackGrowth.hpp"

#include "edge-crack-bending/constant/EdgeCrackBendingRange.hpp"
#include "edge-crack-bending/fn/CrackedBendingStiffnessScale.hpp"
#include "edge-crack-bending/fn/EdgeCrackBendingGeometry.hpp"
#include "floating-elastic-strip/fn/EvaluateFloatingElasticStrip.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::simulation::floatingCrackGrowth {
namespace {

using floatingElasticStrip::FloatingElasticStripResponse;

[[nodiscard]] double storedEnergyJoules(const FloatingElasticStripResponse& state) noexcept {
    return state.bendingEnergyJoules + state.buoyancyEnergyJoules;
}

void measureCrackGrowth(FloatingCrackGrowthResult& result, const FloatingElasticStripResponse& initial,
    const FloatingElasticStripResponse& final, std::span<const double> pressures, double areaSquareMeters,
    double widthMeters, double fractureEnergyJoulesPerSquareMeter) noexcept {
    for (std::size_t cell = 0; cell < pressures.size(); ++cell) {
        result.waveWorkJoules += pressures[cell] * areaSquareMeters * (final.deflectionsMeters[cell] - initial.deflectionsMeters[cell]);
    }
    for (std::size_t sample = 0; sample < result.upperStressChangePascals.size(); ++sample) {
        result.upperStressChangePascals[sample] = final.upperBendingStressPascals[sample] - initial.upperBendingStressPascals[sample];
    }
    result.storedEnergyChangeJoules = storedEnergyJoules(final) - storedEnergyJoules(initial);
    result.fractureWorkJoules = fractureEnergyJoulesPerSquareMeter * widthMeters * (result.finalDepthMeters - result.initialDepthMeters);
    const double excess = result.waveWorkJoules - result.storedEnergyChangeJoules - result.fractureWorkJoules;
    result.excessReleaseJoules = std::max(0.0, excess);
    result.energyResidualJoules = excess - result.excessReleaseJoules;
}

} // namespace

std::optional<FloatingCrackGrowthResult> evaluateFloatingCrackGrowth(
    const floatingElasticStrip::FloatingElasticStripGeometry& geometry, std::span<const double> thicknessesMeters,
    std::span<const double> appliedPressuresPascals, const FloatingCrackSpecimen& specimen,
    std::span<const double> fixedBendingStiffnessScales) {
    using namespace edgeCrackBending;
    using Status = FloatingCrackGrowthResult::Status;
    const std::size_t count = thicknessesMeters.size();
    if (count < 3 || specimen.cell == 0 || specimen.cell >= count - 1 ||
        (!fixedBendingStiffnessScales.empty() && fixedBendingStiffnessScales.size() != count) ||
        !(specimen.startingDepthFraction > 0.0 && specimen.startingDepthFraction < maximumCalibratedCrackDepthFraction) ||
        !std::isfinite(specimen.toughnessPascalRootMeters) || specimen.toughnessPascalRootMeters <= 0.0) return std::nullopt;

    const double thicknessMeters = thicknessesMeters[specimen.cell];
    const std::size_t sample = specimen.cell - 1;
    std::vector<double> stiffnessScales(count, 1.0);
    if (!fixedBendingStiffnessScales.empty()) {
        std::ranges::copy(fixedBendingStiffnessScales, stiffnessScales.begin());
    }
    const auto solveAtDepth = [&](double depthFraction) {
        stiffnessScales[specimen.cell] = crackedBendingStiffnessScale(depthFraction, thicknessMeters, geometry.cellLengthMeters);
        return evaluateFloatingElasticStrip(geometry, thicknessesMeters, appliedPressuresPascals, stiffnessScales);
    };
    const auto initial = solveAtDepth(specimen.startingDepthFraction);
    if (!initial) return std::nullopt;

    const double openingTension = std::max(0.0, initial->upperBendingStressPascals[sample]);
    const double initialIntensity = bendingStressIntensityPascalRootMeters(openingTension, thicknessMeters, specimen.startingDepthFraction);
    const double activeStiffnessScale = openingTension > 0.0 ? stiffnessScales[specimen.cell] : 1.0;
    FloatingCrackGrowthResult result{
        .status = openingTension > 0.0 ? Status::BelowThreshold : Status::NoOpeningLoad,
        .initialDepthMeters = specimen.startingDepthFraction * thicknessMeters,
        .finalDepthMeters = specimen.startingDepthFraction * thicknessMeters,
        .initialIntensityPascalRootMeters = initialIntensity,
        .finalIntensityPascalRootMeters = initialIntensity,
        .initialStiffnessScale = activeStiffnessScale,
        .finalStiffnessScale = activeStiffnessScale,
        .upperStressChangePascals = std::vector<double>(count - 2),
    };
    if (!std::isfinite(initialIntensity)) return std::nullopt;
    if (initialIntensity < specimen.toughnessPascalRootMeters) return result;

    // Keep the 32-bin upper step bound and halve near threshold. Bound work for a stalled tip.
    constexpr int maximumAttempts = 128;
    const double maximumStep = (maximumCalibratedCrackDepthFraction - specimen.startingDepthFraction) / 32.0;
    const double minimumStep = maximumStep / 1024.0;
    double step = maximumStep;
    auto final = *initial;
    double acceptedDepthFraction = specimen.startingDepthFraction;
    result.status = Status::IncrementLimited;
    for (int attempt = 0; attempt < maximumAttempts; ++attempt) {
        const double remaining = maximumCalibratedCrackDepthFraction - acceptedDepthFraction;
        const double proposedDepthFraction = remaining <= step + 4.0 * std::numeric_limits<double>::epsilon()
            ? maximumCalibratedCrackDepthFraction : acceptedDepthFraction + step;
        if (proposedDepthFraction <= acceptedDepthFraction) break;
        auto proposed = solveAtDepth(proposedDepthFraction);
        if (!proposed) return std::nullopt;

        // At fixed pressure the magnitude of the single-section moment decreases as its compliance grows.
        // The pure-bending intensity factor increases with depth. Use the smallest of each over this increment.
        const double finalTension = proposed->upperBendingStressPascals[sample];
        const double lowerIntensityBound = bendingStressIntensityPascalRootMeters(finalTension, thicknessMeters, acceptedDepthFraction);
        if (lowerIntensityBound < specimen.toughnessPascalRootMeters) {
            step = 0.5 * (proposedDepthFraction - acceptedDepthFraction);
            if (step < minimumStep) break;
            continue;
        }

        acceptedDepthFraction = proposedDepthFraction;
        final = std::move(*proposed);
        result.finalDepthMeters = acceptedDepthFraction * thicknessMeters;
        result.finalStiffnessScale = stiffnessScales[specimen.cell];
        result.finalIntensityPascalRootMeters = bendingStressIntensityPascalRootMeters(finalTension, thicknessMeters, acceptedDepthFraction);
        if (proposedDepthFraction == maximumCalibratedCrackDepthFraction) {
            result.status = Status::AtFitLimit;
            break;
        }
        step = std::min(maximumStep, 2.0 * step);
    }

    const double cylindricalModulus = geometry.youngModulusPascals / (1.0 - geometry.poissonRatio * geometry.poissonRatio);
    const double fractureEnergyJoulesPerSquareMeter = (specimen.toughnessPascalRootMeters / cylindricalModulus) * specimen.toughnessPascalRootMeters;
    measureCrackGrowth(result, *initial, final, appliedPressuresPascals, geometry.widthMeters * geometry.cellLengthMeters,
        geometry.widthMeters, fractureEnergyJoulesPerSquareMeter);
    // Subtracting the stored energies loses precision on the scale of the whole elastic and buoyancy inventory.
    const double roundoffJoules = 128.0 * std::numeric_limits<double>::epsilon() *
        std::max(storedEnergyJoules(*initial), storedEnergyJoules(final));
    const double equilibriumResidualJoules = result.waveWorkJoules - 2.0 * result.storedEnergyChangeJoules;
    if (!std::isfinite(result.energyResidualJoules) || std::abs(result.energyResidualJoules) > roundoffJoules ||
        !std::isfinite(equilibriumResidualJoules) || std::abs(equilibriumResidualJoules) > roundoffJoules ||
        !std::isfinite(result.finalIntensityPascalRootMeters)) return std::nullopt;
    return result;
}

} // namespace derivean::simulation::floatingCrackGrowth
