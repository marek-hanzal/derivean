#include "floating-crack-transfer/fn/EvaluateFloatingCrackTransfer.hpp"

#include "edge-crack-bending/constant/EdgeCrackBendingRange.hpp"
#include "edge-crack-bending/fn/CrackedBendingStiffnessScale.hpp"
#include "edge-crack-bending/fn/EdgeCrackBendingGeometry.hpp"
#include "floating-crack-growth/fn/EvaluateFloatingCrackGrowth.hpp"
#include "floating-elastic-strip/fn/EvaluateFloatingElasticStrip.hpp"

#include <cmath>
#include <utility>
#include <vector>

namespace derivean::simulation::floatingCrackTransfer {
namespace {

using floatingCrackGrowth::FloatingCrackSpecimen;
using Status = FloatingCrackTransferResult::Status;

[[nodiscard]] bool validFlaw(const FloatingCrackSpecimen& flaw, std::size_t count) noexcept {
    return flaw.cell > 0 && flaw.cell < count - 1 && flaw.startingDepthFraction > 0.0 &&
        flaw.startingDepthFraction < edgeCrackBending::maximumCalibratedCrackDepthFraction &&
        std::isfinite(flaw.toughnessPascalRootMeters) && flaw.toughnessPascalRootMeters > 0.0;
}

[[nodiscard]] Status describeTransfer(double heldIntensity, double toughness,
    const floatingCrackGrowth::FloatingCrackGrowthResult& secondGrowth) noexcept {
    if (heldIntensity >= toughness) return Status::AlreadyAtThreshold;
    if (secondGrowth.finalDepthMeters > secondGrowth.initialDepthMeters) return Status::Triggered;
    if (secondGrowth.initialIntensityPascalRootMeters >= toughness) return Status::GrowthUnresolved;
    return Status::BelowThreshold;
}

} // namespace

std::optional<FloatingCrackTransferResult> evaluateFloatingCrackTransfer(
    const floatingElasticStrip::FloatingElasticStripGeometry& geometry, std::span<const double> thicknessesMeters,
    std::span<const double> appliedPressuresPascals, const FloatingCrackSpecimen& firstFlaw, const FloatingCrackSpecimen& secondFlaw) {
    using namespace edgeCrackBending;
    using floatingCrackGrowth::evaluateFloatingCrackGrowth;
    using floatingElasticStrip::evaluateFloatingElasticStrip;

    const std::size_t count = thicknessesMeters.size();
    if (count < 3 || !validFlaw(firstFlaw, count) || !validFlaw(secondFlaw, count) || firstFlaw.cell == secondFlaw.cell) {
        return std::nullopt;
    }
    const std::size_t firstSample = firstFlaw.cell - 1;
    const std::size_t secondSample = secondFlaw.cell - 1;
    const double secondThickness = thicknessesMeters[secondFlaw.cell];
    std::vector<double> stiffnessScales(count, 1.0);
    for (const auto& flaw : {firstFlaw, secondFlaw}) {
        stiffnessScales[flaw.cell] = crackedBendingStiffnessScale(
            flaw.startingDepthFraction, thicknessesMeters[flaw.cell], geometry.cellLengthMeters);
    }
    const auto bothHeld = evaluateFloatingElasticStrip(geometry, thicknessesMeters, appliedPressuresPascals, stiffnessScales);
    if (!bothHeld) return std::nullopt;

    const double heldFirstStress = bothHeld->upperBendingStressPascals[firstSample];
    const double heldSecondStress = bothHeld->upperBendingStressPascals[secondSample];
    if (heldFirstStress <= 0.0 || heldSecondStress <= 0.0) return FloatingCrackTransferResult{};

    const double heldIntensity = bendingStressIntensityPascalRootMeters(heldSecondStress, secondThickness, secondFlaw.startingDepthFraction);
    if (!std::isfinite(heldIntensity)) return std::nullopt;

    auto first = evaluateFloatingCrackGrowth(geometry, thicknessesMeters, appliedPressuresPascals, firstFlaw, stiffnessScales);
    if (!first) return std::nullopt;
    if (heldSecondStress + first->upperStressChangePascals[secondSample] <= 0.0) return FloatingCrackTransferResult{};

    stiffnessScales[firstFlaw.cell] = first->finalStiffnessScale;
    auto second = evaluateFloatingCrackGrowth(geometry, thicknessesMeters, appliedPressuresPascals, secondFlaw, stiffnessScales);
    if (!second) return std::nullopt;
    if (heldFirstStress + first->upperStressChangePascals[firstSample] + second->upperStressChangePascals[firstSample] <= 0.0) {
        return FloatingCrackTransferResult{};
    }

    return FloatingCrackTransferResult{
        .status = describeTransfer(heldIntensity, secondFlaw.toughnessPascalRootMeters, *second),
        .secondIntensityWithFirstHeldPascalRootMeters = heldIntensity,
        .firstGrowth = std::move(first),
        .secondGrowth = std::move(second),
    };
}

} // namespace derivean::simulation::floatingCrackTransfer
