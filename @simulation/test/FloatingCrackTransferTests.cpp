#include "edge-crack-bending/fn/CrackedBendingStiffnessScale.hpp"
#include "floating-crack-growth/fn/EvaluateFloatingCrackGrowth.hpp"
#include "floating-crack-transfer/fn/EvaluateFloatingCrackTransfer.hpp"
#include "floating-elastic-strip/fn/EvaluateFloatingElasticStrip.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using floatingCrackGrowth::FloatingCrackSpecimen;
using floatingCrackGrowth::evaluateFloatingCrackGrowth;
using floatingCrackTransfer::evaluateFloatingCrackTransfer;
using floatingCrackTransfer::FloatingCrackTransferResult;
using Status = FloatingCrackTransferResult::Status;
constexpr floatingElasticStrip::FloatingElasticStripGeometry geometry{
    3.0, 8.0, silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin,
    silicateElasticity::forsteritePoissonRatioAt1200Kelvin,
    thermalSphere::referenceThermalSphere.densityKilogramsPerCubicMeter * postImpact::surfaceGravityMetersPerSecondSquared,
};
// Freeze the 600-second raised-band snapshot so the test exercises the narrow threshold crossing directly.
constexpr std::array westThicknesses{0.007880810803918, 0.007883392870338, 0.007882342622999, 0.007875507547411,
    0.007878079271114, 0.007888991302531, 0.007890668605177, 0.007884034603572};
constexpr std::array westPressures{-2765.1690058, -1084.54330105, 833.91156143, 1882.13060676,
    1807.83876857, 421.57409941, -509.47909498, -586.26363434};

[[nodiscard]] constexpr std::array<double, 16> mirrorSnapshot(std::array<double, 8> west) noexcept {
    std::array<double, 16> result{};
    for (std::size_t cell = 0; cell < west.size(); ++cell) {
        result[cell] = west[cell];
        result[result.size() - 1 - cell] = west[cell];
    }
    return result;
}

constexpr auto thicknesses = mirrorSnapshot(westThicknesses);
constexpr auto pressures = mirrorSnapshot(westPressures);
constexpr FloatingCrackSpecimen firstFlaw{11, 0.3, 0.3e6};
constexpr FloatingCrackSpecimen secondFlaw{13, 0.412643237081695, 0.3e6};

[[nodiscard]] bool closesCombinedWork(const FloatingCrackTransferResult& transfer, std::array<double, 16> initialScales) {
    const auto initial = evaluateFloatingElasticStrip(geometry, thicknesses, pressures, initialScales);
    auto finalScales = initialScales;
    finalScales[firstFlaw.cell] = transfer.firstGrowth->finalStiffnessScale;
    finalScales[secondFlaw.cell] = transfer.secondGrowth->finalStiffnessScale;
    const auto final = evaluateFloatingElasticStrip(geometry, thicknesses, pressures, finalScales);
    if (!initial || !final) return false;
    double work = 0.0;
    for (std::size_t cell = 0; cell < pressures.size(); ++cell) {
        work += geometry.widthMeters * geometry.cellLengthMeters * pressures[cell] *
            (final->deflectionsMeters[cell] - initial->deflectionsMeters[cell]);
    }
    const double stored = final->bendingEnergyJoules + final->buoyancyEnergyJoules -
        initial->bendingEnergyJoules - initial->buoyancyEnergyJoules;
    const auto& first = *transfer.firstGrowth;
    const auto& second = *transfer.secondGrowth;
    return std::abs(work - first.waveWorkJoules - second.waveWorkJoules) < 1.0e-9 &&
        std::abs(work - stored - first.fractureWorkJoules - second.fractureWorkJoules -
            first.excessReleaseJoules - second.excessReleaseJoules) < 1.0e-9;
}

[[nodiscard]] bool crossesThresholdOnlyAfterFirstGrowth() {
    std::array<double, 16> heldScales{};
    heldScales.fill(1.0);
    for (const auto& flaw : {firstFlaw, secondFlaw}) {
        heldScales[flaw.cell] = edgeCrackBending::crackedBendingStiffnessScale(
            flaw.startingDepthFraction, thicknesses[flaw.cell], geometry.cellLengthMeters);
    }
    const auto control = evaluateFloatingCrackGrowth(geometry, thicknesses, pressures, secondFlaw, heldScales);
    const auto transfer = evaluateFloatingCrackTransfer(geometry, thicknesses, pressures, firstFlaw, secondFlaw);
    if (!control || !transfer || transfer->status != Status::Triggered || !transfer->firstGrowth || !transfer->secondGrowth) return false;
    const auto& grown = *transfer->secondGrowth;
    return control->finalDepthMeters == control->initialDepthMeters && control->fractureWorkJoules == 0.0 &&
        control->initialIntensityPascalRootMeters == transfer->secondIntensityWithFirstHeldPascalRootMeters &&
        std::abs(control->initialIntensityPascalRootMeters - 299'990.90) < 0.1 &&
        std::abs(grown.initialIntensityPascalRootMeters - 300'009.10) < 0.1 &&
        grown.status == floatingCrackGrowth::FloatingCrackGrowthResult::Status::AtFitLimit &&
        grown.finalDepthMeters > grown.initialDepthMeters && grown.fractureWorkJoules > 0.0 &&
        closesCombinedWork(*transfer, heldScales);
}

[[nodiscard]] bool distinguishesDifferentStartingConditions() {
    auto shallower = secondFlaw;
    shallower.startingDepthFraction = 0.40;
    auto deeper = secondFlaw;
    deeper.startingDepthFraction = 0.42;
    const auto below = evaluateFloatingCrackTransfer(geometry, thicknesses, pressures, firstFlaw, shallower);
    const auto already = evaluateFloatingCrackTransfer(geometry, thicknesses, pressures, firstFlaw, deeper);
    const auto unloaded = evaluateFloatingCrackTransfer(geometry, thicknesses, std::array<double, 16>{}, firstFlaw, secondFlaw);
    return below && below->status == Status::BelowThreshold && below->secondGrowth && below->secondGrowth->fractureWorkJoules == 0.0 &&
        already && already->status == Status::AlreadyAtThreshold &&
        unloaded && unloaded->status == Status::BothFacesRequireTension && !unloaded->secondGrowth &&
        !evaluateFloatingCrackTransfer(geometry, thicknesses, pressures, firstFlaw, firstFlaw);
}

} // namespace

int runFloatingCrackTransferTests() {
    const bool transfers = crossesThresholdOnlyAfterFirstGrowth();
    const bool controls = distinguishesDifferentStartingConditions();
    std::printf("[floating crack transfer] threshold and combined work=%d, controls=%d\n", transfers, controls);
    return !(transfers && controls);
}

} // namespace derivean::simulation::test
