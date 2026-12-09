#include "post-impact-patch-heat/fn/SolvePatchFaceHeat.hpp"
#include "phase-change/constant/DryPeridotitePhaseChange.hpp"
#include "post-impact-lid-bond/fn/EvaluatePostImpactLidBond.hpp"
#include "post-impact-relief/constant/PostImpactPhaseDensity.hpp"
#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"
#include "post-impact-relief/fn/MeasurePostImpactVolumeChange.hpp"
#include "post-impact-surface-patch/constant/PostImpactColumnWidth.hpp"
#include "post-impact-surface-patch/fn/EvaluatePostImpactPatch.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "silicate-elasticity/constant/ForsteriteThermalExpansion.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {

using namespace postImpact;

[[nodiscard]] bool verifyImplicitFaceHeat() noexcept {
    // At the end of one step, differences of 30 K and 10 K with a face
    // impulse of 2 J/(m² K) give transfers of 60 and 20 J/m².
    // Back out the initial temperatures using distinct capacities for each column.
    const std::array<mixtureCooling::MixtureEquilibrium, 3> initial{{
        {310.0 + 240.0 / 10.0, 0.0, 1.0 / 10.0},
        {280.0 - 20.0 / 8.0, 0.0, 1.0 / 8.0},
        {270.0 - 40.0 / 12.0, 0.0, 1.0 / 12.0}
    }};
    const auto faceHeat = solvePatchFaceHeat(initial, {}, 2.0);
    return std::abs(faceHeat.centerToSideJoulesPerSquareMeter - 60.0) < 1e-12 &&
        std::abs(faceHeat.sideToCornerJoulesPerSquareMeter - 20.0) < 1e-12;
}

[[nodiscard]] bool closesColumnLedgers(const PostImpactPatchReadings& patch) noexcept {
    const auto netLoss = [](const PostImpactColumnReadings& column) {
        return column.storedEnergyLossJoulesPerSquareMeter - column.radiatedEnergyJoulesPerSquareMeter;
    };
    const double centerToNeighbors = patch.centerToNeighborsJoulesPerSquareMeter;
    const double sidesToCorners = patch.sidesToCornersJoulesPerSquareMeter;
    const double centerResidual = netLoss(patch.columns[postImpactPatchCenterIndex]) - centerToNeighbors;
    const double sideResidual = netLoss(patch.columns[postImpactPatchSideIndex]) - (sidesToCorners - centerToNeighbors) / 4.0;
    const double cornerResidual = netLoss(patch.columns[postImpactPatchCornerIndex]) + sidesToCorners / 4.0;
    double radiated = 0.0;
    for (const auto& column : patch.columns) radiated += column.radiatedEnergyJoulesPerSquareMeter;
    return std::abs(centerResidual) + 4.0 * (std::abs(sideResidual) + std::abs(cornerResidual)) < 1e-10 * radiated &&
        std::abs(patch.energyResidualJoulesPerSquareMeter) < 1e-10 * radiated;
}

[[nodiscard]] bool verifiesSolidCoolingVolume() noexcept {
    // A linear 300 K surface deficit through a deliberately deep column exercises the radial weighting.
    constexpr double depth = 500000.0;
    constexpr double solidus = phaseChange::dryPeridotitePhaseChange.solidusKelvin;
    std::array<mixtureRadialCooling::MixtureCoolingShell, 3> shells{};
    shells[0].midpointDepthMeters = depth / 2.0;
    shells[0].equilibrium.temperatureKelvin = solidus - 150.0;
    shells[1].midpointDepthMeters = depth;
    shells[1].equilibrium.temperatureKelvin = solidus;
    shells[2].midpointDepthMeters = 1.5 * depth;
    shells[2].equilibrium.temperatureKelvin = solidus + 150.0;
    const auto volume = measurePostImpactLidVolumeChange(shells, solidus - 300.0, depth);
    const auto molten = measurePostImpactLidVolumeChange(shells, solidus + 300.0, 0.0);
    const double ratio = depth / surfaceRadiusMeters;
    const double referenceVolume = depth * (1.0 - ratio + ratio * ratio / 3.0);
    const double mass = mantleDensityKilogramsPerCubicMeter * referenceVolume;
    const double weightedDeficit = 300.0 * depth * (0.5 - ratio / 3.0 + ratio * ratio / 12.0);
    const double coefficient = silicateElasticity::forsteriteVolumetricThermalExpansionPerKelvinAt1200Kelvin;
    const double remainingVolume = mass / mantleSolidDensityKilogramsPerCubicMeter *
        (1.0 - coefficient * weightedDeficit / referenceVolume);
    return std::abs(volume.totalCubicMetersPerSquareMeter - (remainingVolume - referenceVolume)) < 1e-9 &&
        volume.solidCoolingCubicMetersPerSquareMeter < 0.0 &&
        molten.totalCubicMetersPerSquareMeter == 0.0 && molten.solidCoolingCubicMetersPerSquareMeter == 0.0;
}

[[nodiscard]] bool verifiesLidBondOpening(LidBondGeometry geometry) noexcept {
    constexpr double strain = 0.001;
    constexpr double traction = strain * silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin;
    const double opening = measurePostImpactLidBondOpeningMeters(true, geometry, traction);
    return std::abs(opening - strain * geometry.centerSpacingMeters) < 1e-15 &&
        measurePostImpactLidBondOpeningMeters(true, geometry, -traction) == 0.0 &&
        measurePostImpactLidBondOpeningMeters(false, geometry, traction) == 0.0;
}

} // namespace

int runPostImpactSurfacePatchTests() {
    using namespace postImpact;
    constexpr LidBondGeometry geometry{0.125, 0.0625};
    constexpr double hundredDays = 100.0 * 86400.0;
    constexpr double thousandYears = 1000.0 * 365.25 * 86400.0;
    const auto start = evaluatePostImpactPatch(0.0, MantleConvection::Disabled, coolingSamplesPerDoubling, geometry);
    constexpr double oneDay = 86400.0;
    const auto early = evaluatePostImpactPatch(oneDay, MantleConvection::Disabled, coolingSamplesPerDoubling, geometry);
    const auto checkpoint = evaluatePostImpactPatch(10.0 * oneDay, MantleConvection::Disabled, coolingSamplesPerDoubling, geometry);
    const auto symmetric = evaluatePostImpactPatch(hundredDays, MantleConvection::Enabled, coolingSamplesPerDoubling, geometry);
    const auto radial = evaluatePostImpactCooling(hundredDays);
    const auto began = std::chrono::steady_clock::now();
    const auto asymmetric = evaluatePostImpactPatch(hundredDays, MantleConvection::Disabled, coolingSamplesPerDoubling, geometry);
    const double measuredMilliseconds = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - began).count();
    const auto refined = evaluatePostImpactPatch(hundredDays, MantleConvection::Disabled, 2U * coolingSamplesPerDoubling, geometry);
    const auto oldPatch = evaluatePostImpactPatch(thousandYears, MantleConvection::Disabled, coolingSamplesPerDoubling, geometry);
    const auto refinedOldPatch = evaluatePostImpactPatch(thousandYears, MantleConvection::Disabled, 2U * coolingSamplesPerDoubling);
    if (!start || !early || !checkpoint || !symmetric || !radial || !asymmetric || !refined || !oldPatch || !refinedOldPatch) {
        std::fprintf(stderr, "[post-impact-patch] Checkpoints evaluated: %d %d %d %d %d %d %d %d %d\n",
            bool(start), bool(early), bool(checkpoint), bool(symmetric), bool(radial), bool(asymmetric), bool(refined), bool(oldPatch), bool(refinedOldPatch));
        return 1;
    }
    const bool sameStart = std::all_of(start->columns.begin(), start->columns.end(), [](const auto& column) {
        return column.surfaceTemperatureKelvin == mantlePotentialTemperatureKelvin && column.volumeChangeCubicMetersPerSquareMeter == 0.0;
    });
    const bool uniform = symmetric->centerToNeighborsJoulesPerSquareMeter == 0.0 &&
        symmetric->sidesToCornersJoulesPerSquareMeter == 0.0 &&
        std::all_of(symmetric->columns.begin(), symmetric->columns.end(), [&](const auto& column) {
            return column.surfaceTemperatureKelvin == radial->surfaceTemperatureKelvin &&
                column.solidDepthMeters == radial->solidSurfaceDepthMeters &&
                column.volumeChangeCubicMetersPerSquareMeter == radial->volumeChangeCubicMetersPerSquareMeter;
        });
    const auto& center = asymmetric->columns[postImpactPatchCenterIndex];
    const auto& refinedCenter = refined->columns[postImpactPatchCenterIndex];
    const auto& oldCenter = oldPatch->columns[postImpactPatchCenterIndex];
    const auto& oldSide = oldPatch->columns[postImpactPatchSideIndex];
    const auto& oldCorner = oldPatch->columns[postImpactPatchCornerIndex];
    const bool symmetry = oldPatch->columns[1].surfaceTemperatureKelvin == oldPatch->columns[3].surfaceTemperatureKelvin &&
        oldPatch->columns[1].surfaceTemperatureKelvin == oldPatch->columns[5].surfaceTemperatureKelvin &&
        oldPatch->columns[1].surfaceTemperatureKelvin == oldPatch->columns[7].surfaceTemperatureKelvin &&
        oldPatch->columns[0].surfaceTemperatureKelvin == oldPatch->columns[2].surfaceTemperatureKelvin &&
        oldPatch->columns[0].surfaceTemperatureKelvin == oldPatch->columns[6].surfaceTemperatureKelvin &&
        oldPatch->columns[0].surfaceTemperatureKelvin == oldPatch->columns[8].surfaceTemperatureKelvin;
    const bool neighborResponse = oldCenter.surfaceTemperatureKelvin < oldSide.surfaceTemperatureKelvin &&
        oldSide.surfaceTemperatureKelvin != oldCorner.surfaceTemperatureKelvin &&
        oldPatch->centerToNeighborsJoulesPerSquareMeter != 0.0 && oldPatch->sidesToCornersJoulesPerSquareMeter != 0.0;
    const bool longConverges = std::equal(oldPatch->columns.begin(), oldPatch->columns.end(), refinedOldPatch->columns.begin(),
        [](const auto& coarse, const auto& fine) {
            return std::abs(coarse.surfaceTemperatureKelvin - fine.surfaceTemperatureKelvin) < 0.02 * fine.surfaceTemperatureKelvin;
        }) && std::abs(oldCenter.volumeChangeCubicMetersPerSquareMeter -
            refinedOldPatch->columns[postImpactPatchCenterIndex].volumeChangeCubicMetersPerSquareMeter) <
        0.02 * std::abs(refinedOldPatch->columns[postImpactPatchCenterIndex].volumeChangeCubicMetersPerSquareMeter);
    const bool converges = longConverges && std::abs(center.solidDepthMeters - refinedCenter.solidDepthMeters) < 0.05 * refinedCenter.solidDepthMeters &&
        std::abs(center.surfaceTemperatureKelvin - refinedCenter.surfaceTemperatureKelvin) < 0.02 * refinedCenter.surfaceTemperatureKelvin;
    constexpr double massKilograms = mantleDensityKilogramsPerCubicMeter;
    const double halfSolidChange = volumeChangeFromSolidificationCubicMeters(
        massKilograms, 0.5, mantleDensityKilogramsPerCubicMeter, mantleSolidDensityKilogramsPerCubicMeter);
    const double solidVolume = 0.5 + halfSolidChange;
    const bool conservedMass = std::abs(0.5 * mantleDensityKilogramsPerCubicMeter +
        solidVolume * mantleSolidDensityKilogramsPerCubicMeter - massKilograms) < 1e-10;
    const bool relief = center.volumeChangeCubicMetersPerSquareMeter < asymmetric->columns[postImpactPatchSideIndex].volumeChangeCubicMetersPerSquareMeter &&
        oldCenter.volumeChangeCubicMetersPerSquareMeter < oldSide.volumeChangeCubicMetersPerSquareMeter;
    const bool energy = closesColumnLedgers(*asymmetric) && closesColumnLedgers(*oldPatch) &&
        closesColumnLedgers(*refinedOldPatch);
    const bool analytic = verifyImplicitFaceHeat();
    const bool solidCoolingVolume = verifiesSolidCoolingVolume() &&
        center.solidCoolingVolumeChangeCubicMetersPerSquareMeter < 0.0 && oldCenter.solidCoolingVolumeChangeCubicMetersPerSquareMeter < 0.0;
    const bool passed = sameStart && uniform && symmetry && neighborResponse && converges && conservedMass && relief && energy && analytic &&
        solidCoolingVolume;
    std::printf("[post-impact-patch] analytic solid cooling volume and fixed mass: %s\n", solidCoolingVolume ? "PASS" : "FAIL");
    std::printf("[post-impact-patch] %s | start %d, uniform %d, symmetry %d, neighbors %d, refinement %d, mass %d, relief %d, energy %d, Fourier %d\n",
        passed ? "PASS" : "FAIL", sameStart, uniform, symmetry, neighborResponse, converges, conservedMass, relief, energy, analytic);
    std::printf("[post-impact-patch] %.1f m columns, 100 d center %.2f K / %.5f m solid (%.1f ms), refined %.2f K / %.5f m solid.\n",
        postImpactColumnWidthMeters, center.surfaceTemperatureKelvin, center.solidDepthMeters, measuredMilliseconds,
        refinedCenter.surfaceTemperatureKelvin, refinedCenter.solidDepthMeters);
    std::printf("[post-impact-patch] 1000 yr center / side / corner: %.2f / %.2f / %.2f K, %.5f / %.5f / %.5f m contraction; "
        "center to ring %.4e, side to corner %.4e, residual %.4e J/m².\n",
        oldCenter.surfaceTemperatureKelvin, oldSide.surfaceTemperatureKelvin, oldCorner.surfaceTemperatureKelvin,
        oldCenter.volumeChangeCubicMetersPerSquareMeter, oldSide.volumeChangeCubicMetersPerSquareMeter,
        oldCorner.volumeChangeCubicMetersPerSquareMeter, oldPatch->centerToNeighborsJoulesPerSquareMeter,
        oldPatch->sidesToCornersJoulesPerSquareMeter, oldPatch->energyResidualJoulesPerSquareMeter);
    const auto& lid = asymmetric->centerLidStress;
    const auto& fineLid = refined->centerLidStress;
    const double rimOverlapMeters = std::min(center.solidDepthMeters, asymmetric->columns[postImpactPatchSideIndex].solidDepthMeters);
    const bool lidStress = rimOverlapMeters == 0.0 &&
        start->centerLidStress.freeMeanStrain == 0.0 && start->centerLidStress.heldMeanTensionPascals == 0.0 &&
        lid.freeMeanStrain < 0.0 && lid.freePeakTensionPascals > 0.0 && lid.heldMeanTensionPascals > lid.freePeakTensionPascals &&
        lid.freeElasticEnergyJoulesPerSquareMeter > 0.0 &&
        std::abs(lid.freePeakTensionPascals - fineLid.freePeakTensionPascals) < 0.05 * fineLid.freePeakTensionPascals &&
        std::abs(lid.heldMeanTensionPascals - fineLid.heldMeanTensionPascals) < 0.05 * fineLid.heldMeanTensionPascals;
    std::printf("[post-impact-patch] lid stress %s | at 100 d free shortening %.4f m, peak free tension %.2f MPa, held mean %.2f MPa, "
        "free stored energy %.4e J/m²; refined %.2f / %.2f MPa, rim overlap %.4f m.\n", lidStress ? "PASS" : "FAIL",
        -lid.freeMeanStrain * postImpactColumnWidthMeters, lid.freePeakTensionPascals / 1e6, lid.heldMeanTensionPascals / 1e6,
        lid.freeElasticEnergyJoulesPerSquareMeter, fineLid.freePeakTensionPascals / 1e6, fineLid.heldMeanTensionPascals / 1e6,
        rimOverlapMeters);
    const auto& bond = asymmetric->centerLidBond;
    const auto& olderBond = oldPatch->centerLidBond;
    const auto& fineBond = refined->centerLidBond;
    const bool brokenBond = !start->centerLidBond.contact && !symmetric->centerLidBond.contact &&
        early->centerLidBond.contact && !early->centerLidBond.contact->broken && !early->centerLidBond.fractureAgeSeconds &&
        bond.fractureAgeSeconds && checkpoint->centerLidBond.fractureAgeSeconds == bond.fractureAgeSeconds &&
        olderBond.fractureAgeSeconds == bond.fractureAgeSeconds &&
        fineBond.fractureAgeSeconds &&
        std::abs(*bond.fractureAgeSeconds - *fineBond.fractureAgeSeconds) < 0.03 * *fineBond.fractureAgeSeconds &&
        bond.contact && bond.contact->broken && bond.contact->releasedMechanicalEnergyJoules == 0.0 &&
        bond.contact->remainingElasticEnergyJoules == 0.0 && olderBond.contact &&
        olderBond.contact->releasedMechanicalEnergyJoules == bond.contact->releasedMechanicalEnergyJoules &&
        std::abs(bond.contact->initialElasticEnergyJoules - bond.contact->remainingElasticEnergyJoules -
            bond.contact->newSurfaceEnergyJoules - bond.contact->releasedMechanicalEnergyJoules) < 1e-14;
    if (bond.contact) {
        std::printf("[post-impact-patch] bond %s | age %.8f days, refined %.8f days, stress %.3f MPa, energy %.6f mJ, "
            "surfaces %.6f mJ, released %.6f mJ.\n", brokenBond ? "PASS" : "FAIL",
            bond.fractureAgeSeconds.value_or(0.0) / 86400.0, fineBond.fractureAgeSeconds.value_or(0.0) / 86400.0,
            bond.contact->normalStressPascals / 1e6, bond.contact->initialElasticEnergyJoules * 1000.0,
            bond.contact->newSurfaceEnergyJoules * 1000.0, bond.contact->releasedMechanicalEnergyJoules * 1000.0);
    } else {
        std::printf("[post-impact-patch] bond missing after 100 d.\n");
    }
    const auto& checkpointOpening = checkpoint->centerLidBond.openingMeters;
    const bool opening = verifiesLidBondOpening(geometry) &&
        !start->centerLidBond.openingMeters && !symmetric->centerLidBond.openingMeters &&
        early->centerLidBond.openingMeters == 0.0 && checkpointOpening && bond.openingMeters && fineBond.openingMeters &&
        olderBond.openingMeters && *checkpointOpening > 0.0 && *bond.openingMeters > *checkpointOpening &&
        *olderBond.openingMeters < geometry.centerSpacingMeters &&
        *bond.openingMeters < geometry.centerSpacingMeters &&
        std::abs(*bond.openingMeters - *fineBond.openingMeters) < 0.05 * *fineBond.openingMeters;
    std::printf("[post-impact-patch] local opening %s | %.6f mm at 10 d, %.6f mm at 100 d (refined %.6f mm), %.6f mm at 1000 yr.\n",
        opening ? "PASS" : "FAIL", 1000.0 * checkpointOpening.value_or(0.0), 1000.0 * bond.openingMeters.value_or(0.0),
        1000.0 * fineBond.openingMeters.value_or(0.0), 1000.0 * olderBond.openingMeters.value_or(0.0));
    return passed && lidStress && brokenBond && opening ? 0 : 1;
}

} // namespace derivean::simulation::test
