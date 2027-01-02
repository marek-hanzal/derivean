// Cohesive SurfaceAnchorSlot regression test suite (260 lines): verifies scale-invariant Micro/Medium/Macro fields,
// smooth eligibility transitions, cliff/rim clutter suppression, natural rest pockets, and bitwise 1T == NT parity.
#include "surface-anchor-slot/SurfaceAnchorSlotTests.hpp"
#include "surface-anchor-slot/SurfaceAnchorSlotGpuParityChecks.hpp"

#include "surface-anchor-slot/constant/SurfaceAnchorSlotConstants.hpp"
#include "surface-anchor-slot/fn/EvaluateSurfaceAnchorSlots.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceAnchorSlot;

[[nodiscard]] SurfaceAnchorQueryContext makeBaseContext(const core::Vector3Double& pointMeters,
                                                        std::uint64_t planetSeed = 42ULL) noexcept {
    SurfaceAnchorQueryContext context{};
    context.surfacePointMeters = pointMeters;
    context.surfaceNormalUnit = core::Vector3Double{0.0, 1.0, 0.0};
    context.strikeTangentUnit = core::Vector3Double{1.0, 0.0, 0.0};
    context.planetaryTruthSample.brittleDamageFraction = 0.35;
    context.planetaryTruthSample.waterDepthMeters = 0.0;
    context.bedrockHardness = 0.68;
    context.strataContrast = 0.55;
    context.wetness = 0.25;
    context.fractureProximity = 0.40;
    context.planetSeed = planetSeed;
    return context;
}

[[nodiscard]] bool checkScaleInvarianceAcrossThreeBands() {
    SurfaceAnchorQueryContext context = makeBaseContext({124.0, 18.0, -76.0});
    context.localSlopeTangent = 0.34;
    context.siteFieldSample.footslopeApronWeight = 0.62;
    context.siteFieldSample.outcropExposureWeight = 0.55;
    context.siteFieldSample.channelBenchWeight = 0.45;

    const SurfaceAnchorSlot microSlot =
        evaluateSurfaceAnchorSlotFieldAtPoint(context, SurfaceAnchorSlotScaleBand::Micro);
    const SurfaceAnchorSlot mediumSlot =
        evaluateSurfaceAnchorSlotFieldAtPoint(context, SurfaceAnchorSlotScaleBand::Medium);
    const SurfaceAnchorSlot macroSlot =
        evaluateSurfaceAnchorSlotFieldAtPoint(context, SurfaceAnchorSlotScaleBand::Macro);

    const bool microBoundsOk = microSlot.coreRadiusMeters >= surfaceAnchorMicroMinimumRadiusMeters &&
                               microSlot.influenceRadiusMeters <= surfaceAnchorMicroMaximumRadiusMeters &&
                               microSlot.influenceRadiusMeters > microSlot.coreRadiusMeters &&
                               (microSlot.availabilityMask & surfaceAnchorAvailabilityMineralFissureVein) != 0U;
    const bool mediumBoundsOk = mediumSlot.coreRadiusMeters >= surfaceAnchorMediumMinimumRadiusMeters &&
                                mediumSlot.influenceRadiusMeters <= surfaceAnchorMediumMaximumRadiusMeters &&
                                mediumSlot.influenceRadiusMeters > mediumSlot.coreRadiusMeters;
    const bool macroBoundsOk = macroSlot.coreRadiusMeters >= surfaceAnchorMacroMinimumRadiusMeters &&
                               macroSlot.influenceRadiusMeters <= surfaceAnchorMacroMaximumRadiusMeters &&
                               macroSlot.influenceRadiusMeters > macroSlot.coreRadiusMeters &&
                               (macroSlot.availabilityMask & surfaceAnchorAvailabilityOutcropBenchLedge) != 0U;

    const auto microRegion = evaluateSurfaceAnchorSlotsForRegion(context, 4.0, SurfaceAnchorSlotScaleBand::Micro, 64U);
    const auto mediumRegion =
        evaluateSurfaceAnchorSlotsForRegion(context, 60.0, SurfaceAnchorSlotScaleBand::Medium, 64U);
    const auto macroRegion =
        evaluateSurfaceAnchorSlotsForRegion(context, 600.0, SurfaceAnchorSlotScaleBand::Macro, 64U);
    const bool regionsPopulated = !microRegion.empty() && !mediumRegion.empty() && !macroRegion.empty();
    return microBoundsOk && mediumBoundsOk && macroBoundsOk && regionsPopulated;
}

[[nodiscard]] bool checkSmoothOverlapMonotonicity() {
    SurfaceAnchorSlot slot{};
    slot.centerMeters = core::Vector3Double{10.0, 20.0, -5.0};
    slot.coreRadiusMeters = 4.0f;
    slot.influenceRadiusMeters = 10.0f;

    const float insideCenter = evaluateSurfaceAnchorSmoothOverlapWeight(slot, {10.0, 20.0, -5.0});
    const float atCoreBoundary = evaluateSurfaceAnchorSmoothOverlapWeight(slot, {14.0, 20.0, -5.0});
    const float atMidZone = evaluateSurfaceAnchorSmoothOverlapWeight(slot, {17.0, 20.0, -5.0});
    const float atInfluenceBoundary = evaluateSurfaceAnchorSmoothOverlapWeight(slot, {20.0, 20.0, -5.0});
    const float outsideInfluence = evaluateSurfaceAnchorSmoothOverlapWeight(slot, {26.0, 20.0, -5.0});

    bool strictlyMonotonic = true;
    float previousWeight = 1.0f;
    for (int stepIndex = 0; stepIndex <= 64; ++stepIndex) {
        const double radius = 4.0 + 6.0 * (static_cast<double>(stepIndex) / 64.0);
        const float currentWeight = evaluateSurfaceAnchorSmoothOverlapWeight(slot, {10.0 + radius, 20.0, -5.0});
        if (currentWeight > previousWeight + 1.0e-6f) {
            strictlyMonotonic = false;
            break;
        }
        previousWeight = currentWeight;
    }

    return std::abs(insideCenter - 1.0f) < 1.0e-6f && std::abs(atCoreBoundary - 1.0f) < 1.0e-6f &&
           std::abs(atMidZone - 0.5f) < 1.0e-5f && std::abs(atInfluenceBoundary) < 1.0e-6f &&
           std::abs(outsideInfluence) < 1.0e-6f && strictlyMonotonic;
}

[[nodiscard]] bool checkCliffAndRimClutterSuppressionVsFootslope() {
    bool allVerticalCliffsZeroClast = true;
    bool allSharpRimsZeroClast = true;
    std::uint32_t footslopeClastCount = 0U;
    std::uint32_t overhangActiveCount = 0U;
    std::uint32_t dissolutionActiveCount = 0U;

    for (int sampleIndex = 0; sampleIndex < 128; ++sampleIndex) {
        const core::Vector3Double point{static_cast<double>(sampleIndex) * 11.5, 40.0,
                                        static_cast<double>(sampleIndex) * -7.3};
        SurfaceAnchorQueryContext verticalCliff = makeBaseContext(point);
        verticalCliff.localSlopeTangent = 1.25;
        verticalCliff.siteFieldSample.outcropExposureWeight = 0.85;
        verticalCliff.dissolutionCavityWeight = 0.50;
        const SurfaceAnchorSlot cliffSlot =
            evaluateSurfaceAnchorSlotFieldAtPoint(verticalCliff, SurfaceAnchorSlotScaleBand::Medium);
        if ((cliffSlot.availabilityMask & surfaceAnchorAvailabilitySurfaceClastScatter) != 0U) {
            allVerticalCliffsZeroClast = false;
        }
        if ((cliffSlot.availabilityMask & surfaceAnchorAvailabilityOverhangUndercutAlcove) != 0U) {
            ++overhangActiveCount;
        }
        if ((cliffSlot.availabilityMask & surfaceAnchorAvailabilityDissolutionCavityEntrance) != 0U) {
            ++dissolutionActiveCount;
        }

        SurfaceAnchorQueryContext sharpRim = makeBaseContext(point);
        sharpRim.localSlopeTangent = 0.42;
        sharpRim.localCurvature = 0.55;
        sharpRim.siteFieldSample.escarpmentRimWeight = 0.72;
        sharpRim.siteFieldSample.footslopeApronWeight = 0.10;
        const SurfaceAnchorSlot rimSlot =
            evaluateSurfaceAnchorSlotFieldAtPoint(sharpRim, SurfaceAnchorSlotScaleBand::Medium);
        if ((rimSlot.availabilityMask & surfaceAnchorAvailabilitySurfaceClastScatter) != 0U) {
            allSharpRimsZeroClast = false;
        }

        SurfaceAnchorQueryContext footslope = makeBaseContext(point);
        footslope.localSlopeTangent = 0.32;
        footslope.localCurvature = -0.18;
        footslope.siteFieldSample.escarpmentRimWeight = 0.05;
        footslope.siteFieldSample.footslopeApronWeight = 0.74;
        const SurfaceAnchorSlot apronSlot =
            evaluateSurfaceAnchorSlotFieldAtPoint(footslope, SurfaceAnchorSlotScaleBand::Medium);
        if ((apronSlot.availabilityMask & surfaceAnchorAvailabilitySurfaceClastScatter) != 0U) {
            ++footslopeClastCount;
        }
    }

    return allVerticalCliffsZeroClast && allSharpRimsZeroClast && footslopeClastCount >= 40U &&
           overhangActiveCount >= 40U && dissolutionActiveCount >= 40U;
}

[[nodiscard]] bool checkNaturalRestAreaDistribution() {
    constexpr int gridSide = 64;
    std::uint32_t elevatedRestCount = 0U;
    constexpr std::uint32_t totalSamples = static_cast<std::uint32_t>(gridSide * gridSide);
    for (int sampleZ = 0; sampleZ < gridSide; ++sampleZ) {
        for (int sampleX = 0; sampleX < gridSide; ++sampleX) {
            const core::Vector3Double point{static_cast<double>(sampleX) * 7.5, 12.0,
                                            static_cast<double>(sampleZ) * 7.5};
            const float restWeight = evaluateSurfaceAnchorNaturalRestWeight(point, 42ULL);
            if (restWeight > static_cast<float>(surfaceAnchorElevatedNaturalRestThreshold)) {
                ++elevatedRestCount;
            }
        }
    }
    const double elevatedFraction = static_cast<double>(elevatedRestCount) / static_cast<double>(totalSamples);
    std::printf("  [surface-anchor-slot] naturalRestElevatedFraction=%.3f (%u/%u)\n", elevatedFraction,
                elevatedRestCount, totalSamples);
    return elevatedFraction >= 0.15 && elevatedFraction <= 0.55;
}

[[nodiscard]] bool checkParallelBitwiseDeterminism() {
    constexpr std::size_t queryCount = 64U;
    std::vector<std::vector<SurfaceAnchorSlot>> serialResults(queryCount);
    std::vector<std::vector<SurfaceAnchorSlot>> parallelResults(queryCount);

    const auto evaluateIndex = [](std::size_t queryIndex) {
        SurfaceAnchorQueryContext context = makeBaseContext(
            {static_cast<double>(queryIndex) * 23.0 - 400.0, 32.0, static_cast<double>(queryIndex) * 17.0 - 250.0},
            42ULL);
        context.localSlopeTangent = (queryIndex % 3U == 0U) ? 0.30 : 0.78;
        context.siteFieldSample.footslopeApronWeight = (queryIndex % 3U == 0U) ? 0.72 : 0.10;
        context.siteFieldSample.outcropExposureWeight = 0.60;
        return evaluateSurfaceAnchorSlotsForRegion(context, 48.0, SurfaceAnchorSlotScaleBand::Medium, 32U);
    };

    for (std::size_t index = 0U; index < queryCount; ++index) {
        serialResults[index] = evaluateIndex(index);
    }

    core::WorkQueue workQueue(4U);
    workQueue.runBatch(queryCount, [&](std::size_t index) {
        parallelResults[index] = evaluateIndex(index);
    });

    for (std::size_t index = 0U; index < queryCount; ++index) {
        if (serialResults[index] != parallelResults[index]) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool checkMacroDisruptionSmoothnessAndRestModulation() {
    float maximumSlopeAmplitudeJump = 0.0f;
    float previousAmplitude = 0.0f;
    bool sawActiveMacroDisruption = false;
    bool sawRestSuppressedPocket = false;
    for (int stepIndex = 0; stepIndex <= 40; ++stepIndex) {
        SurfaceAnchorQueryContext context =
            makeBaseContext({static_cast<double>(stepIndex) * 45.0, 20.0, 120.0}, 42ULL);
        context.localSlopeTangent = 0.10 + static_cast<double>(stepIndex) * 0.02;
        context.siteFieldSample.channelBenchWeight = 0.55;
        context.siteFieldSample.outcropExposureWeight = 0.60;
        context.siteFieldSample.footslopeApronWeight = 0.50;
        const SurfaceAnchorSlot macroSlot =
            evaluateSurfaceAnchorSlotFieldAtPoint(context, SurfaceAnchorSlotScaleBand::Macro);
        if ((macroSlot.availabilityMask & surfaceAnchorAvailabilityOutcropBenchLedge) != 0U &&
            macroSlot.featureAmplitudeMeters > 0.5f) {
            sawActiveMacroDisruption = true;
        }
        if (macroSlot.naturalRestWeight > 0.72f) {
            sawRestSuppressedPocket = true;
        }
        // Check amplitude continuity at fixed point while sweeping slope smoothly across old binary thresholds.
        SurfaceAnchorQueryContext fixedPoint = makeBaseContext({124.0, 18.0, -76.0}, 42ULL);
        fixedPoint.localSlopeTangent = 0.10 + static_cast<double>(stepIndex) * 0.02;
        fixedPoint.siteFieldSample.outcropExposureWeight = 0.55;
        fixedPoint.siteFieldSample.footslopeApronWeight = 0.50;
        const SurfaceAnchorSlot fixedSlot =
            evaluateSurfaceAnchorSlotFieldAtPoint(fixedPoint, SurfaceAnchorSlotScaleBand::Medium);
        if (stepIndex > 0) {
            maximumSlopeAmplitudeJump =
                std::max(maximumSlopeAmplitudeJump, std::abs(fixedSlot.featureAmplitudeMeters - previousAmplitude));
        }
        previousAmplitude = fixedSlot.featureAmplitudeMeters;
    }
    return sawActiveMacroDisruption && sawRestSuppressedPocket && maximumSlopeAmplitudeJump < 0.35f;
}

} // namespace

bool checkSurfaceAnchorSlots() {
    const bool scaleInvarianceOk = checkScaleInvarianceAcrossThreeBands();
    const bool smoothOverlapOk = checkSmoothOverlapMonotonicity();
    const bool cliffSuppressionOk = checkCliffAndRimClutterSuppressionVsFootslope();
    const bool naturalRestOk = checkNaturalRestAreaDistribution();
    const bool determinismOk = checkParallelBitwiseDeterminism();
    const bool cpuGpuPcgParityOk = checkNaturalRestCpuGpuHashParityAtPlanetaryRadius();
    const bool macroSmoothnessOk = checkMacroDisruptionSmoothnessAndRestModulation();
    std::printf("  [surface-anchor-slot] scale=%d smoothOverlap=%d cliffSuppression=%d naturalRest=%d "
                "determinism1TvsNT=%d cpuGpuPcgParity=%d macroSmoothness=%d\n",
                scaleInvarianceOk ? 1 : 0, smoothOverlapOk ? 1 : 0, cliffSuppressionOk ? 1 : 0, naturalRestOk ? 1 : 0,
                determinismOk ? 1 : 0, cpuGpuPcgParityOk ? 1 : 0, macroSmoothnessOk ? 1 : 0);
    return scaleInvarianceOk && smoothOverlapOk && cliffSuppressionOk && naturalRestOk && determinismOk &&
           cpuGpuPcgParityOk && macroSmoothnessOk;
}

} // namespace derivean::engine::test
