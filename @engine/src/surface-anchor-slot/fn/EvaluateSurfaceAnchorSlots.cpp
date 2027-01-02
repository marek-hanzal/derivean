// Cohesive scale-invariant SurfaceAnchorSlot pure-data field & flat-list generator (326 lines; Micro 0.1..2 m, Medium
// 2..50 m, Macro 50..1,000 m): enforces strict cliff/rim clutter suppression, coherent world-locked natural rest
// pockets, smooth C^1 radial overlap, and exact bitwise 1T == NT determinism. Reference: Paris et al. (2019).
#include "surface-anchor-slot/fn/EvaluateSurfaceAnchorSlots.hpp"

#include "surface-anchor-slot/fn/InternalSurfaceAnchorSlotMath.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceAnchorSlot {
namespace {

[[nodiscard]] SurfaceAnchorAvailabilityFlags computeAvailabilityMask(const SurfaceAnchorQueryContext& context,
                                                                     SurfaceAnchorSlotScaleBand scaleBand,
                                                                     double naturalRestWeight, std::uint64_t slotSeed,
                                                                     float& featureAmplitudeMetersOut) noexcept {
    const double slopeTangent = std::max(detail::sanitizeFiniteScalar(context.localSlopeTangent, 0.0), 0.0);
    const double curvature = detail::sanitizeFiniteScalar(context.localCurvature, 0.0);
    const double bedrockHardness = detail::sanitizeUnitScalar(context.bedrockHardness);
    const double strataContrast = detail::sanitizeUnitScalar(context.strataContrast);
    const double wetness = detail::sanitizeUnitScalar(context.wetness);
    const double dissolutionWeight = detail::sanitizeUnitScalar(context.dissolutionCavityWeight);
    const double flowAccumulation = detail::sanitizeUnitScalar(context.waterFlowAccumulation);
    const double fractureProximity = detail::sanitizeUnitScalar(context.fractureProximity);
    const double brittleDamage = detail::sanitizeUnitScalar(context.planetaryTruthSample.brittleDamageFraction);
    const double waterDepthMeters =
        std::max(detail::sanitizeFiniteScalar(context.planetaryTruthSample.waterDepthMeters, 0.0), 0.0);
    const double outcropExposure = detail::sanitizeUnitScalar(context.siteFieldSample.outcropExposureWeight);
    const double escarpmentRim = detail::sanitizeUnitScalar(context.siteFieldSample.escarpmentRimWeight);
    const double footslopeApron = detail::sanitizeUnitScalar(context.siteFieldSample.footslopeApronWeight);
    const double channelBench = detail::sanitizeUnitScalar(context.siteFieldSample.channelBenchWeight);
    const double valleyFloor = detail::sanitizeUnitScalar(context.mesoFieldSample.valleyFloorWeight);

    SurfaceAnchorAvailabilityFlags mask = surfaceAnchorAvailabilityNone;
    double amplitudeMeters = 0.0;
    constexpr double activationWeightCutoff = 0.05;
    const double subaerialGate = 1.0 - detail::evaluateSmoothStep(0.15, 0.65, waterDepthMeters);
    const double nonMicroBandWeight = (scaleBand == SurfaceAnchorSlotScaleBand::Micro) ? 0.0 : 1.0;

    // Continuous smooth Hermite eligibility weights for all 8 physical anchor mechanisms (zero hard binary steps).
    const double mineralFissureWeight = detail::evaluateSmoothStep(0.28, 0.50, bedrockHardness) *
                                        (1.0 - detail::evaluateSmoothStep(0.72, 0.90, naturalRestWeight)) *
                                        std::max({detail::evaluateSmoothStep(0.10, 0.32, fractureProximity),
                                                  detail::evaluateSmoothStep(0.10, 0.32, brittleDamage),
                                                  detail::evaluateSmoothStep(0.18, 0.42, outcropExposure)});
    if (mineralFissureWeight > activationWeightCutoff) {
        mask |= surfaceAnchorAvailabilityMineralFissureVein;
        amplitudeMeters = std::max(amplitudeMeters,
                                   (0.08 + 0.18 * std::max(fractureProximity, brittleDamage)) * mineralFissureWeight);
    }

    const double clastSafeSlopeWeight =
        1.0 - detail::evaluateSmoothStep(surfaceAnchorMaximumClastSlopeTangent * 0.78,
                                         surfaceAnchorMaximumClastSlopeTangent, slopeTangent);
    const double clastSafeRimWeight =
        1.0 - detail::evaluateSmoothStep(surfaceAnchorMaximumClastEscarpmentRimWeight * 0.72,
                                         surfaceAnchorMaximumClastEscarpmentRimWeight, escarpmentRim);
    const double clastSafeCurvatureWeight =
        1.0 - detail::evaluateSmoothStep(surfaceAnchorMaximumClastConvexCurvature * 0.70,
                                         surfaceAnchorMaximumClastConvexCurvature, curvature);
    const double clastSafeWaterWeight =
        1.0 - detail::evaluateSmoothStep(surfaceAnchorMaximumClastWaterDepthMeters * 0.40,
                                         surfaceAnchorMaximumClastWaterDepthMeters, waterDepthMeters);
    const double clastSafeRestWeight =
        1.0 - detail::evaluateSmoothStep(surfaceAnchorClastNaturalRestCutoff * 0.80,
                                         surfaceAnchorClastNaturalRestCutoff, naturalRestWeight);
    const double stableClastSubstrateWeight = std::max({
        detail::evaluateSmoothStep(0.08, 0.28, footslopeApron),
        detail::evaluateSmoothStep(0.08, 0.28, channelBench),
        detail::evaluateSmoothStep(0.08, 0.28, valleyFloor),
        1.0 - detail::evaluateSmoothStep(0.38, 0.56, slopeTangent),
    });
    const double clastScatterWeight = clastSafeSlopeWeight * clastSafeRimWeight * clastSafeCurvatureWeight *
                                      clastSafeWaterWeight * clastSafeRestWeight * stableClastSubstrateWeight;
    if (clastScatterWeight > activationWeightCutoff) {
        mask |= surfaceAnchorAvailabilitySurfaceClastScatter;
        amplitudeMeters = std::max(amplitudeMeters,
                                   (0.25 + 0.65 * std::max(footslopeApron, 0.40 * brittleDamage)) * clastScatterWeight);
    }

    const double talusApronWeight = subaerialGate * (1.0 - detail::evaluateSmoothStep(0.68, 0.86, naturalRestWeight)) *
                                    clastSafeRimWeight * (1.0 - detail::evaluateSmoothStep(0.72, 0.92, slopeTangent)) *
                                    std::max(detail::evaluateSmoothStep(0.12, 0.32, footslopeApron),
                                             detail::evaluateSmoothStep(0.16, 0.34, slopeTangent) *
                                                 std::max(detail::evaluateSmoothStep(0.18, 0.38, outcropExposure),
                                                          detail::evaluateSmoothStep(0.18, 0.38, brittleDamage)));
    if (talusApronWeight > activationWeightCutoff) {
        mask |= surfaceAnchorAvailabilityTalusApronDeposit;
        amplitudeMeters =
            std::max(amplitudeMeters, (0.35 + 0.55 * std::max(footslopeApron, brittleDamage)) * talusApronWeight);
    }

    const double overhangAlcoveWeight =
        nonMicroBandWeight * subaerialGate *
        (1.0 - detail::evaluateSmoothStep(surfaceAnchorCarvingNaturalRestCutoff * 0.80,
                                          surfaceAnchorCarvingNaturalRestCutoff, naturalRestWeight)) *
        detail::evaluateSmoothStep(0.38, 0.62, slopeTangent) * detail::evaluateSmoothStep(0.16, 0.36, strataContrast) *
        detail::evaluateSmoothStep(0.24, 0.44, bedrockHardness);
    if (overhangAlcoveWeight > activationWeightCutoff) {
        mask |= surfaceAnchorAvailabilityOverhangUndercutAlcove;
        amplitudeMeters =
            std::max(amplitudeMeters, (1.40 + 1.40 * strataContrast * bedrockHardness) * overhangAlcoveWeight);
    }

    const double archRarityRoll =
        detail::convertHashToUnit(detail::mixDeterministicSeedBits(slotSeed ^ surfaceAnchorNaturalArchSalt));
    const double naturalArchWeight =
        nonMicroBandWeight * subaerialGate * (1.0 - detail::evaluateSmoothStep(0.52, 0.70, naturalRestWeight)) *
        detail::evaluateSmoothStep(0.36, 0.58, slopeTangent) * detail::evaluateSmoothStep(0.36, 0.56, bedrockHardness) *
        std::max(detail::evaluateSmoothStep(0.26, 0.48, outcropExposure),
                 detail::evaluateSmoothStep(0.26, 0.48, escarpmentRim)) *
        std::max(detail::evaluateSmoothStep(0.06, 0.24, curvature),
                 detail::evaluateSmoothStep(0.18, 0.38, dissolutionWeight)) *
        detail::evaluateSmoothStep(0.64, 0.78, archRarityRoll);
    if (naturalArchWeight > activationWeightCutoff) {
        mask |= surfaceAnchorAvailabilityNaturalSpanArch;
        amplitudeMeters = std::max(amplitudeMeters, (2.40 + 1.60 * bedrockHardness) * naturalArchWeight);
    }

    const double dissolutionCavityWeight = nonMicroBandWeight * subaerialGate *
                                           (1.0 - detail::evaluateSmoothStep(0.62, 0.80, naturalRestWeight)) *
                                           detail::evaluateSmoothStep(0.16, 0.36, dissolutionWeight) *
                                           detail::evaluateSmoothStep(0.22, 0.44, slopeTangent);
    if (dissolutionCavityWeight > activationWeightCutoff) {
        mask |= surfaceAnchorAvailabilityDissolutionCavityEntrance;
        amplitudeMeters = std::max(amplitudeMeters, (1.10 + 1.20 * dissolutionWeight * (0.50 + 0.50 * wetness)) *
                                                        dissolutionCavityWeight);
    }

    const double cascadeDropLipWeight = nonMicroBandWeight * detail::evaluateSmoothStep(0.18, 0.38, flowAccumulation) *
                                        detail::evaluateSmoothStep(0.30, 0.52, slopeTangent);
    if (cascadeDropLipWeight > activationWeightCutoff) {
        mask |= surfaceAnchorAvailabilityCascadeDropLip;
        amplitudeMeters = std::max(amplitudeMeters, (0.70 + 0.90 * flowAccumulation) * cascadeDropLipWeight);
    }

    const double outcropBenchWeight = subaerialGate *
                                      (1.0 - detail::evaluateSmoothStep(0.76, 0.94, naturalRestWeight)) *
                                      std::max(detail::evaluateSmoothStep(0.15, 0.36, channelBench),
                                               detail::evaluateSmoothStep(0.20, 0.42, outcropExposure) *
                                                   (1.0 - detail::evaluateSmoothStep(0.50, 0.72, slopeTangent)));
    if (outcropBenchWeight > activationWeightCutoff) {
        mask |= surfaceAnchorAvailabilityOutcropBenchLedge;
        amplitudeMeters =
            std::max(amplitudeMeters, (0.60 + 1.20 * std::max(channelBench, outcropExposure)) * outcropBenchWeight);
    }

    const double scaleMultiplier = scaleBand == SurfaceAnchorSlotScaleBand::Micro
                                       ? 0.35
                                       : (scaleBand == SurfaceAnchorSlotScaleBand::Macro ? 2.50 : 1.0);
    featureAmplitudeMetersOut = static_cast<float>(amplitudeMeters * scaleMultiplier);
    return mask;
}

} // namespace

float evaluateSurfaceAnchorNaturalRestWeight(const core::Vector3Double& surfacePointMeters,
                                             std::uint64_t planetSeed) noexcept {
    const double primaryWave = detail::evaluateGpuMatchedQuinticLatticeNoiseSigned(
        surfacePointMeters, surfaceAnchorNaturalRestPrimaryWavelengthMeters, planetSeed,
        surfaceAnchorNaturalRestPrimarySalt32);
    const double secondaryWave = detail::evaluateGpuMatchedQuinticLatticeNoiseSigned(
        surfacePointMeters, surfaceAnchorNaturalRestSecondaryWavelengthMeters, planetSeed,
        surfaceAnchorNaturalRestSecondarySalt32);
    const double combinedField = 0.5 + 0.85 * (0.72 * primaryWave + 0.28 * secondaryWave);
    return static_cast<float>(detail::evaluateSmoothStep(0.26, 0.80, combinedField));
}

float evaluateSurfaceAnchorSmoothOverlapWeight(const SurfaceAnchorSlot& slot,
                                               const core::Vector3Double& queryPointMeters) noexcept {
    if (!std::isfinite(slot.coreRadiusMeters) || !std::isfinite(slot.influenceRadiusMeters) ||
        !(slot.influenceRadiusMeters > slot.coreRadiusMeters) || !(slot.influenceRadiusMeters > 0.0f)) {
        return 0.0f;
    }
    const core::Vector3Double offset = core::subtractVectors(queryPointMeters, slot.centerMeters);
    if (!std::isfinite(offset.coordinateX) || !std::isfinite(offset.coordinateY) ||
        !std::isfinite(offset.coordinateZ)) {
        return 0.0f;
    }
    const double distanceMeters = core::computeVectorLength(offset);
    if (distanceMeters <= static_cast<double>(slot.coreRadiusMeters)) {
        return 1.0f;
    }
    if (distanceMeters >= static_cast<double>(slot.influenceRadiusMeters)) {
        return 0.0f;
    }
    const double falloff = detail::evaluateSmoothStep(static_cast<double>(slot.coreRadiusMeters),
                                                      static_cast<double>(slot.influenceRadiusMeters), distanceMeters);
    return static_cast<float>(1.0 - falloff);
}

SurfaceAnchorSlot evaluateSurfaceAnchorSlotFieldAtPoint(const SurfaceAnchorQueryContext& context,
                                                        SurfaceAnchorSlotScaleBand scaleBand) noexcept {
    const core::Vector3Double unitNormal = detail::resolveUnitNormal(context.surfaceNormalUnit);
    const core::Vector3Double tangentAxis = detail::resolveOrthonormalTangent(context.strikeTangentUnit, unitNormal);
    const double cellSpacingMeters = detail::resolveScaleBandCellSpacingMeters(scaleBand);
    const auto cellX = static_cast<std::int64_t>(
        std::floor(detail::sanitizeFiniteScalar(context.surfacePointMeters.coordinateX) / cellSpacingMeters));
    const auto cellY = static_cast<std::int64_t>(
        std::floor(detail::sanitizeFiniteScalar(context.surfacePointMeters.coordinateY) / cellSpacingMeters));
    const auto cellZ = static_cast<std::int64_t>(
        std::floor(detail::sanitizeFiniteScalar(context.surfacePointMeters.coordinateZ) / cellSpacingMeters));
    const std::uint64_t bandSeed = detail::mixDeterministicSeedBits(
        context.planetSeed ^ surfaceAnchorCellSeedSalt ^
        (static_cast<std::uint64_t>(static_cast<std::uint8_t>(scaleBand)) * 0x9E3779B97F4A7C15ULL));
    const std::uint64_t slotSeed = detail::hashThreeDimensionalLatticeNode(cellX, cellY, cellZ, bandSeed);

    float coreRadiusMeters = 0.0f;
    float influenceRadiusMeters = 0.0f;
    detail::resolveScaleBandRadiiMeters(
        scaleBand, detail::convertHashToUnit(detail::mixDeterministicSeedBits(slotSeed ^ 0x5241444955533131ULL)),
        coreRadiusMeters, influenceRadiusMeters);

    const float naturalRestWeight =
        evaluateSurfaceAnchorNaturalRestWeight(context.surfacePointMeters, context.planetSeed);
    float featureAmplitudeMeters = 0.0f;
    const SurfaceAnchorAvailabilityFlags availabilityMask = computeAvailabilityMask(
        context, scaleBand, static_cast<double>(naturalRestWeight), slotSeed, featureAmplitudeMeters);

    return SurfaceAnchorSlot{
        .centerMeters = context.surfacePointMeters,
        .surfaceNormalUnit = unitNormal,
        .tangentAxisUnit = tangentAxis,
        .coreRadiusMeters = coreRadiusMeters,
        .influenceRadiusMeters = influenceRadiusMeters,
        .availabilityMask = availabilityMask,
        .scaleBand = scaleBand,
        .naturalRestWeight = naturalRestWeight,
        .slopeTangent = static_cast<float>(std::max(detail::sanitizeFiniteScalar(context.localSlopeTangent, 0.0), 0.0)),
        .curvature = static_cast<float>(detail::sanitizeFiniteScalar(context.localCurvature, 0.0)),
        .bedrockHardness = static_cast<float>(detail::sanitizeUnitScalar(context.bedrockHardness)),
        .wetness = static_cast<float>(detail::sanitizeUnitScalar(context.wetness)),
        .featureAmplitudeMeters = featureAmplitudeMeters,
        .deterministicSeed = slotSeed,
    };
}

std::vector<SurfaceAnchorSlot> evaluateSurfaceAnchorSlotsForRegion(const SurfaceAnchorQueryContext& regionCenterContext,
                                                                   double regionRadiusMeters,
                                                                   SurfaceAnchorSlotScaleBand scaleBand,
                                                                   std::uint32_t maximumSlotCount) {
    const double clampedRadiusMeters = std::max(detail::sanitizeFiniteScalar(regionRadiusMeters, 0.0), 0.0);
    const std::uint32_t clampedMaximumSlots =
        std::clamp(maximumSlotCount, 1U, absoluteMaximumSurfaceAnchorSlotsPerQuery);
    if (!(clampedRadiusMeters > 0.0)) {
        return {};
    }

    const core::Vector3Double unitNormal = detail::resolveUnitNormal(regionCenterContext.surfaceNormalUnit);
    const core::Vector3Double tangentEast =
        detail::resolveOrthonormalTangent(regionCenterContext.strikeTangentUnit, unitNormal);
    const core::Vector3Double tangentSouth = core::normalizeVector(core::computeCrossProduct(unitNormal, tangentEast));
    const double cellSpacingMeters = detail::resolveScaleBandCellSpacingMeters(scaleBand);
    const double centerCoordinateEast = core::computeDotProduct(regionCenterContext.surfacePointMeters, tangentEast);
    const double centerCoordinateSouth = core::computeDotProduct(regionCenterContext.surfacePointMeters, tangentSouth);
    const auto baseCellEast = static_cast<std::int64_t>(std::floor(centerCoordinateEast / cellSpacingMeters));
    const auto baseCellSouth = static_cast<std::int64_t>(std::floor(centerCoordinateSouth / cellSpacingMeters));
    const int searchRadiusCells = std::clamp(static_cast<int>(std::ceil(clampedRadiusMeters / cellSpacingMeters)) + 1,
                                             1, maximumSurfaceAnchorLatticeSearchRadiusCells);
    const std::uint64_t bandSeed = detail::mixDeterministicSeedBits(
        regionCenterContext.planetSeed ^ surfaceAnchorCellSeedSalt ^
        (static_cast<std::uint64_t>(static_cast<std::uint8_t>(scaleBand)) * 0x9E3779B97F4A7C15ULL));

    struct CandidateSlotRecord {
        double distanceSquaredMeters = 0.0;
        SurfaceAnchorSlot slot{};
    };

    std::vector<CandidateSlotRecord> candidates;
    const std::size_t gridSide = static_cast<std::size_t>(searchRadiusCells) * 2U + 1U;
    candidates.reserve(gridSide * gridSide);

    for (int offsetSouth = -searchRadiusCells; offsetSouth <= searchRadiusCells; ++offsetSouth) {
        for (int offsetEast = -searchRadiusCells; offsetEast <= searchRadiusCells; ++offsetEast) {
            const std::int64_t cellEast = baseCellEast + static_cast<std::int64_t>(offsetEast);
            const std::int64_t cellSouth = baseCellSouth + static_cast<std::int64_t>(offsetSouth);
            const std::uint64_t cellSeed = detail::hashThreeDimensionalLatticeNode(cellEast, 0, cellSouth, bandSeed);
            const double jitterEast =
                (detail::convertHashToUnit(detail::mixDeterministicSeedBits(cellSeed ^ 0x4A49544531ULL)) - 0.5) * 0.56;
            const double jitterSouth =
                (detail::convertHashToUnit(detail::mixDeterministicSeedBits(cellSeed ^ 0x4A49545332ULL)) - 0.5) * 0.56;
            const double slotCoordinateEast = (static_cast<double>(cellEast) + 0.5 + jitterEast) * cellSpacingMeters;
            const double slotCoordinateSouth = (static_cast<double>(cellSouth) + 0.5 + jitterSouth) * cellSpacingMeters;
            const double deltaEast = slotCoordinateEast - centerCoordinateEast;
            const double deltaSouth = slotCoordinateSouth - centerCoordinateSouth;

            SurfaceAnchorQueryContext candidateContext = regionCenterContext;
            candidateContext.surfacePointMeters = core::addVectors(
                regionCenterContext.surfacePointMeters, core::addVectors(core::scaleVector(tangentEast, deltaEast),
                                                                         core::scaleVector(tangentSouth, deltaSouth)));

            SurfaceAnchorSlot slot = evaluateSurfaceAnchorSlotFieldAtPoint(candidateContext, scaleBand);
            slot.deterministicSeed = cellSeed;
            if (slot.availabilityMask == surfaceAnchorAvailabilityNone) {
                continue;
            }
            const double distanceSquared = deltaEast * deltaEast + deltaSouth * deltaSouth;
            const double maximumReachMeters = clampedRadiusMeters + static_cast<double>(slot.influenceRadiusMeters);
            if (distanceSquared > maximumReachMeters * maximumReachMeters) {
                continue;
            }
            candidates.push_back(CandidateSlotRecord{.distanceSquaredMeters = distanceSquared, .slot = slot});
        }
    }

    std::sort(candidates.begin(), candidates.end(),
              [](const CandidateSlotRecord& leftRecord, const CandidateSlotRecord& rightRecord) noexcept {
                  if (leftRecord.distanceSquaredMeters != rightRecord.distanceSquaredMeters) {
                      return leftRecord.distanceSquaredMeters < rightRecord.distanceSquaredMeters;
                  }
                  return leftRecord.slot.deterministicSeed < rightRecord.slot.deterministicSeed;
              });

    const std::size_t outputCount = std::min<std::size_t>(candidates.size(), clampedMaximumSlots);
    std::vector<SurfaceAnchorSlot> slots;
    slots.reserve(outputCount);
    for (std::size_t index = 0U; index < outputCount; ++index) {
        slots.push_back(candidates[index].slot);
    }
    return slots;
}

} // namespace derivean::engine::surfaceAnchorSlot
