// Cohesive horizon-unified basaltic magma-ocean and solidified basalt crust evaluator (482 lines): 4-scale
// domain-warped 3D Voronoi plates with exact bounding-box cell pruning, cyclic Rayleigh-Taylor foundering on molten
// oceans, watertight frozen basalt pressure-ridge relief & chilled seams on solidified basalt plains, and O(1)
// photometric averaging.
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

[[nodiscard]] MagmaCrustVoronoiPlateHit evaluateVoronoiPlate3d(const glm::dvec3& worldMeters, double cellSizeMeters,
                                                               std::uint64_t seed) noexcept {
    // Three-octave jagged non-periodic 3D domain warp (|grad warp| < 0.64) producing crisp angular basalt fractures.
    const double inverseCellSize = 1.0 / cellSizeMeters;
    const glm::dvec3 scaledBase = worldMeters * inverseCellSize;
    const glm::dvec3 coarseNoise =
        evaluateMagmaCrustVectorNoise3d(scaledBase * (1.0 / 0.64), seed ^ 0x11A2B3C4D5E6F701ULL);
    const glm::dvec3 fineNoise =
        evaluateMagmaCrustVectorNoise3d(scaledBase * (1.0 / 0.23), seed ^ 0x44D5E6F708192A34ULL);
    const glm::dvec3 microNoise =
        evaluateMagmaCrustVectorNoise3d(scaledBase * (1.0 / 0.10), seed ^ 0x77E8F90A1B2C3D45ULL);
    const glm::dvec3 scaled = scaledBase + 0.16 * coarseNoise + 0.055 * fineNoise + 0.018 * microNoise;
    const glm::dvec3 cellOrigin = glm::floor(scaled);
    const auto baseX = static_cast<std::int64_t>(cellOrigin.x);
    const auto baseY = static_cast<std::int64_t>(cellOrigin.y);
    const auto baseZ = static_cast<std::int64_t>(cellOrigin.z);
    const glm::vec3 localPosition = glm::vec3(scaled - cellOrigin);

    float bestDistanceSquared = 1.0e18f;
    float secondDistanceSquared = 1.0e18f;
    glm::vec3 bestOffset{0.0f};
    glm::vec3 secondOffset{1.0f, 0.0f, 0.0f};
    std::uint64_t bestCellHash = 0U;

    const auto evaluateCell = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept {
        const std::uint64_t hash0 = hashMagmaCrustLattice3d(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, seed);
        const glm::vec3 offset =
            glm::vec3{static_cast<float>(offsetX), static_cast<float>(offsetY), static_cast<float>(offsetZ)} +
            (0.5f + 0.40f * magmaCrustHashToSignedTripleFloat(hash0)) - localPosition;
        const float distanceSquared = glm::dot(offset, offset);
        if (distanceSquared < bestDistanceSquared) {
            secondDistanceSquared = bestDistanceSquared;
            secondOffset = bestOffset;
            bestDistanceSquared = distanceSquared;
            bestOffset = offset;
            bestCellHash = hash0;
        } else if (distanceSquared < secondDistanceSquared) {
            secondDistanceSquared = distanceSquared;
            secondOffset = offset;
        }
    };

    // Probe the owning cell and its two nearest face-adjacent neighbors first to tighten secondDistanceSquared, then
    // exact-prune the remaining 3x3x3 neighborhood using the guaranteed [0.10, 0.90] feature-point bounds.
    const std::int64_t nearX = localPosition.x < 0.5f ? -1 : 1;
    const std::int64_t nearY = localPosition.y < 0.5f ? -1 : 1;
    const std::int64_t nearZ = localPosition.z < 0.5f ? -1 : 1;
    evaluateCell(0, 0, 0);
    evaluateCell(nearX, 0, 0);
    evaluateCell(0, nearY, 0);
    evaluateCell(0, 0, nearZ);

    const std::array<float, 3U> axisMinimumSquaredX{(localPosition.x + 0.10f) * (localPosition.x + 0.10f), 0.0f,
                                                    (1.10f - localPosition.x) * (1.10f - localPosition.x)};
    const std::array<float, 3U> axisMinimumSquaredY{(localPosition.y + 0.10f) * (localPosition.y + 0.10f), 0.0f,
                                                    (1.10f - localPosition.y) * (1.10f - localPosition.y)};
    const std::array<float, 3U> axisMinimumSquaredZ{(localPosition.z + 0.10f) * (localPosition.z + 0.10f), 0.0f,
                                                    (1.10f - localPosition.z) * (1.10f - localPosition.z)};

    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        const float minimumZSquared = axisMinimumSquaredZ[static_cast<std::size_t>(offsetZ + 1)];
        if (minimumZSquared >= secondDistanceSquared) {
            continue;
        }
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            const float minimumYZSquared = minimumZSquared + axisMinimumSquaredY[static_cast<std::size_t>(offsetY + 1)];
            if (minimumYZSquared >= secondDistanceSquared) {
                continue;
            }
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                if ((offsetX == 0 && offsetY == 0 && offsetZ == 0) ||
                    (offsetX == nearX && offsetY == 0 && offsetZ == 0) ||
                    (offsetX == 0 && offsetY == nearY && offsetZ == 0) ||
                    (offsetX == 0 && offsetY == 0 && offsetZ == nearZ)) {
                    continue;
                }
                if (minimumYZSquared + axisMinimumSquaredX[static_cast<std::size_t>(offsetX + 1)] >=
                    secondDistanceSquared) {
                    continue;
                }
                evaluateCell(offsetX, offsetY, offsetZ);
            }
        }
    }

    const glm::dvec3 bestOffsetDouble = glm::dvec3(bestOffset);
    const glm::dvec3 secondOffsetDouble = glm::dvec3(secondOffset);
    const glm::dvec3 separation = secondOffsetDouble - bestOffsetDouble;
    const double separationLength = glm::length(separation);
    const double normalizedEdge = separationLength > 1.0e-9 ? glm::dot(0.5 * (bestOffsetDouble + secondOffsetDouble),
                                                                       separation / separationLength)
                                                            : 0.0;
    const std::uint64_t phaseHash = advanceMagmaCrustSplitMix64(bestCellHash ^ 0xA24BAED4963EE407ULL);
    const std::uint64_t periodHash = advanceMagmaCrustSplitMix64(phaseHash);
    return {std::max(0.0, normalizedEdge) * cellSizeMeters,
            magmaCrustHashToUnitDouble(phaseHash),
            0.78 + 0.44 * magmaCrustHashToUnitDouble(periodHash),
            2.0 * magmaCrustHashToUnitDouble(advanceMagmaCrustSplitMix64(periodHash)) - 1.0,
            std::clamp(1.0 + 0.34 * fineNoise.x + 0.16 * microNoise.y, 0.55, 1.48),
            0.6 * fineNoise.z + 0.4 * microNoise.z};
}

[[nodiscard]] MagmaCrustScaleEvaluation evaluateSingleCrustScale(const glm::dvec3& worldMeters,
                                                                 const MagmaCrustScaleDescriptor& descriptor,
                                                                 double superheatFraction, double elapsedSeconds,
                                                                 double filterWidthMeters,
                                                                 std::uint64_t baseSeed) noexcept {
    const double fadeIn = descriptor.minimumVisibleFilterMeters > 0.0
                              ? magmaCrustSmoothRamp(filterWidthMeters, 0.5 * descriptor.minimumVisibleFilterMeters,
                                                     1.8 * descriptor.minimumVisibleFilterMeters)
                              : 1.0;
    const double fadeOut = 1.0 - magmaCrustSmoothRamp(filterWidthMeters, 0.15 * descriptor.cellSizeMeters,
                                                      0.45 * descriptor.cellSizeMeters);
    const double detailVisibility = fadeIn * fadeOut;
    const double meanAgeUnit = 0.72 - 0.14 * superheatFraction;
    if (!(detailVisibility > 1.0e-4)) {
        return {0.0, 0.0, meanAgeUnit, 0.0, 0.0};
    }

    const MagmaCrustVoronoiPlateHit hit =
        evaluateVoronoiPlate3d(worldMeters, descriptor.cellSizeMeters, baseSeed ^ descriptor.seedSalt);
    const double riftHalfWidth =
        descriptor.baseRiftHalfWidthMeters * (0.86 + 0.44 * superheatFraction) * hit.widthModulation;
    const auto computeResolvedRift = [&](double sampleFilterWidthMeters) noexcept -> double {
        const double transitionMeters = std::max(0.24 * riftHalfWidth, 0.72 * sampleFilterWidthMeters);
        const double rawRift =
            1.0 - magmaCrustSmoothRamp(hit.edgeDistanceMeters, std::max(0.0, riftHalfWidth - 0.25 * transitionMeters),
                                       riftHalfWidth + transitionMeters);
        const double widthConservation =
            std::min(1.0, (2.4 * riftHalfWidth) / std::max(2.4 * riftHalfWidth, sampleFilterWidthMeters));
        const double clampedRawRift = std::clamp(rawRift, 0.0, 1.0);
        const double shapedRift =
            (clampedRawRift > 0.0 && clampedRawRift < 1.0) ? std::pow(clampedRawRift, 0.80) : clampedRawRift;
        return shapedRift * (0.68 + 0.32 * widthConservation);
    };
    const double resolvedRift = computeResolvedRift(filterWidthMeters);
    // Use a unified elevation filter width across the 0.25 m voxel <-> 0.50 m continuous-heightfield 60 m seam so
    // both sides of the seam evaluate bit-consistent basalt raft relief with zero step discontinuity.
    const double elevationFilterWidthMeters = filterWidthMeters <= 0.55 ? 0.50 : filterWidthMeters;
    const double elevationResolvedRift = elevationFilterWidthMeters == filterWidthMeters
                                             ? resolvedRift
                                             : computeResolvedRift(elevationFilterWidthMeters);

    const double effectivePeriod =
        std::max(20.0, descriptor.cyclePeriodSeconds * hit.platePeriodJitter * (1.20 - 0.40 * superheatFraction));
    const double cycle = std::fmod(hit.platePhaseUnit + std::max(0.0, elapsedSeconds) / effectivePeriod, 1.0);
    const double founderingEnd = 0.07 + 0.06 * superheatFraction;
    const double founderingPulse = magmaCrustSmoothRamp(cycle, 0.0, 0.025) *
                                   (1.0 - magmaCrustSmoothRamp(cycle, founderingEnd - 0.02, founderingEnd + 0.04));
    const double marginBias =
        0.35 + 0.65 * (1.0 - magmaCrustSmoothRamp(hit.edgeDistanceMeters, 0.05 * descriptor.cellSizeMeters,
                                                  0.28 * descriptor.cellSizeMeters));
    const double resolvedFoundering = std::clamp(
        std::max(founderingPulse * marginBias, magmaCrustSmoothRamp(cycle, 0.93, 1.0) * 0.30 * marginBias), 0.0, 1.0);
    const double coolingProgress = std::clamp((cycle - founderingEnd) / std::max(0.1, 0.93 - founderingEnd), 0.0, 1.0);
    const double shapedCooling =
        (coolingProgress > 0.0 && coolingProgress < 1.0) ? std::pow(coolingProgress, 0.45) : coolingProgress;
    const double resolvedAge = std::clamp(shapedCooling * (1.0 - 0.85 * resolvedFoundering) +
                                              0.14 * hit.plateThicknessBias + 0.08 * hit.surfaceRoughness,
                                          0.0, 1.0);

    const double rimDistance = std::abs(hit.edgeDistanceMeters - (riftHalfWidth + 0.085 * descriptor.cellSizeMeters)) /
                               (0.075 * descriptor.cellSizeMeters);
    const double buckledRim =
        rimDistance < 1.0 ? ((1.0 - rimDistance * rimDistance) * (1.0 - rimDistance * rimDistance)) : 0.0;
    const double interiorWeight =
        magmaCrustSmoothRamp(hit.edgeDistanceMeters, riftHalfWidth, riftHalfWidth + 0.12 * descriptor.cellSizeMeters);
    const double raftRelief =
        (0.44 * interiorWeight + 0.48 * buckledRim + 0.18 * interiorWeight * hit.surfaceRoughness) *
        descriptor.reliefAmplitudeMeters * (0.45 + 0.55 * resolvedAge) * (1.0 - 0.80 * resolvedFoundering);
    const double reliefVisibility =
        detailVisibility * (1.0 - magmaCrustSmoothRamp(elevationFilterWidthMeters, 0.06 * descriptor.cellSizeMeters,
                                                       0.22 * descriptor.cellSizeMeters));
    return {detailVisibility * resolvedRift, detailVisibility * resolvedFoundering,
            meanAgeUnit + detailVisibility * (resolvedAge - meanAgeUnit),
            reliefVisibility * (raftRelief - 0.36 * descriptor.reliefAmplitudeMeters * elevationResolvedRift),
            detailVisibility};
}

constexpr std::array<MagmaCrustScaleDescriptor, 4U> magmaCrustScaleCascade{{
    {10.5, 0.22, 44.0, 0.16, 0.0, 0.82, 0.35, 1.0, 0x33F1A2B4C5D6E701ULL},
    {25.0, 0.56, 62.0, 0.34, 0.0, 1.00, 1.00, 1.0, 0x1A2B3C4D5E6F7081ULL},
    {150.0, 3.20, 175.0, 0.34, 1.6, 1.00, 1.00, 0.60, 0x9E8D7C6B5A493827ULL},
    {1'150.0, 22.0, 480.0, 0.26, 20.0, 1.00, 1.00, 0.30, 0x55AA33CC11EE7799ULL},
}};

// Exact two-component visible-band (555 nm, c_2 = hc / (lambda * k_B) ~ 26,000 K) Wien photometric area average over
// chilled basalt plates (area 1 - exposedArea, crustSkinKelvin) and exposed incandescent magma (exposedArea,
// incandescentRiftKelvin). Shared identically by photometricAreaAverageOnly metering and far-LOD detail fade-out so
// luminance stays continuous across near/mid/far LOD and exposure rays.
[[nodiscard]] double computePhotometricAreaAverageTemperatureKelvin(double crustSkinKelvin,
                                                                    double incandescentRiftKelvin,
                                                                    double exposedArea) noexcept {
    constexpr double wienVisibleBandConstantKelvin = 26'000.0;
    const double safeRiftKelvin = std::max(incandescentRiftKelvin, 1.0);
    const double safeCrustKelvin = std::clamp(crustSkinKelvin, 1.0, safeRiftKelvin);
    const double clampedExposed = std::clamp(exposedArea, 0.0, 1.0);
    if (clampedExposed >= 1.0 - 1.0e-9 || safeCrustKelvin >= safeRiftKelvin - 1.0e-6) {
        return safeRiftKelvin;
    }
    if (clampedExposed <= 1.0e-9) {
        return safeCrustKelvin;
    }
    const double relativeCrustRadiance =
        std::exp(wienVisibleBandConstantKelvin * ((1.0 / safeRiftKelvin) - (1.0 / safeCrustKelvin)));
    const double effectiveAreaFactor =
        std::clamp(clampedExposed + (1.0 - clampedExposed) * relativeCrustRadiance, 1.0e-12, 1.0);
    const double denominator = 1.0 - (safeRiftKelvin * std::log(effectiveAreaFactor)) / wienVisibleBandConstantKelvin;
    if (!(denominator > 1.0e-6)) {
        return safeCrustKelvin;
    }
    return std::clamp(safeRiftKelvin / denominator, safeCrustKelvin, safeRiftKelvin);
}

} // namespace

MagmaOceanCrustSample evaluateMagmaOceanCrust(const MagmaOceanCrustQuery& query,
                                              glm::vec3 baseMatteAlbedoRgb) noexcept {
    MagmaOceanCrustSample result{0.0, static_cast<float>(std::max(0.0, query.bulkTemperatureKelvin)),
                                 baseMatteAlbedoRgb, 0.0f, 0.0f};
    if (!canEvaluateMagmaOceanCrust(query.bulkTemperatureKelvin, query.solidusTemperatureKelvin,
                                    query.liquidusTemperatureKelvin, query.mobileDepthMeters,
                                    query.hasNearbyMoltenFluid)) {
        return result;
    }

    // On static chunks crossing a lava-lake shoreline with authoritative nearby molten fluid, bilinearly interpolated
    // sub-solidus collar cells [solidus - 320 K, solidus] represent quenched solid basalt shore margins and must never
    // outshine the molten lake. Isolated dry solid rock (hasNearbyMoltenFluid == false) receives exact 0.000000 change.
    const double temperatureWeight =
        magmaCrustSmoothRamp(query.bulkTemperatureKelvin, query.solidusTemperatureKelvin,
                             query.solidusTemperatureKelvin + magmaCrustTemperatureGateSpanKelvin);
    const double depthWeight =
        magmaCrustSmoothRamp(query.mobileDepthMeters, magmaCrustMinimumDepthMeters, magmaCrustFullDepthMeters);
    const double percolationWeight =
        magmaCrustSmoothRamp(query.liquidMassFraction, std::max(0.0, query.meltPercolationThreshold - 0.02),
                             std::min(1.0, query.meltPercolationThreshold + 0.08));
    const double crustWeight = temperatureWeight * depthWeight * percolationWeight;
    const double quenchedCollarWeight =
        query.hasNearbyMoltenFluid
            ? magmaCrustSmoothRamp(query.bulkTemperatureKelvin,
                                   query.solidusTemperatureKelvin - magmaCrustQuenchedCollarSpanKelvin,
                                   query.solidusTemperatureKelvin - 60.0) *
                  (1.0 - crustWeight)
            : 0.0;
    const double quenchedCollarTargetKelvin =
        std::min(0.457 * query.solidusTemperatureKelvin, query.bulkTemperatureKelvin);
    const double baseBeforeCrustKelvin =
        query.bulkTemperatureKelvin +
        quenchedCollarWeight * std::min(0.0, quenchedCollarTargetKelvin - query.bulkTemperatureKelvin);
    constexpr glm::vec3 chilledBasaltAlbedoRgb{0.048f, 0.045f, 0.043f};
    if (!(crustWeight > 0.0)) {
        if (quenchedCollarWeight > 0.0) {
            result.surfaceTemperatureKelvin = static_cast<float>(std::max(1.0, baseBeforeCrustKelvin));
            result.matteAlbedoRgb =
                glm::mix(baseMatteAlbedoRgb, chilledBasaltAlbedoRgb, static_cast<float>(0.65 * quenchedCollarWeight));
            result.crustActivityWeight = static_cast<float>(quenchedCollarWeight);
        }
        return result;
    }

    const double superheatFraction =
        std::clamp((query.bulkTemperatureKelvin - query.solidusTemperatureKelvin) /
                       std::max(1.0, query.liquidusTemperatureKelvin - query.solidusTemperatureKelvin),
                   0.0, 1.0);
    // Preserve chilled basaltic crust plates ("kry") across 1,500..2,600 K, then smoothly melt out all solid plates
    // across 2,600..3,200 K so supercritical magma oceans (3,200..4,000 K) expose 100% bare incandescent magma
    // consistent with silicate-vapor radiative transfer.
    const double superheatedMeltoutFraction =
        magmaCrustSmoothRamp(query.bulkTemperatureKelvin, magmaCrustSuperheatedMeltoutStartKelvin,
                             magmaCrustSuperheatedMeltoutCompleteKelvin);
    const double platePersistenceWeight = 1.0 - superheatedMeltoutFraction;
    constexpr glm::vec3 hotMagmaScoriaAlbedoRgb{0.064f, 0.053f, 0.047f};
    const double baseExposedArea = std::clamp(0.11 + 0.11 * superheatFraction, 0.05, 0.25);
    const double exposedArea = baseExposedArea + superheatedMeltoutFraction * (1.0 - baseExposedArea);
    const double incandescentRiftKelvin = query.bulkTemperatureKelvin * (0.95 + 0.05 * superheatFraction);
    const double baseChilledFloorKelvin =
        std::min(query.solidusTemperatureKelvin * (0.436 + 0.100 * superheatFraction), incandescentRiftKelvin);
    const double baseYoungCrustCeilingKelvin =
        std::min(query.solidusTemperatureKelvin * (0.650 + 0.150 * superheatFraction), incandescentRiftKelvin);
    const double chilledFloorKelvin =
        baseChilledFloorKelvin + superheatedMeltoutFraction * (incandescentRiftKelvin - baseChilledFloorKelvin);
    const double youngCrustCeilingKelvin =
        baseYoungCrustCeilingKelvin +
        superheatedMeltoutFraction * (incandescentRiftKelvin - baseYoungCrustCeilingKelvin);
    const double meanAgeUnit = 0.72 - 0.14 * superheatFraction;
    const double meanCrustSkinKelvin =
        youngCrustCeilingKelvin - meanAgeUnit * (youngCrustCeilingKelvin - chilledFloorKelvin);
    const double photometricMeanKelvin =
        computePhotometricAreaAverageTemperatureKelvin(meanCrustSkinKelvin, incandescentRiftKelvin, exposedArea);
    if (query.photometricAreaAverageOnly || platePersistenceWeight <= 1.0e-5) {
        const float crustWeightFloat = static_cast<float>(std::max(crustWeight, 0.65 * quenchedCollarWeight));
        result.surfaceTemperatureKelvin = static_cast<float>(
            std::max(1.0, baseBeforeCrustKelvin + crustWeight * (photometricMeanKelvin - baseBeforeCrustKelvin)));
        result.matteAlbedoRgb =
            glm::mix(baseMatteAlbedoRgb,
                     glm::mix(chilledBasaltAlbedoRgb, hotMagmaScoriaAlbedoRgb, static_cast<float>(exposedArea)),
                     crustWeightFloat);
        result.crustActivityWeight = crustWeightFloat;
        result.exposedMagmaFraction = static_cast<float>(exposedArea);
        return result;
    }

    const glm::dvec3 worldMeters = query.surfaceDirectionUnit * std::max(query.planetRadiusMeters, 10'000.0);
    const double filterWidthMeters = std::max(0.25, query.filterWidthMeters);
    const std::uint64_t seed = query.worldCrustSeed != 0U ? query.worldCrustSeed : 0x4D41474D413031ULL;

    double visibilitySum = 0.0, combinedRift = 0.0, weightedFoundering = 0.0, weightedAge = 0.0,
           attributeWeightSum = 0.0, totalElevationDelta = 0.0;
    for (const MagmaCrustScaleDescriptor& descriptor : magmaCrustScaleCascade) {
        const MagmaCrustScaleEvaluation evaluated = evaluateSingleCrustScale(
            worldMeters, descriptor, superheatFraction, query.elapsedSeconds, filterWidthMeters, seed);
        visibilitySum += evaluated.detailVisibility;
        combinedRift = std::max(combinedRift, descriptor.riftCombineWeight * evaluated.riftFactor);
        const double attributeWeight = descriptor.founderingAndAgeWeight * evaluated.detailVisibility;
        weightedFoundering += attributeWeight * evaluated.founderingHotFraction;
        weightedAge += attributeWeight * evaluated.slabCrustAgeUnit;
        attributeWeightSum += attributeWeight;
        totalElevationDelta += descriptor.reliefCombineWeight * evaluated.elevationDeltaMeters;
    }

    const double combinedFoundering =
        attributeWeightSum > 1.0e-5 ? std::clamp(weightedFoundering / attributeWeightSum, 0.0, 1.0) : 0.0;
    const double combinedAge =
        attributeWeightSum > 1.0e-5 ? std::clamp(weightedAge / attributeWeightSum, 0.0, 1.0) : meanAgeUnit;
    const double crustSkinKelvin =
        youngCrustCeilingKelvin - combinedAge * (youngCrustCeilingKelvin - chilledFloorKelvin);
    const double baseFounderingTargetKelvin = query.bulkTemperatureKelvin * (0.86 + 0.09 * superheatFraction);
    const double founderingTargetKelvin =
        baseFounderingTargetKelvin + superheatedMeltoutFraction * (incandescentRiftKelvin - baseFounderingTargetKelvin);
    const double founderingKelvin =
        crustSkinKelvin + combinedFoundering * std::max(0.0, founderingTargetKelvin - crustSkinKelvin);
    const double resolvedTemperatureKelvin =
        founderingKelvin +
        std::clamp(combinedRift, 0.0, 1.0) * std::max(0.0, incandescentRiftKelvin - founderingKelvin);

    const double clampedVisibility = std::clamp(visibilitySum, 0.0, 1.0);
    double targetTemperatureKelvin = resolvedTemperatureKelvin;
    if (clampedVisibility < 1.0) {
        // Blend far-LOD samples directly to the same 555 nm Wien photometric mean used by exposure metering so
        // brightness stays invariant across LOD transitions with zero 23x-168x luminance cliff.
        targetTemperatureKelvin =
            photometricMeanKelvin + clampedVisibility * (resolvedTemperatureKelvin - photometricMeanKelvin);
    }
    const double finalTemperatureKelvin =
        baseBeforeCrustKelvin + crustWeight * (targetTemperatureKelvin - baseBeforeCrustKelvin);

    const double localExposedMagma = std::clamp(std::max(combinedRift, combinedFoundering), 0.0, 1.0);
    const double visibilityBlendedExposedMagma = exposedArea + clampedVisibility * (localExposedMagma - exposedArea);
    const float exposedMagma = static_cast<float>(std::clamp(
        visibilityBlendedExposedMagma + superheatedMeltoutFraction * (1.0 - visibilityBlendedExposedMagma), 0.0, 1.0));
    const float crustWeightFloat = static_cast<float>(std::max(crustWeight, 0.65 * quenchedCollarWeight));
    result.elevationDeltaMeters = crustWeight * platePersistenceWeight * totalElevationDelta;
    result.surfaceTemperatureKelvin = static_cast<float>(std::max(1.0, finalTemperatureKelvin));
    result.matteAlbedoRgb = glm::mix(
        baseMatteAlbedoRgb, glm::mix(chilledBasaltAlbedoRgb, hotMagmaScoriaAlbedoRgb, exposedMagma), crustWeightFloat);
    result.crustActivityWeight = crustWeightFloat;
    result.exposedMagmaFraction = exposedMagma;
    return result;
}

namespace {

struct SolidifiedBasaltScaleDescriptor {
    double cellSizeMeters;
    double riftHalfWidthMeters;
    double reliefAmplitudeMeters;
    double albedoWeight;
    std::uint64_t seedSalt;
};

// Reuses the exact 3D warped Voronoi plate seed salts from magmaCrustScaleCascade so molten magma-ocean rafts freeze
// in place as cold fractured basalt plates, buckled pressure ridges, and sweeping mare wrinkle ridges (Hon et al.
// 1994; Keszthelyi & Denlinger 1996, with DeRivean multi-scale morphological amplitudes documented in docs/credits.md).
constexpr std::array<SolidifiedBasaltScaleDescriptor, 4U> solidifiedBasaltScaleCascade{{
    {10.5, 0.28, 0.42, 0.55, 0x33F1A2B4C5D6E701ULL},
    {25.0, 0.68, 1.00, 0.70, 0x1A2B3C4D5E6F7081ULL},
    {150.0, 3.60, 2.60, 0.45, 0x9E8D7C6B5A493827ULL},
    {1'150.0, 24.0, 5.80, 0.25, 0x55AA33CC11EE7799ULL},
}};

} // namespace

SolidifiedBasaltCrustSample evaluateSolidifiedBasaltCrust(glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
                                                          std::uint64_t worldCrustSeed, double solidifiedWeight,
                                                          glm::vec3 baseMatteAlbedoRgb, double filterWidthMeters,
                                                          bool elevationOnly) noexcept {
    SolidifiedBasaltCrustSample result{0.0, baseMatteAlbedoRgb};
    const double clampedWeight = std::clamp(solidifiedWeight, 0.0, 1.0);
    if (!(clampedWeight > 1.0e-4)) {
        return result;
    }

    // Evaluate elevationDeltaMeters with a strictly resolution-independent canonical 0.25 m filter width so shared
    // even border vertices across every quadtree heightfield LOD seam (8 m..8192 m) and all authoritative datum /
    // collision samplers agree bit-for-bit (zero geometric cracks), while band-limiting optical albedo modulation by
    // effectiveAlbedoFilterWidthMeters to prevent high-frequency texture aliasing on coarse far terrain.
    constexpr double canonicalElevationFilterWidthMeters = 0.25;
    const double effectiveAlbedoFilterWidthMeters = filterWidthMeters <= 0.55 ? 0.25 : filterWidthMeters;
    const glm::dvec3 worldMeters = surfaceDirectionUnit * std::max(planetRadiusMeters, 10'000.0);
    const std::uint64_t seed = worldCrustSeed != 0U ? worldCrustSeed : 0x4D41474D413031ULL;

    double totalElevationDeltaMeters = 0.0;
    double seamDarkeningAccumulation = 0.0;
    double rimExposureAccumulation = 0.0;
    double slabToneAccumulation = 0.0;
    double albedoWeightSum = 0.0;

    for (const SolidifiedBasaltScaleDescriptor& descriptor : solidifiedBasaltScaleCascade) {
        const MagmaCrustVoronoiPlateHit hit =
            evaluateVoronoiPlate3d(worldMeters, descriptor.cellSizeMeters, seed ^ descriptor.seedSalt);
        const double riftHalfWidth = descriptor.riftHalfWidthMeters * hit.widthModulation;
        const double elevationTransitionMeters =
            std::max(0.24 * riftHalfWidth, 0.65 * canonicalElevationFilterWidthMeters);
        const double rawRift =
            1.0 - magmaCrustSmoothRamp(hit.edgeDistanceMeters,
                                       std::max(0.0, riftHalfWidth - 0.25 * elevationTransitionMeters),
                                       riftHalfWidth + elevationTransitionMeters);
        const double resolvedRift = std::clamp(rawRift, 0.0, 1.0);
        const double rimDistance =
            std::abs(hit.edgeDistanceMeters - (riftHalfWidth + 0.085 * descriptor.cellSizeMeters)) /
            (0.075 * descriptor.cellSizeMeters);
        const double buckledRim =
            rimDistance < 1.0 ? ((1.0 - rimDistance * rimDistance) * (1.0 - rimDistance * rimDistance)) : 0.0;
        const double interiorWeight = magmaCrustSmoothRamp(hit.edgeDistanceMeters, riftHalfWidth,
                                                           riftHalfWidth + 0.12 * descriptor.cellSizeMeters);

        // Near-zero-mean slab morphology ([-7.37 m, +7.88 m] worst-case envelope across 4 scales): raised buckled
        // pressure rims + terraced plate interiors - recessed quenched seams.
        const double normalizedRelief =
            (0.34 * interiorWeight + 0.58 * buckledRim +
             interiorWeight * (0.14 * hit.plateThicknessBias + 0.12 * hit.surfaceRoughness)) -
            0.46 * resolvedRift - 0.29;
        totalElevationDeltaMeters += descriptor.reliefAmplitudeMeters * normalizedRelief;

        if (!elevationOnly) {
            const double albedoFadeOut =
                1.0 - magmaCrustSmoothRamp(effectiveAlbedoFilterWidthMeters, 0.14 * descriptor.cellSizeMeters,
                                           0.42 * descriptor.cellSizeMeters);
            if (albedoFadeOut > 1.0e-4) {
                const double scaleAlbedoWeight = albedoFadeOut * descriptor.albedoWeight;
                seamDarkeningAccumulation = std::max(seamDarkeningAccumulation, scaleAlbedoWeight * resolvedRift);
                rimExposureAccumulation = std::max(rimExposureAccumulation, scaleAlbedoWeight * buckledRim);
                slabToneAccumulation +=
                    scaleAlbedoWeight * (0.09 * hit.plateThicknessBias + 0.06 * hit.surfaceRoughness) * interiorWeight;
                albedoWeightSum += scaleAlbedoWeight;
            }
        }
    }

    result.elevationDeltaMeters = clampedWeight * totalElevationDeltaMeters;
    if (!elevationOnly && albedoWeightSum > 1.0e-5) {
        const double slabToneDelta = std::clamp(slabToneAccumulation / albedoWeightSum, -0.14, 0.14);
        const double seamFactor = 1.0 - 0.40 * std::clamp(seamDarkeningAccumulation, 0.0, 1.0);
        const double rimFactor = 1.0 - 0.16 * std::clamp(rimExposureAccumulation, 0.0, 1.0);
        const float modulatedScale =
            static_cast<float>(std::clamp((1.0 + slabToneDelta) * seamFactor * rimFactor, 0.50, 1.18));
        const glm::vec3 frozenBasaltAlbedo =
            glm::clamp(baseMatteAlbedoRgb * modulatedScale, glm::vec3{0.015f}, glm::vec3{0.95f});
        result.matteAlbedoRgb = glm::mix(baseMatteAlbedoRgb, frozenBasaltAlbedo, static_cast<float>(clampedWeight));
    }
    return result;
}

} // namespace derivean::engine::surfaceExplorer
