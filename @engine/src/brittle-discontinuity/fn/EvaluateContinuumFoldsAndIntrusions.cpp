#include "brittle-discontinuity/fn/EvaluateContinuumFoldsAndIntrusions.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::brittleDiscontinuity {

double evaluateBiotDominantFoldWavelengthMeters(double competentLayerThicknessMeters,
                                                double effectiveLayerViscosityContrast) noexcept {
    const double safeThicknessMeters = std::max(competentLayerThicknessMeters, 50.0);
    const double clampedContrast =
        std::clamp(effectiveLayerViscosityContrast, minimumFoldViscosityContrast, maximumFoldViscosityContrast);
    // Biot (1961) Eq. 3.10 dominant wavelength for a viscous layer embedded in a less viscous continuum.
    const double rawWavelengthMeters = 2.0 * std::numbers::pi * safeThicknessMeters * std::cbrt(clampedContrast / 6.0);
    return std::clamp(rawWavelengthMeters, minimumFoldWavelengthMeters, maximumFoldWavelengthMeters);
}

ContinuumFoldField evaluateContinuumFoldFieldWithCache(const TectonicStrainRegimeInput& regimeInput,
                                                       const TileStructuralShellCache* foldShellCache) noexcept {
    ContinuumFoldField evaluation{};
    const double competentThicknessMeters = std::clamp(0.08 * regimeInput.crustalThicknessMeters, 200.0, 2'400.0);
    evaluation.dominantWavelengthMeters =
        evaluateBiotDominantFoldWavelengthMeters(competentThicknessMeters, regimeInput.effectiveLayerViscosityContrast);

    const double compressionalRatio =
        std::max(0.0, regimeInput.signedHorizontalConvergencePerSecond) / referenceConvergenceRatePerSecond;
    const double compressionGate = evaluateSmoothRamp(0.05, 1.5, compressionalRatio);
    const double coherenceGate = evaluateSmoothRamp(0.10, 0.55, regimeInput.strikeCoherenceFraction);
    const double foldActivity = compressionGate * coherenceGate;
    if (!(foldActivity > 0.0)) {
        return evaluation;
    }

    const double safeRadiusMeters = std::max(regimeInput.planetRadiusMeters, minimumPlanetRadiusMeters);
    const glm::dvec3 queryOriginUnit =
        normalizeDirectionOrFallback(regimeInput.crustMaterialOriginDirection, glm::dvec3{0.0, 1.0, 0.0});
    const glm::dvec3 queryShellPositionMeters = queryOriginUnit * safeRadiusMeters;
    glm::dvec3 strikeUnit{};
    glm::dvec3 crossStrikeUnit{};
    glm::dvec3 radialUpUnit{};
    buildRightHandedTangentBasis(queryOriginUnit, regimeInput.principalStrikeUnitDirection, strikeUnit, crossStrikeUnit,
                                 radialUpUnit);

    const double waveNumberPerMeter = (2.0 * std::numbers::pi) / evaluation.dominantWavelengthMeters;
    const double targetLimbDipRadians = maximumFoldLimbDipRadians * foldActivity;
    const double rawAmplitudeMeters = std::tan(targetLimbDipRadians) / waveNumberPerMeter;
    const double boundedAmplitudeMeters = std::min(rawAmplitudeMeters, foldAmplitudeLimitingMeters);

    const std::uint64_t effectiveSeed =
        (regimeInput.worldSeed != 0U ? regimeInput.worldSeed : defaultStructuralSeed) ^ foldLatticeSeedSalt;
    double weightedCosineSum = 0.0;
    double weightedSineSum = 0.0;
    double weightSquaredSum = 0.0;

    const auto accumulateFoldSite = [&](const StructuralShellSite& site) noexcept {
        const glm::dvec3 offsetMeters = queryShellPositionMeters - site.positionMeters;
        const double distanceMeters = glm::length(offsetMeters);
        const double kernelWeight =
            evaluateFlatTopCompactEnvelope(distanceMeters, 0.25 * foldSupportRadiusMeters, foldSupportRadiusMeters);
        if (!(kernelWeight > 0.0)) {
            return;
        }
        const double crossStrikeDistanceMeters = glm::dot(offsetMeters, crossStrikeUnit);
        const double phaseRadians = waveNumberPerMeter * crossStrikeDistanceMeters;
        // Even cosine preserves 180-degree nematic strike-flip invariance across lattice sites.
        const double harmonicFactor = 0.85 + 0.30 * extractNormalizedUnitSample(site.deterministicHashBits, 48U);
        weightedCosineSum += kernelWeight * std::cos(phaseRadians * harmonicFactor);
        weightedSineSum += kernelWeight * harmonicFactor * std::sin(phaseRadians * harmonicFactor);
        weightSquaredSum += kernelWeight * kernelWeight;
    };
    if (foldShellCache != nullptr) {
        foldShellCache->visitNeighborhood(queryShellPositionMeters, accumulateFoldSite);
    } else {
        visitStructuralShellNeighborhood(queryShellPositionMeters, foldLatticeSpacingMeters, safeRadiusMeters,
                                         effectiveSeed, accumulateFoldSite);
    }

    if (!(weightSquaredSum > 0.0)) {
        return evaluation;
    }

    constexpr double foldNormalizationFloor = 0.0625;
    const double inverseNormalization = 1.0 / std::sqrt(weightSquaredSum + foldNormalizationFloor);
    const double normalizedCosine = std::clamp(weightedCosineSum * inverseNormalization, -1.0, 1.0);
    const double normalizedDerivativeSlope =
        std::clamp(-weightedSineSum * inverseNormalization, -1.5, 1.5) * waveNumberPerMeter * boundedAmplitudeMeters;

    evaluation.foldAmplitudeMeters = boundedAmplitudeMeters;
    evaluation.anticlinePhaseCosine = normalizedCosine;
    evaluation.stratigraphicVerticalWarpMeters = boundedAmplitudeMeters * normalizedCosine;
    evaluation.localLimbDipRadians = std::atan(std::abs(normalizedDerivativeSlope));
    // Shortening horizontal shift perpendicular to strike concentrates material beneath fold hinges.
    const double horizontalShiftMeters =
        0.22 * boundedAmplitudeMeters * std::clamp(-weightedSineSum * inverseNormalization, -1.0, 1.0);
    evaluation.horizontalShorteningShiftMeters = crossStrikeUnit * horizontalShiftMeters;
    return evaluation;
}

ContinuumFoldField evaluateContinuumFoldField(const TectonicStrainRegimeInput& regimeInput) noexcept {
    return evaluateContinuumFoldFieldWithCache(regimeInput, nullptr);
}

CrossCuttingIntrusionBody evaluateCrossCuttingIntrusionFieldWithCache(
    const TectonicStrainRegimeInput& regimeInput, const TileStructuralShellCache* intrusionShellCache) noexcept {
    CrossCuttingIntrusionBody bestBody{};
    const double meltPotential = std::clamp(regimeInput.meltIntrusionPotentialFraction, 0.0, 1.0);
    const double meltActivityGate = evaluateSmoothRamp(0.02, 0.14, meltPotential);
    if (!(meltActivityGate > 0.0)) {
        return bestBody;
    }

    const double safeRadiusMeters = std::max(regimeInput.planetRadiusMeters, minimumPlanetRadiusMeters);
    const glm::dvec3 queryOriginUnit =
        normalizeDirectionOrFallback(regimeInput.crustMaterialOriginDirection, glm::dvec3{0.0, 1.0, 0.0});
    const glm::dvec3 queryShellPositionMeters = queryOriginUnit * safeRadiusMeters;
    const double verticalOffsetMeters = regimeInput.elevationMeters - regimeInput.referenceDatumElevationMeters;

    const std::uint64_t effectiveSeed =
        (regimeInput.worldSeed != 0U ? regimeInput.worldSeed : defaultStructuralSeed) ^ intrusionLatticeSeedSalt;

    const auto accumulateIntrusionSite = [&](const StructuralShellSite& site) noexcept {
        const double spawnThreshold = 0.12 + 0.36 * meltPotential;
        const double spawnSelector = extractNormalizedUnitSample(site.deterministicHashBits, 48U);
        const double spawnGate = evaluateSmoothRamp(0.0, 0.08, spawnThreshold - spawnSelector);
        if (!(spawnGate > 0.0)) {
            return;
        }
        const glm::dvec3 offsetMeters = queryShellPositionMeters - site.positionMeters;
        const double radialDistanceMeters = glm::length(offsetMeters);
        const double supportWeight = evaluateFlatTopCompactEnvelope(
            radialDistanceMeters, 0.55 * intrusionSupportRadiusMeters, intrusionSupportRadiusMeters);
        const double effectiveSiteWeight = supportWeight * meltActivityGate * spawnGate;
        if (!(effectiveSiteWeight > 0.0)) {
            return;
        }

        const std::uint64_t secondaryHash =
            finalizeDeterministicBitMix(site.deterministicHashBits ^ 0x517CC1B727220A95ULL);
        const bool isConduit = extractNormalizedUnitSample(secondaryHash, 0U) < 0.35;
        glm::dvec3 strikeUnit{};
        glm::dvec3 crossStrikeUnit{};
        glm::dvec3 radialUpUnit{};
        buildRightHandedTangentBasis(site.originUnitDirection, regimeInput.principalStrikeUnitDirection, strikeUnit,
                                     crossStrikeUnit, radialUpUnit);

        double signedWallDistanceMeters = 1.0e9;
        double aureoleWidthMeters = 1.0;
        glm::dvec3 wallNormalUnit{0.0, 0.0, 0.0};

        if (isConduit) {
            const double conduitRadiusMeters =
                minimumConduitRadiusMeters + (maximumConduitRadiusMeters - minimumConduitRadiusMeters) *
                                                 extractNormalizedUnitSample(secondaryHash, 16U);
            const glm::dvec3 tangentOffset = offsetMeters - radialUpUnit * glm::dot(offsetMeters, radialUpUnit);
            const double horizontalDistanceMeters = glm::length(tangentOffset);
            signedWallDistanceMeters = horizontalDistanceMeters - conduitRadiusMeters;
            aureoleWidthMeters = conduitRadiusMeters * contactAureoleWidthMultiplier;
            wallNormalUnit =
                horizontalDistanceMeters > 1.0e-6 ? (tangentOffset / horizontalDistanceMeters) : crossStrikeUnit;
        } else {
            const double sheetHalfThicknessMeters =
                minimumSheetHalfThicknessMeters + (maximumSheetHalfThicknessMeters - minimumSheetHalfThicknessMeters) *
                                                      extractNormalizedUnitSample(secondaryHash, 16U);
            const double sheetHalfLengthMeters =
                minimumSheetAlongStrikeHalfLengthMeters +
                (maximumSheetAlongStrikeHalfLengthMeters - minimumSheetAlongStrikeHalfLengthMeters) *
                    extractNormalizedUnitSample(secondaryHash, 32U);
            // Steeply dipping cross-cutting intrusive sheet (78-88 degrees) cutting across older strata.
            const double tiltSlope = (extractNormalizedUnitSample(secondaryHash, 48U) - 0.5) * 0.35;
            const double crossDistance = glm::dot(offsetMeters, crossStrikeUnit) - verticalOffsetMeters * tiltSlope;
            const double alongDistance = std::abs(glm::dot(offsetMeters, strikeUnit));
            const double tipExcess = std::max(0.0, alongDistance - sheetHalfLengthMeters);
            const double crossExcess = std::abs(crossDistance) - sheetHalfThicknessMeters;
            signedWallDistanceMeters =
                tipExcess > 0.0 ? std::hypot(std::max(0.0, crossExcess), tipExcess) : crossExcess;
            aureoleWidthMeters = sheetHalfThicknessMeters * contactAureoleWidthMultiplier;
            wallNormalUnit = crossDistance >= 0.0 ? crossStrikeUnit : -crossStrikeUnit;
        }

        if (signedWallDistanceMeters >= aureoleWidthMeters) {
            return;
        }

        const double occupancy = signedWallDistanceMeters <= 0.0
                                     ? effectiveSiteWeight
                                     : effectiveSiteWeight * (1.0 - evaluateSmoothRamp(0.0, 0.15 * aureoleWidthMeters,
                                                                                       signedWallDistanceMeters));
        const double aureoleEnvelope =
            signedWallDistanceMeters <= 0.0
                ? effectiveSiteWeight
                : effectiveSiteWeight *
                      evaluateFlatTopCompactEnvelope(signedWallDistanceMeters, 0.0, aureoleWidthMeters);
        const double cementationBoost =
            std::clamp(maximumContactAureoleCementationBoost * meltPotential * aureoleEnvelope, 0.0,
                       maximumContactAureoleCementationBoost);

        if (signedWallDistanceMeters < bestBody.signedWallDistanceMeters) {
            bestBody.signedWallDistanceMeters = signedWallDistanceMeters;
            bestBody.wallNormalUnitDirection = wallNormalUnit;
            bestBody.isCylindricalConduit = isConduit;
        }
        bestBody.intrusionOccupancyFraction = std::max(bestBody.intrusionOccupancyFraction, occupancy);
        bestBody.contactAureoleFraction = std::max(bestBody.contactAureoleFraction, aureoleEnvelope);
        bestBody.contactCementationBoost = std::max(bestBody.contactCementationBoost, cementationBoost);
    };
    if (intrusionShellCache != nullptr) {
        intrusionShellCache->visitNeighborhood(queryShellPositionMeters, accumulateIntrusionSite);
    } else {
        visitStructuralShellNeighborhood(queryShellPositionMeters, intrusionLatticeSpacingMeters, safeRadiusMeters,
                                         effectiveSeed, accumulateIntrusionSite);
    }

    return bestBody;
}

CrossCuttingIntrusionBody evaluateCrossCuttingIntrusionField(const TectonicStrainRegimeInput& regimeInput) noexcept {
    return evaluateCrossCuttingIntrusionFieldWithCache(regimeInput, nullptr);
}

} // namespace derivean::engine::brittleDiscontinuity
