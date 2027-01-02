// Cohesive regional archetype erosion, transition smoothness, adaptive inverse-temperature, and moraine-weight
// regression checks (271 lines).
#pragma once

#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalOrogenicAndGlacialProjections.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/fn/InternalRegionalArchetypeScoring.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionFlutes.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyErodedReliefAndSharpGeologicalTransitions() {
    using namespace terrainArchetypes;

    // 1. Orogenic analytical fall-line gullies, rock buttresses, Nyquist cutoff & channeled snow couloir contrast.
    WorldArchetypeContext alpineContext{};
    alpineContext.unitDirection = core::normalizeVector(core::Vector3Double{0.48, 0.72, 0.50});
    alpineContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    alpineContext.elevationMeters = 2'150.0;
    alpineContext.solidSeabedElevationMeters = 2'150.0;
    alpineContext.worldPositionMeters = makeRadialQueryPosition(alpineContext, 0.0);
    alpineContext.crustalTotalThicknessMeters = 46'000.0;
    alpineContext.brittleDamage = 0.42;
    alpineContext.localSlopeGradient = 0.14;
    alpineContext.surfaceTemperatureKelvin = 273.2;
    alpineContext.snowMassKilogramsPerSquareMeter = 180.0;
    alpineContext.felsicFraction = 0.78;
    alpineContext.basaltFraction = 0.14;
    alpineContext.carbonateFraction = 0.08;
    alpineContext.planetSeed = 202604U;

    const auto& orogenicFrames = terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(alpineContext.planetSeed);
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(alpineContext.unitDirection, eastTangent, northTangent);
    double peakCouloirConcavity = 0.0;
    double peakButtressExposure = 0.0;
    double horizonCouloirLeak = 0.0;
    for (int offsetMeters = -1'200; offsetMeters <= 1'200; offsetMeters += 80) {
        const core::Vector3Double direction = core::normalizeVector(core::addVectors(
            alpineContext.unitDirection,
            core::scaleVector(eastTangent, static_cast<double>(offsetMeters) / alpineContext.planetRadiusMeters)));
        const auto axisWeights = terrainArchetypes::detail::computeOrogenicAxisWeights(
            direction, alpineContext.tectonicStrikeWorldUnit, orogenicFrames);
        const auto finePoint = terrainArchetypes::detail::evaluateOrogenicReliefPoint(direction, alpineContext, 4.0,
                                                                                      orogenicFrames, axisWeights);
        const auto horizonPoint = terrainArchetypes::detail::evaluateOrogenicReliefPoint(
            direction, alpineContext, 4'096.0, orogenicFrames, axisWeights);
        peakCouloirConcavity = std::max(peakCouloirConcavity, finePoint.couloirConcavity);
        peakButtressExposure = std::max(peakButtressExposure, finePoint.buttressExposure);
        horizonCouloirLeak = std::max(horizonCouloirLeak, horizonPoint.couloirConcavity);
    }

    const double flankElevationMeters = alpineContext.elevationMeters + 380.0;
    const core::Vector3Double flankPosition =
        core::scaleVector(alpineContext.unitDirection, alpineContext.planetRadiusMeters + flankElevationMeters);
    const auto couloirMatter = terrainArchetypes::detail::projectOrogenicFoldBeltSurfaceMatter(
        flankPosition, flankElevationMeters, 0.61,
        terrainArchetypes::detail::OrogenicReliefPointSample{.couloirConcavity = 0.85, .buttressExposure = 0.0},
        alpineContext);
    const auto buttressMatter = terrainArchetypes::detail::projectOrogenicFoldBeltSurfaceMatter(
        flankPosition, flankElevationMeters, 0.61,
        terrainArchetypes::detail::OrogenicReliefPointSample{.couloirConcavity = 0.0, .buttressExposure = 0.85},
        alpineContext);

    if (!(peakCouloirConcavity > 0.35 && peakButtressExposure > 0.35 && horizonCouloirLeak < 1.0e-6 &&
          couloirMatter.snowIceCoverFraction > buttressMatter.snowIceCoverFraction + 0.45f)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: eroded alpine gully/couloir check failed "
                     "(couloir=%.2f buttress=%.2f horizon=%.4f snowC=%.2f snowB=%.2f)\n",
                     peakCouloirConcavity, peakButtressExposure, horizonCouloirLeak, couloirMatter.snowIceCoverFraction,
                     buttressMatter.snowIceCoverFraction);
        return false;
    }

    // 2. Stratified canyon macro rock-buttress spurs, rim alcoves (460/185/86 m), coalescing talus fans, and
    //    Nyquist/boundary bounds (sub-50 m vertical flutes are delegated to world-locked 5.88 m Live Meso per #816).
    const auto& canyonFrames =
        terrainArchetypes::detail::buildGlobalIcosahedralAxisFrames(alpineContext.planetSeed ^ 0x5354524154494632ULL);
    double peakVerticalFlute = 0.0;
    double peakAlcoveReEntrant = 0.0;
    double peakWallCoordinateDelta = 0.0;
    double peakTalusDepositMeters = 0.0;
    double peakTalusWeight = 0.0;
    double plateauRimLeakMeters = 0.0;
    double gorgeFloorLeakMeters = 0.0;
    double horizonWallDeltaLeak = 0.0;
    for (int sampleStep = 0; sampleStep < 48; ++sampleStep) {
        const core::Vector3Double direction = core::normalizeVector(core::addVectors(
            alpineContext.unitDirection,
            core::scaleVector(northTangent, static_cast<double>(sampleStep * 45) / alpineContext.planetRadiusMeters)));
        const core::Vector3Double surfaceMeters = core::scaleVector(direction, alpineContext.planetRadiusMeters);
        const auto cliffSample = terrainArchetypes::detail::evaluateStratifiedIncisionWallSculpting(
            surfaceMeters, 0.42, 1.0, 2.0, canyonFrames, alpineContext.planetSeed);
        const auto benchSample = terrainArchetypes::detail::evaluateStratifiedIncisionWallSculpting(
            surfaceMeters, 0.30, 1.0, 2.0, canyonFrames, alpineContext.planetSeed);
        const auto rimSample = terrainArchetypes::detail::evaluateStratifiedIncisionWallSculpting(
            surfaceMeters, 0.96, 1.0, 2.0, canyonFrames, alpineContext.planetSeed);
        const auto floorSample = terrainArchetypes::detail::evaluateStratifiedIncisionWallSculpting(
            surfaceMeters, 0.02, 1.0, 2.0, canyonFrames, alpineContext.planetSeed);
        const auto horizonSample = terrainArchetypes::detail::evaluateStratifiedIncisionWallSculpting(
            surfaceMeters, 0.42, 1.0, 4'096.0, canyonFrames, alpineContext.planetSeed);
        peakVerticalFlute = std::max(peakVerticalFlute, cliffSample.verticalFluteMask);
        peakAlcoveReEntrant = std::max(peakAlcoveReEntrant, cliffSample.alcoveReEntrantMask);
        peakWallCoordinateDelta = std::max(peakWallCoordinateDelta, std::abs(cliffSample.wallCoordinateDelta));
        peakTalusDepositMeters = std::max(peakTalusDepositMeters, benchSample.talusFanDepositMeters);
        peakTalusWeight = std::max(peakTalusWeight, benchSample.talusFanWeight);
        plateauRimLeakMeters = std::max(plateauRimLeakMeters, std::abs(rimSample.talusFanDepositMeters));
        gorgeFloorLeakMeters = std::max(gorgeFloorLeakMeters, std::abs(floorSample.talusFanDepositMeters));
        horizonWallDeltaLeak = std::max(horizonWallDeltaLeak, std::abs(horizonSample.wallCoordinateDelta));
    }
    if (!(peakAlcoveReEntrant > 0.35 && peakWallCoordinateDelta > 0.02 && peakVerticalFlute == 0.0 &&
          peakTalusDepositMeters > 10.0 && peakTalusWeight > 0.35 && plateauRimLeakMeters < 1.0e-6 &&
          gorgeFloorLeakMeters < 1.0e-6 && horizonWallDeltaLeak < 1.0e-6)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: canyon buttress/alcove/talus check failed "
                     "(alcove=%.2f wallDelta=%.3f flute=%.2f talusM=%.1f talusW=%.2f rim=%.4f floor=%.4f "
                     "horizon=%.4f)\n",
                     peakAlcoveReEntrant, peakWallCoordinateDelta, peakVerticalFlute, peakTalusDepositMeters,
                     peakTalusWeight, plateauRimLeakMeters, gorgeFloorLeakMeters, horizonWallDeltaLeak);
        return false;
    }

    // 3. Sharp C1 domain-warped geological transition blending across a mountain-canyon contact transect.
    WorldArchetypeContext transitionContext{};
    transitionContext.unitDirection = core::normalizeVector(core::Vector3Double{0.999, -0.0124, -0.0372});
    transitionContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    transitionContext.surfaceTemperatureKelvin = 289.7;
    transitionContext.coarseSiliciclasticThicknessMeters = 135.0;
    transitionContext.fineSiliciclasticThicknessMeters = 125.0;
    transitionContext.carbonateThicknessMeters = 65.0;
    transitionContext.sedimentLithificationFraction = 0.87;
    transitionContext.vegetationCarbonKilogramsPerSquareMeter = 0.35;
    transitionContext.soilThicknessMeters = 0.32;
    transitionContext.planetSeed = 42U;

    core::Vector3Double contactEast{};
    core::Vector3Double contactNorth{};
    core::computeLocalEastNorthTangents(transitionContext.unitDirection, contactEast, contactNorth);
    constexpr int sampleCount = 200;
    int sharpDominantCount = 0;
    int linearDominantCount = 0;
    int sawOrogenicWinner = 0;
    int sawCanyonWinner = 0;
    float previousOrogenicWeight = 0.0f;
    float maximumStepJump = 0.0f;
    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const double transectFraction = static_cast<double>(sampleIndex) / static_cast<double>(sampleCount - 1);
        WorldArchetypeContext sampleContext = transitionContext;
        sampleContext.elevationMeters = std::lerp(1'400.0, 1'760.0, transectFraction);
        sampleContext.solidSeabedElevationMeters = sampleContext.elevationMeters;
        sampleContext.crustalTotalThicknessMeters = std::lerp(38'500.0, 42'500.0, transectFraction);
        sampleContext.brittleDamage = std::lerp(0.16, 0.28, transectFraction);
        sampleContext.localSlopeGradient = std::lerp(0.024, 0.044, transectFraction);
        sampleContext.unitDirection = core::normalizeVector(core::addVectors(
            transitionContext.unitDirection,
            core::scaleVector(contactEast, static_cast<double>(sampleIndex * 20) / defaultPlanetRadiusMeters)));
        sampleContext.worldPositionMeters = makeRadialQueryPosition(sampleContext, 0.0);

        const auto rawAffinities =
            terrainArchetypes::detail::evaluateRegionalArchetypeAffinities(sampleContext, ArchetypeDebugSettings{});
        double rawSum = 0.0;
        double rawMaximum = 0.0;
        for (const double affinity : rawAffinities) {
            rawSum += affinity;
            rawMaximum = std::max(rawMaximum, affinity);
        }
        if (rawSum > 1.0e-6 && (rawMaximum / rawSum) > 0.95) {
            ++linearDominantCount;
        }

        const RegionalArchetypeWeights firstWeights = evaluateRegionalArchetype(sampleContext);
        const RegionalArchetypeWeights secondWeights = evaluateRegionalArchetype(sampleContext);
        if (firstWeights != secondWeights || firstWeights.isFallback) {
            std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: transition sharpening determinism/fallback failed\n");
            return false;
        }
        float weightSum = 0.0f;
        float maximumWeight = 0.0f;
        for (const float weight : firstWeights.weights) {
            if (!std::isfinite(weight) || weight < 0.0f) {
                std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: invalid sharpened transition weight\n");
                return false;
            }
            weightSum += weight;
            maximumWeight = std::max(maximumWeight, weight);
        }
        if (std::abs(weightSum - 1.0f) > 1.0e-4f ||
            firstWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)] > 1.0e-5f) {
            std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: transition partition-of-unity failed (sum=%.5f)\n",
                         weightSum);
            return false;
        }
        if (maximumWeight > 0.95f) {
            ++sharpDominantCount;
        }
        if (firstWeights.primaryIdentifier == ArchetypeIdentifier::OrogenicFoldBelt) {
            ++sawOrogenicWinner;
        } else if (firstWeights.primaryIdentifier == ArchetypeIdentifier::StratifiedFluvialIncision) {
            ++sawCanyonWinner;
        }
        const float orogenicWeight =
            firstWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::OrogenicFoldBelt)];
        if (sampleIndex > 0) {
            maximumStepJump = std::max(maximumStepJump, std::abs(orogenicWeight - previousOrogenicWeight));
        }
        previousOrogenicWeight = orogenicWeight;
    }

    if (!(sharpDominantCount > static_cast<int>(0.75 * sampleCount) && sharpDominantCount > linearDominantCount + 40 &&
          sawOrogenicWinner > 20 && sawCanyonWinner > 20 && maximumStepJump < 0.35f)) {
        std::fprintf(stderr,
                     "[FAIL] TerrainArchetypeTests: sharp geological contact criteria failed "
                     "(sharp=%d/%d linear=%d/%d orog=%d canyon=%d maxJump20m=%.3f)\n",
                     sharpDominantCount, sampleCount, linearDominantCount, sampleCount, sawOrogenicWinner,
                     sawCanyonWinner, maximumStepJump);
        return false;
    }

    // 4. Smooth Hermite continuity across previously binary archetype boundaries & interior adaptive beta blending.
    WorldArchetypeContext rampContext{};
    rampContext.unitDirection = core::normalizeVector(core::Vector3Double{0.42, 0.56, 0.71});
    rampContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    rampContext.elevationMeters = 420.0;
    rampContext.solidSeabedElevationMeters = 420.0;
    rampContext.worldPositionMeters = makeRadialQueryPosition(rampContext, 0.0);
    rampContext.surfaceTemperatureKelvin = 286.0;
    rampContext.coarseSiliciclasticThicknessMeters = 45.0;
    rampContext.fineSiliciclasticThicknessMeters = 40.0;
    rampContext.carbonateThicknessMeters = 18.0;
    rampContext.carbonateFraction = 0.20;
    rampContext.sedimentLithificationFraction = 0.72;
    rampContext.brittleDamage = 0.14;
    rampContext.vegetationCarbonKilogramsPerSquareMeter = 0.75;
    rampContext.soilThicknessMeters = 0.45;
    rampContext.poreMoistureFraction = 0.30;
    rampContext.localSlopeGradient = 0.02;
    rampContext.planetSeed = 42U;
    double maximumCoarseFineJump = 0.0;
    double previousJointedAffinity = 0.0;
    for (int ratioStep = 0; ratioStep <= 40; ++ratioStep) {
        WorldArchetypeContext probe = rampContext;
        probe.coarseSiliciclasticThicknessMeters = 36.0 + static_cast<double>(ratioStep) * 0.5;
        const auto affinities =
            terrainArchetypes::detail::evaluateRegionalArchetypeAffinities(probe, ArchetypeDebugSettings{});
        const double jointedAffinity =
            affinities[archetypeIdentifierIndex(ArchetypeIdentifier::JointedArenitePillarField)];
        if (ratioStep > 0) {
            maximumCoarseFineJump =
                std::max(maximumCoarseFineJump, std::abs(jointedAffinity - previousJointedAffinity));
        }
        previousJointedAffinity = jointedAffinity;
    }
    if (maximumCoarseFineJump > 0.12) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeTests: coarse/fine boundary jump=%.4f (> 0.12)\n",
                     maximumCoarseFineJump);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
