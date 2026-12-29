#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"

#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalArchetypeNoiseGradient.hpp"
#include "terrain-archetypes/fn/InternalArchetypeSurfaceMatterDispatch.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactDetail.hpp"
#include "terrain-archetypes/fn/InternalBolideTileCraterCache.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeDetail.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereDetail.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorDetail.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteDetail.hpp"
#include "terrain-archetypes/fn/InternalOrogenicSurfaceMatter.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::terrainArchetypes {

double evaluateArchetypeThreeDimensionalSignedDistanceDeltaCached(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const ArchetypeThreeDimensionalColumnCache& columnCache) noexcept {
    if (!columnCache.hasActiveThreeDimensionalDetail) {
        return 0.0;
    }
    constexpr double twoPi = 2.0 * std::numbers::pi;
    switch (columnCache.primaryIdentifier) {
    case ArchetypeIdentifier::OrogenicFoldBelt:
        return detail::evaluateOrogenicThreeDimensionalDeltaCached(queryWorldPositionMeters, queryElevationMeters,
                                                                   macroSurfaceElevationMeters, columnCache);
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        const double surfaceWindow = 1.0 - detail::evaluateHermiteSmoothStep(
                                               3.5, 11.5, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
        if (!(surfaceWindow > 1.0e-4)) {
            return 0.0;
        }
        const double canonicalDepthMeters =
            (columnCache.referenceElevationOneMeters + columnCache.referenceElevationTwoMeters - queryElevationMeters) *
            columnCache.scaleOne;
        const double primaryBedPhase = twoPi * (canonicalDepthMeters / 16.0);
        const double secondaryBedPhase = twoPi * (canonicalDepthMeters / 9.5);
        const double primaryCorniceWave = std::sin(primaryBedPhase) + 0.22 * std::sin(2.0 * primaryBedPhase + 0.40);
        const double secondaryLaminaWave = columnCache.secondaryNyquistWeight * std::sin(secondaryBedPhase + 0.8);
        const double verticalJointBreak = detail::evaluateSmoothLatticeNoiseSigned(
            core::Vector3Double{queryWorldPositionMeters.coordinateX, queryWorldPositionMeters.coordinateY * 0.25,
                                queryWorldPositionMeters.coordinateZ},
            24.0, columnCache.planetSeed ^ 0x4A4F494E5431ULL);
        const double fineBlockFracture = columnCache.secondaryNyquistWeight *
                                         detail::evaluateSmoothLatticeNoiseSigned(
                                             queryWorldPositionMeters, 9.0, columnCache.planetSeed ^ 0x4A4F494E5432ULL);
        const double rawDelta = (-1.15 * primaryCorniceWave - 0.32 * secondaryLaminaWave + 0.25 * fineBlockFracture) *
                                (0.74 + 0.26 * verticalJointBreak);
        return columnCache.primaryWeight * std::clamp(rawDelta, -2.0, 2.0) * columnCache.primaryNyquistWeight *
               surfaceWindow * columnCache.gateOne;
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        const double surfaceWindow = 1.0 - detail::evaluateHermiteSmoothStep(
                                               2.5, 9.5, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
        if (!(surfaceWindow > 1.0e-4)) {
            return 0.0;
        }
        const auto& basis = detail::buildGlobalSeededRotationBasis(columnCache.planetSeed ^ 0x474C414349414C31ULL);
        const double localHeightMeters = queryElevationMeters - columnCache.baseElevationMeters;
        const double iceFractureWave =
            columnCache.gateOne > 1.0e-4
                ? std::sin(twoPi * (localHeightMeters / 14.0)) *
                      (0.65 + 0.35 * detail::evaluateSmoothLatticeNoiseSigned(
                                         queryWorldPositionMeters, 18.0, columnCache.planetSeed ^ 0x494345465231ULL))
                : 0.0;
        const double nunatakLedgeCoordinate = localHeightMeters +
                                              0.28 * core::computeDotProduct(queryWorldPositionMeters, basis[0U]) -
                                              0.16 * core::computeDotProduct(queryWorldPositionMeters, basis[2U]);
        const double nunatakCragWave =
            columnCache.gateTwo > 1.0e-4
                ? std::sin(twoPi * (nunatakLedgeCoordinate / 14.0)) *
                      (0.60 + 0.40 * detail::evaluateSmoothLatticeNoiseSigned(
                                         queryWorldPositionMeters, 18.0, columnCache.planetSeed ^ 0x4E554E435231ULL))
                : 0.0;
        const double signedDelta =
            -0.38 * columnCache.gateOne * iceFractureWave - 1.15 * columnCache.gateTwo * nunatakCragWave;
        return columnCache.primaryWeight * std::clamp(signedDelta, -1.7, 1.7) * columnCache.primaryNyquistWeight *
               surfaceWindow;
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        const double surfaceWindow = 1.0 - detail::evaluateHermiteSmoothStep(
                                               5.5, 15.0, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
        if (!(surfaceWindow > 1.0e-4)) {
            return 0.0;
        }
        const double heightAboveFloor = queryElevationMeters - columnCache.referenceElevationOneMeters;
        const double strataWave = detail::evaluateJointedAreniteIronstoneStrataWave(
            heightAboveFloor, queryWorldPositionMeters, columnCache.planetSeed);
        const double verticalModulation =
            0.86 + 0.14 * detail::evaluateSmoothLatticeNoiseSigned(
                              core::Vector3Double{queryWorldPositionMeters.coordinateX,
                                                  queryWorldPositionMeters.coordinateY * 0.16,
                                                  queryWorldPositionMeters.coordinateZ},
                              18.0, columnCache.planetSeed ^ 0x41524652414331ULL);
        return columnCache.primaryWeight * std::clamp(-strataWave * verticalModulation, -2.1, 2.1) *
               columnCache.primaryNyquistWeight * surfaceWindow * columnCache.gateOne;
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        const double surfaceWindow = 1.0 - detail::evaluateHermiteSmoothStep(
                                               3.0, 9.5, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
        if (!(surfaceWindow > 1.0e-4)) {
            return 0.0;
        }
        const double depthBelowRim =
            std::clamp(columnCache.referenceElevationOneMeters - queryElevationMeters, 0.0, 10.0);
        const double overhangLip = -0.32 * std::cos(twoPi * (depthBelowRim / 11.5));
        const double fluteWave = detail::evaluateCarbonateCascadeCurtainFluteWave(
            queryWorldPositionMeters, columnCache.unitDirection, columnCache.planetSeed);
        return columnCache.primaryWeight * std::clamp(overhangLip - 0.44 * fluteWave, -1.35, 1.35) *
               columnCache.primaryNyquistWeight * surfaceWindow * columnCache.gateOne;
    }
    case ArchetypeIdentifier::HumusCanopyFloor: {
        const double surfaceWindow = 1.0 - detail::evaluateHermiteSmoothStep(
                                               2.5, 8.5, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
        if (!(surfaceWindow > 1.0e-4)) {
            return 0.0;
        }
        const double horizonUndulation =
            detail::evaluateHumusCanopyFloorHorizonUndulationMeters(queryWorldPositionMeters, columnCache.planetSeed);
        double cutBankDelta = 0.0;
        if (columnCache.gateOne > 1.0e-4) {
            const double depthBelowRim = std::clamp(
                columnCache.referenceElevationOneMeters - queryElevationMeters + horizonUndulation, 0.0, 12.0);
            const double rimSoftener = detail::evaluateHermiteSmoothStep(0.95, 2.45, depthBelowRim);
            const double turfOverhang = -0.34 * std::sin(twoPi * (depthBelowRim / 11.5));
            const double subsoilLedge = 0.12 * std::sin(twoPi * (depthBelowRim / 9.5) + 0.55);
            const double rillWave = detail::evaluateHumusCanopyFloorBankRillWave(
                queryWorldPositionMeters, columnCache.unitDirection, columnCache.planetSeed);
            const double rillSculpt = -0.18 * rillWave * detail::evaluateHermiteSmoothStep(1.8, 4.4, depthBelowRim);
            cutBankDelta = columnCache.gateOne * rimSoftener * (turfOverhang + subsoilLedge + rillSculpt);
        }
        double moundDelta = 0.0;
        if (columnCache.gateTwo > 1.0e-4) {
            const double localOffset = std::clamp(queryElevationMeters - macroSurfaceElevationMeters, -2.5, 2.5);
            const double rootCrease = -0.22 * std::sin(twoPi * (localOffset / 8.5) + 0.35);
            const double rootModulation =
                0.70 + 0.30 * detail::evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 4.4,
                                                                       columnCache.planetSeed ^ 0x524F4F5432ULL);
            moundDelta = columnCache.gateTwo * (1.0 - columnCache.gateOne) * rootCrease * rootModulation;
        }
        return columnCache.primaryWeight * std::clamp(cutBankDelta + moundDelta, -1.25, 1.25) *
               columnCache.primaryNyquistWeight * surfaceWindow * columnCache.gateThree;
    }
    case ArchetypeIdentifier::BolideImpactField: {
        const double surfaceWindow = 1.0 - detail::evaluateHermiteSmoothStep(
                                               2.5, 8.5, std::abs(queryElevationMeters - macroSurfaceElevationMeters));
        if (!(surfaceWindow > 1.0e-4)) {
            return 0.0;
        }
        const double waveMeters =
            detail::evaluateBolideImpactShockScarpWave(queryElevationMeters - columnCache.referenceElevationOneMeters,
                                                       queryWorldPositionMeters, columnCache.planetSeed);
        return columnCache.primaryWeight * std::clamp(-1.75 * waveMeters, -1.85, 1.85) *
               columnCache.primaryNyquistWeight * surfaceWindow * columnCache.gateOne;
    }
    default:
        return 0.0;
    }
}

core::Vector3Double evaluateArchetypeThreeDimensionalChartGradientCached(
    const core::Vector3Double& planetFixedSurfaceMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, double macroGradientEast, double macroGradientSouth, double cosineSlope,
    const core::Vector3Double& chartEastUnit, const core::Vector3Double& surfaceDirectionUnit,
    const core::Vector3Double& chartSouthUnit, double normalStepMeters,
    const ArchetypeThreeDimensionalColumnCache& columnCache) noexcept {
    if (!columnCache.hasActiveThreeDimensionalDetail) {
        return {-macroGradientEast * cosineSlope, cosineSlope, -macroGradientSouth * cosineSlope};
    }
    if (columnCache.primaryIdentifier == ArchetypeIdentifier::OrogenicFoldBelt) {
        const core::Vector3Double queryWorld =
            core::addVectors(planetFixedSurfaceMeters, core::scaleVector(surfaceDirectionUnit, queryElevationMeters));
        return detail::evaluateOrogenicTotalChartGradientAnalytical(
            queryWorld, queryElevationMeters, macroSurfaceElevationMeters, macroGradientEast, macroGradientSouth,
            cosineSlope, chartEastUnit, surfaceDirectionUnit, chartSouthUnit, columnCache);
    }
    const auto sampleTotalDistance = [&](double offsetEast, double offsetSouth, double elevationY) noexcept {
        const core::Vector3Double shiftedWorld =
            core::addVectors(core::addVectors(planetFixedSurfaceMeters,
                                              core::addVectors(core::scaleVector(chartEastUnit, offsetEast),
                                                               core::scaleVector(chartSouthUnit, offsetSouth))),
                             core::scaleVector(surfaceDirectionUnit, elevationY));
        const double shiftedBed =
            macroSurfaceElevationMeters + offsetEast * macroGradientEast + offsetSouth * macroGradientSouth;
        return (elevationY - shiftedBed) * cosineSlope + evaluateArchetypeThreeDimensionalSignedDistanceDeltaCached(
                                                             shiftedWorld, elevationY, shiftedBed, columnCache);
    };
    return {
        sampleTotalDistance(normalStepMeters, 0.0, queryElevationMeters) -
            sampleTotalDistance(-normalStepMeters, 0.0, queryElevationMeters),
        sampleTotalDistance(0.0, 0.0, queryElevationMeters + normalStepMeters) -
            sampleTotalDistance(0.0, 0.0, queryElevationMeters - normalStepMeters),
        sampleTotalDistance(0.0, normalStepMeters, queryElevationMeters) -
            sampleTotalDistance(0.0, -normalStepMeters, queryElevationMeters),
    };
}

ArchetypeThreeDimensionalDetailSample evaluateArchetypeThreeDimensionalSurfaceMatterCached(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const core::Vector3Double& outwardUnitNormalWorld, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters, const ArchetypeThreeDimensionalColumnCache* columnCache) noexcept {
    if (columnCache != nullptr && columnCache->hasCachedMatterParameters &&
        regionalWeights.primaryIdentifier == ArchetypeIdentifier::OrogenicFoldBelt &&
        columnCache->primaryIdentifier == ArchetypeIdentifier::OrogenicFoldBelt) {
        const detail::OrogenicReliefPointSample cachedSample{
            .talusApronWeight = columnCache->matterFieldOne,
            .cirqueBowlWeight = columnCache->matterFieldTwo,
            .foliationPhase = columnCache->matterFieldThree,
            .couloirConcavity = columnCache->matterFieldFour,
            .buttressExposure = columnCache->matterFieldFive,
            .structuralBenchMask = columnCache->matterFieldSix,
        };
        return detail::evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                                     upwardNormalCosine, worldContext, cachedSample);
    }
    if (columnCache != nullptr && columnCache->preparedBolideCraters != nullptr &&
        columnCache->preparedBolideCraters->valid &&
        regionalWeights.primaryIdentifier == ArchetypeIdentifier::BolideImpactField) {
        const core::Vector3Double unitDirection = detail::sanitizeUnitDirectionVector(
            core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
                ? queryWorldPositionMeters
                : worldContext.unitDirection);
        const auto& frames =
            detail::buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ detail::bolideImpactFrameSeedSalt);
        const auto pointSample = detail::evaluateBolideImpactPointPrepared(
            unitDirection, worldContext, horizontalFilterWidthMeters, frames, *columnCache->preparedBolideCraters);
        return detail::evaluateArchetypeSurfaceMatterFromPointSample(queryWorldPositionMeters, queryElevationMeters,
                                                                     upwardNormalCosine, worldContext, pointSample);
    }
    return evaluateArchetypeThreeDimensionalSurfaceMatter(
        queryWorldPositionMeters, queryElevationMeters, macroSurfaceElevationMeters, outwardUnitNormalWorld,
        upwardNormalCosine, worldContext, regionalWeights, horizontalFilterWidthMeters);
}

} // namespace derivean::engine::terrainArchetypes
