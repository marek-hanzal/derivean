#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/EvaluateBrittleDiscontinuityField.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::engine::test {

[[nodiscard]] bool verifyBrittleDiscontinuityCrossTileSeam() {
    using namespace derivean::engine::brittleDiscontinuity;

    const double planetRadiusMeters = referencePlanetRadiusMeters;
    const glm::dvec3 seamAnchor = glm::normalize(glm::dvec3{0.42, 0.84, 0.34});
    glm::dvec3 tileEast{};
    glm::dvec3 tileNorth{};
    glm::dvec3 tileUp{};
    buildRightHandedTangentBasis(seamAnchor, glm::dvec3{1.0, 0.0, 0.0}, tileEast, tileNorth, tileUp);

    // 50 km shear discontinuity oriented obliquely (33 deg) across the north-south boundary between two adjacent tiles.
    const double obliqueAngleRadians = 33.0 * degreesToRadiansFactor;
    const glm::dvec3 planeStrike =
        glm::normalize(tileEast * std::cos(obliqueAngleRadians) + tileNorth * std::sin(obliqueAngleRadians));
    glm::dvec3 planeStrikeUnit{};
    glm::dvec3 planeUpDipUnit{};
    glm::dvec3 planeUpUnit{};
    buildRightHandedTangentBasis(seamAnchor, planeStrike, planeStrikeUnit, planeUpDipUnit, planeUpUnit);

    const double dipRadians = 42.0 * degreesToRadiansFactor;
    const double downDipWidthMeters = 18'000.0;
    const ShearDiscontinuityPlane obliquePlane{
        .centerOriginDirection = seamAnchor,
        .strikeUnitDirection = planeStrikeUnit,
        .upDipHorizontalUnitDirection = planeUpDipUnit,
        .radialUpUnitDirection = planeUpUnit,
        .referenceElevationMeters = 500.0,
        .strikeLengthMeters = 50'000.0,
        .downDipWidthMeters = downDipWidthMeters,
        .lowerEdgeDepthMeters = downDipWidthMeters * std::sin(dipRadians),
        .dipAngleRadians = dipRadians,
        .strikeSlipMeters = 140.0,
        .dipSlipMeters = 600.0 / std::sin(dipRadians),
        .tensileOpeningMeters = 0.0,
        .poissonRatio = 0.25,
        .crushedZoneHalfWidthMeters = 160.0,
        .crushedZonePeakDamageFraction = 0.65,
        .supportPlateauRadiusMeters = macroShearPlateauRadiusMeters,
        .supportCutoffRadiusMeters = macroShearSupportRadiusMeters,
    };

    const double tileHalfWidthMeters = 4'096.0;
    const glm::dvec3 westTileCenter = glm::normalize(seamAnchor * planetRadiusMeters - tileEast * tileHalfWidthMeters);
    const glm::dvec3 eastTileCenter = glm::normalize(seamAnchor * planetRadiusMeters + tileEast * tileHalfWidthMeters);

    double maximumExplicitSeamErrorMeters = 0.0;
    double maximumLatticeSeamErrorMeters = 0.0;
    double maximumCrushedDamageError = 0.0;
    bool observedScarpJump = false;
    bool observedCrushedHalo = false;

    const std::array<ShearDiscontinuityPlane, 1U> planeList{obliquePlane};
    for (int sampleIndex = -16; sampleIndex <= 16; ++sampleIndex) {
        const double northOffsetMeters = static_cast<double>(sampleIndex) * 512.0;
        const double elevationMeters = 500.0 + static_cast<double>(sampleIndex % 3) * 200.0;

        const glm::dvec3 sharedWorldPoint = seamAnchor * planetRadiusMeters + tileNorth * northOffsetMeters;
        const glm::dvec3 westOffsetFromCenter = sharedWorldPoint - westTileCenter * planetRadiusMeters;
        const glm::dvec3 eastOffsetFromCenter = sharedWorldPoint - eastTileCenter * planetRadiusMeters;
        const glm::dvec3 originFromWestTile =
            glm::normalize(westTileCenter * planetRadiusMeters + westOffsetFromCenter);
        const glm::dvec3 originFromEastTile =
            glm::normalize(eastTileCenter * planetRadiusMeters + eastOffsetFromCenter);

        TectonicStrainRegimeInput westInput{};
        westInput.crustMaterialOriginDirection = originFromWestTile;
        westInput.elevationMeters = elevationMeters;
        westInput.referenceDatumElevationMeters = 500.0;
        westInput.planetRadiusMeters = planetRadiusMeters;
        westInput.worldSeed = 0x123456789ABCDEF0ULL;
        westInput.principalStrikeUnitDirection = planeStrikeUnit;
        westInput.strikeCoherenceFraction = 0.85;
        westInput.signedHorizontalConvergencePerSecond = 2.0e-15;
        westInput.brittleDamageFraction = 0.65;
        westInput.meltIntrusionPotentialFraction = 0.55;

        TectonicStrainRegimeInput eastInput = westInput;
        eastInput.crustMaterialOriginDirection = originFromEastTile;

        const StructuralFieldEvaluation westExplicit =
            evaluateBrittleDiscontinuityFieldWithPlanes(westInput, planeList);
        const StructuralFieldEvaluation eastExplicit =
            evaluateBrittleDiscontinuityFieldWithPlanes(eastInput, planeList);
        maximumExplicitSeamErrorMeters =
            std::max(maximumExplicitSeamErrorMeters, glm::length(westExplicit.totalMaterialDisplacementMeters -
                                                                 eastExplicit.totalMaterialDisplacementMeters));
        maximumExplicitSeamErrorMeters =
            std::max(maximumExplicitSeamErrorMeters, std::abs(westExplicit.restoredStratigraphicElevationMeters -
                                                              eastExplicit.restoredStratigraphicElevationMeters));
        maximumCrushedDamageError =
            std::max(maximumCrushedDamageError,
                     std::abs(westExplicit.crushedZoneDamageAddition - eastExplicit.crushedZoneDamageAddition));

        if (std::abs(westExplicit.verticalShearOffsetMeters) > 150.0) {
            observedScarpJump = true;
        }
        if (westExplicit.crushedZoneDamageAddition > 0.20) {
            observedCrushedHalo = true;
        }

        const StructuralFieldEvaluation westLattice = evaluateBrittleDiscontinuityField(westInput);
        const StructuralFieldEvaluation eastLattice = evaluateBrittleDiscontinuityField(eastInput);
        maximumLatticeSeamErrorMeters =
            std::max(maximumLatticeSeamErrorMeters, glm::length(westLattice.totalMaterialDisplacementMeters -
                                                                eastLattice.totalMaterialDisplacementMeters));
        maximumLatticeSeamErrorMeters =
            std::max(maximumLatticeSeamErrorMeters, std::abs(westLattice.restoredStratigraphicElevationMeters -
                                                             eastLattice.restoredStratigraphicElevationMeters));
    }

    if (!(maximumExplicitSeamErrorMeters < 1.0e-9 && maximumLatticeSeamErrorMeters < 1.0e-9 &&
          maximumCrushedDamageError < 1.0e-12 && observedScarpJump && observedCrushedHalo)) {
        std::printf("[BrittleDiscontinuity] FAIL: seam explicit=%.3e m lattice=%.3e m halo=%d jump=%d\n",
                    maximumExplicitSeamErrorMeters, maximumLatticeSeamErrorMeters, observedCrushedHalo ? 1 : 0,
                    observedScarpJump ? 1 : 0);
        return false;
    }
    std::printf("[brittle-discontinuity] oblique50kmSeam=%.3e m latticeSeam=%.3e m haloErr=%.3e PASS\n",
                maximumExplicitSeamErrorMeters, maximumLatticeSeamErrorMeters, maximumCrushedDamageError);
    return true;
}

} // namespace derivean::engine::test
