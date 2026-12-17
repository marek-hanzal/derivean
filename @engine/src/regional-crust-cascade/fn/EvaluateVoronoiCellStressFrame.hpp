#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "regional-crust-cascade/fn/RegionalVoronoiNeighborhoodHelpers.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "vector/fn/GeographicTangents.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::regionalCrustCascade {

// Intrinsic 3D spherical stress, strain, and intact flexural scaling evaluated purely from one L_surface Voronoi cell
// and its 1-ring neighbors (100% cube-face independent, zero FaultRegime branching, zero procedural noise).
struct VoronoiCellStressFrame {
    std::uint32_t cellIndex = 0U;
    core::Vector3Double unitDirection{1.0, 0.0, 0.0};
    core::Vector3Double principalNormalUnit{0.0, 1.0, 0.0};
    core::Vector3Double principalStrikeUnit{0.0, 0.0, 1.0};
    core::Vector3Double conjugatePlusNormalUnit{0.0, 1.0, 0.0};
    core::Vector3Double conjugateMinusNormalUnit{0.0, 1.0, 0.0};
    double smoothConvergence = 0.0;
    double smoothShear = 0.0;
    double asymmetryPolarity = 0.0;
    double principalAnisotropy = 0.0;
    double plasticDamage = 0.0;
    double kinematicStrainDrive = 0.0;
    double brittleActivity = 0.0;
    double faultSpacingMeters = 4'800.0;
    double targetHalfReliefMeters = 0.0;
    double totalCrustalThicknessMeters = 12'000.0;
    double caprockCompetence = 0.75;
};

[[nodiscard]] inline VoronoiCellStressFrame evaluateVoronoiCellIntrinsicStressFrame(
    const RegionalCrustSourceView& sourceView, const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup,
    std::uint32_t cellIndex) noexcept {
    VoronoiCellStressFrame frame{};
    if (sourceView.surfaceGrid == nullptr || cellIndex >= sourceView.surfaceGrid->totalCellCount) {
        return frame;
    }

    const auto& surfaceGrid = *sourceView.surfaceGrid;
    const auto centerFields = readRegionalCrustSourceCell(sourceView, speciesLookup, cellIndex);
    const core::Vector3Double cellDirection = surfaceGrid.cellDirections[cellIndex];
    const double radiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);

    core::Vector3Double eastUnit{};
    core::Vector3Double northUnit{};
    core::computeGeographicEastNorthTangents(cellDirection, eastUnit, northUnit);

    const double centerVelocityEast = core::computeDotProduct(centerFields.plateVelocity3DMetersPerSecond, eastUnit);
    const double centerVelocityNorth = core::computeDotProduct(centerFields.plateVelocity3DMetersPerSecond, northUnit);

    double gramEastEast = 0.0;
    double gramEastNorth = 0.0;
    double gramNorthNorth = 0.0;
    double momentVelocityEastAlongEast = 0.0;
    double momentVelocityEastAlongNorth = 0.0;
    double momentVelocityNorthAlongEast = 0.0;
    double momentVelocityNorthAlongNorth = 0.0;
    double momentThicknessAlongEast = 0.0;
    double momentThicknessAlongNorth = 0.0;
    double momentElevationAlongEast = 0.0;
    double momentElevationAlongNorth = 0.0;

    const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = surfaceGrid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex >= surfaceGrid.totalCellCount) {
            continue;
        }
        const auto neighborFields = readRegionalCrustSourceCell(sourceView, speciesLookup, neighborIndex);
        const core::Vector3Double chordMeters = core::scaleVector(
            core::subtractVectors(surfaceGrid.cellDirections[neighborIndex], cellDirection), radiusMeters);
        const double offsetEast = core::computeDotProduct(chordMeters, eastUnit);
        const double offsetNorth = core::computeDotProduct(chordMeters, northUnit);
        const double distanceSquared = offsetEast * offsetEast + offsetNorth * offsetNorth;
        if (!(distanceSquared > 1.0)) {
            continue;
        }
        const double weight = 1.0 / distanceSquared;
        gramEastEast += weight * offsetEast * offsetEast;
        gramEastNorth += weight * offsetEast * offsetNorth;
        gramNorthNorth += weight * offsetNorth * offsetNorth;

        const double deltaVelocityEast =
            core::computeDotProduct(neighborFields.plateVelocity3DMetersPerSecond, eastUnit) - centerVelocityEast;
        const double deltaVelocityNorth =
            core::computeDotProduct(neighborFields.plateVelocity3DMetersPerSecond, northUnit) - centerVelocityNorth;
        const double deltaThickness = static_cast<double>(neighborFields.totalCrustalThicknessMeters) -
                                      static_cast<double>(centerFields.totalCrustalThicknessMeters);
        const double deltaElevation = neighborFields.elevationMeters - centerFields.elevationMeters;

        momentVelocityEastAlongEast += weight * offsetEast * deltaVelocityEast;
        momentVelocityEastAlongNorth += weight * offsetNorth * deltaVelocityEast;
        momentVelocityNorthAlongEast += weight * offsetEast * deltaVelocityNorth;
        momentVelocityNorthAlongNorth += weight * offsetNorth * deltaVelocityNorth;
        momentThicknessAlongEast += weight * offsetEast * deltaThickness;
        momentThicknessAlongNorth += weight * offsetNorth * deltaThickness;
        momentElevationAlongEast += weight * offsetEast * deltaElevation;
        momentElevationAlongNorth += weight * offsetNorth * deltaElevation;
    }

    double velocityEastGradientEast = 0.0;
    double velocityEastGradientNorth = 0.0;
    double velocityNorthGradientEast = 0.0;
    double velocityNorthGradientNorth = 0.0;
    double thicknessGradientEast = 0.0;
    double thicknessGradientNorth = 0.0;
    double elevationGradientEast = 0.0;
    double elevationGradientNorth = 0.0;

    const double determinant = gramEastEast * gramNorthNorth - gramEastNorth * gramEastNorth;
    if (determinant > 1.0e-24) {
        const double inverseDeterminant = 1.0 / determinant;
        const auto solvePair = [&](double rightEast, double rightNorth, double& gradientEastOut,
                                   double& gradientNorthOut) noexcept {
            gradientEastOut = (gramNorthNorth * rightEast - gramEastNorth * rightNorth) * inverseDeterminant;
            gradientNorthOut = (-gramEastNorth * rightEast + gramEastEast * rightNorth) * inverseDeterminant;
        };
        solvePair(momentVelocityEastAlongEast, momentVelocityEastAlongNorth, velocityEastGradientEast,
                  velocityEastGradientNorth);
        solvePair(momentVelocityNorthAlongEast, momentVelocityNorthAlongNorth, velocityNorthGradientEast,
                  velocityNorthGradientNorth);
        solvePair(momentThicknessAlongEast, momentThicknessAlongNorth, thicknessGradientEast, thicknessGradientNorth);
        solvePair(momentElevationAlongEast, momentElevationAlongNorth, elevationGradientEast, elevationGradientNorth);
    }

    const double inverseReferenceRate = 1.0 / referenceTectonicStrainRatePerSecond;
    const double rawConvergence = -(velocityEastGradientEast + velocityNorthGradientNorth) * inverseReferenceRate;
    const double rawShear = std::hypot(velocityEastGradientEast - velocityNorthGradientNorth,
                                       velocityEastGradientNorth + velocityNorthGradientEast) *
                            inverseReferenceRate;
    const double smoothConvergence = rawConvergence / std::sqrt(1.0 + rawConvergence * rawConvergence);
    const double smoothShear = rawShear / std::sqrt(1.0 + rawShear * rawShear);

    const double thicknessSlopeSquared =
        thicknessGradientEast * thicknessGradientEast + thicknessGradientNorth * thicknessGradientNorth;
    const double elevationSlopeSquared =
        elevationGradientEast * elevationGradientEast + elevationGradientNorth * elevationGradientNorth;
    const double thicknessWeight = 0.85 / (0.04 * 0.04 + thicknessSlopeSquared);
    const double dampedElevationWeight = 0.35 / (0.04 * 0.04 + elevationSlopeSquared);

    const double tensorEastEast = velocityEastGradientEast * inverseReferenceRate +
                                  thicknessWeight * thicknessGradientEast * thicknessGradientEast +
                                  dampedElevationWeight * elevationGradientEast * elevationGradientEast;
    const double tensorNorthNorth = velocityNorthGradientNorth * inverseReferenceRate +
                                    thicknessWeight * thicknessGradientNorth * thicknessGradientNorth +
                                    dampedElevationWeight * elevationGradientNorth * elevationGradientNorth;
    const double tensorEastNorth =
        0.5 * (velocityEastGradientNorth + velocityNorthGradientEast) * inverseReferenceRate +
        thicknessWeight * thicknessGradientEast * thicknessGradientNorth +
        dampedElevationWeight * elevationGradientEast * elevationGradientNorth;

    const double halfDifference = 0.5 * (tensorEastEast - tensorNorthNorth);
    const double deviatoricRadius = std::hypot(halfDifference, tensorEastNorth);
    const double halfAngle = deviatoricRadius > 1.0e-12 ? (0.5 * std::atan2(tensorEastNorth, halfDifference)) : 0.0;
    const double cosineAngle = std::cos(halfAngle);
    const double sineAngle = std::sin(halfAngle);

    const core::Vector3Double normalUnit =
        core::addVectors(core::scaleVector(eastUnit, cosineAngle), core::scaleVector(northUnit, sineAngle));
    const core::Vector3Double strikeUnit = core::computeCrossProduct(cellDirection, normalUnit);

    const double thicknessProjection = thicknessGradientEast * cosineAngle + thicknessGradientNorth * sineAngle;
    const double elevationProjection = elevationGradientEast * cosineAngle + elevationGradientNorth * sineAngle;
    const double asymmetryPolarity = std::tanh(thicknessProjection / 0.03 + elevationProjection / 0.025);

    const double competence = std::clamp(static_cast<double>(centerFields.stratigraphy.layerCompetence[0U]), 0.15, 1.0);
    const double crustalThickness =
        std::clamp(static_cast<double>(centerFields.totalCrustalThicknessMeters), 2'000.0, 65'000.0);
    const double intactElasticThickness = std::clamp(0.18 * crustalThickness * competence, 900.0, 5'500.0);
    const double youngModulus = referenceLithosphereYoungModulusPascals * competence;
    const double flexuralRigidity =
        (youngModulus * intactElasticThickness * intactElasticThickness * intactElasticThickness) /
        (12.0 * (1.0 - referenceLithospherePoissonRatio * referenceLithospherePoissonRatio));
    const double planetGravity =
        (sourceView.impactCatalog != nullptr && sourceView.impactCatalog->referenceGravityMetersPerSecondSquared > 0.1)
            ? std::clamp(sourceView.impactCatalog->referenceGravityMetersPerSecondSquared, 0.1, 100.0)
            : 9.81;
    const double buoyancyRestoringGradient = referenceIntactRockDensityKilogramsPerCubicMeter * planetGravity;
    const double flexuralWavelength =
        2.0 * std::numbers::pi * std::pow(flexuralRigidity / buoyancyRestoringGradient, 0.25);
    const double faultSpacingMeters = std::clamp(0.55 * flexuralWavelength, 3'200.0, 7'000.0);

    const double damage = std::clamp(static_cast<double>(centerFields.plasticDamage), 0.0, 1.0);
    const double cellStrainDimensionless =
        std::max(std::hypot(rawConvergence, rawShear),
                 static_cast<double>(centerFields.strainRateInvariantPerSecond) * inverseReferenceRate);
    // Supralinear quiet-interior gate paired with strictly increasing high-strain/high-damage response plus persistent
    // dry tectonic relief memory driven by mapped crustal elevation & thickness contrast so cooled mountain belts stay
    // legible as stepped dry blocks/scarps without perturbing flat quiet interiors.
    const double scaledStrain = cellStrainDimensionless / 1.15;
    const double strainCubed = scaledStrain * scaledStrain * scaledStrain;
    const double quietStrainGate = strainCubed / (1.0 + strainCubed);
    const double strainMagnitude = std::log1p(cellStrainDimensionless) / std::log1p(12.0);
    const double strainDrive = quietStrainGate * strainMagnitude;
    const double damageDrive = damage * (damage / (damage + 0.10));
    const double topographicContrastDrive = std::clamp(std::sqrt(elevationSlopeSquared) / 0.012, 0.0, 1.0) *
                                            std::clamp(std::sqrt(thicknessSlopeSquared) / 0.045, 0.0, 1.0) *
                                            (0.25 + 0.75 * damage);
    const double rawBrittle = 0.45 * damageDrive + 0.72 * strainDrive + 0.30 * topographicContrastDrive;
    const double brittleActivity =
        rawBrittle > 1.0e-5 ? std::clamp(rawBrittle / (1.0 + 0.18 * rawBrittle), 0.0, 1.0) : 0.0;
    const double throwCapacityMeters =
        std::clamp(0.055 * crustalThickness * (0.45 + 0.55 * competence), 360.0, 1'050.0);

    frame.cellIndex = cellIndex;
    frame.unitDirection = cellDirection;
    frame.principalNormalUnit = normalUnit;
    frame.principalStrikeUnit = strikeUnit;
    frame.conjugatePlusNormalUnit = core::addVectors(core::scaleVector(normalUnit, andersonConjugateCosine),
                                                     core::scaleVector(strikeUnit, andersonConjugateSine));
    frame.conjugateMinusNormalUnit = core::subtractVectors(core::scaleVector(normalUnit, andersonConjugateCosine),
                                                           core::scaleVector(strikeUnit, andersonConjugateSine));
    frame.smoothConvergence = smoothConvergence;
    frame.smoothShear = smoothShear;
    frame.asymmetryPolarity = asymmetryPolarity;
    frame.principalAnisotropy = deviatoricRadius / std::sqrt(deviatoricRadius * deviatoricRadius + 0.03 * 0.03);
    frame.plasticDamage = damage;
    frame.kinematicStrainDrive = strainDrive;
    frame.brittleActivity = brittleActivity;
    frame.faultSpacingMeters = faultSpacingMeters;
    frame.targetHalfReliefMeters = throwCapacityMeters * brittleActivity;
    frame.totalCrustalThicknessMeters = crustalThickness;
    frame.caprockCompetence = competence;
    return frame;
}

} // namespace derivean::engine::regionalCrustCascade
