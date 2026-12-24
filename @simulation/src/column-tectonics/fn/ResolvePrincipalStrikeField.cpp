#include "column-tectonics/fn/EvaluateColumnDeformationFieldInternal.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnTectonics::detail {
namespace {

constexpr double referenceDeviatoricStrainRatePerSecond = 1.0e-16;
constexpr double referenceCrustalThicknessGradient = 1.0e-2;
constexpr double referenceElevationGradient = 2.0e-3;
constexpr double referenceFelsicThicknessGradient = 1.0e-2;
constexpr double referenceDimensionlessFabricGradient = 0.10;
constexpr double referenceSlabPullForceNewtonsPerMeter = 5.0e11;

constexpr double strainNematicMaximumWeight = 10.0;
constexpr double crustalThicknessNematicMaximumWeight = 2.0;
constexpr double elevationNematicMaximumWeight = 1.5;
constexpr double fabricNematicMaximumWeight = 0.05;
constexpr double neighborNematicBlendFactor = 0.25;
constexpr double minimumGuideMagnitudeForSignAlignment = 0.10;
constexpr double minimumTopographicAlignmentSine = 0.15;

double accumulatePerpendicularGradientNematic(double gradientEast, double gradientNorth, double referenceGradient,
                                              double maximumWeight, double& nematicOne, double& nematicTwo) noexcept {
    const double gradientMagnitude = std::hypot(gradientEast, gradientNorth);
    if (!(gradientMagnitude > 1.0e-30) || !(referenceGradient > 0.0) || !(maximumWeight > 0.0)) {
        return 0.0;
    }
    const double normalizedMagnitude = gradientMagnitude / referenceGradient;
    const double weight = maximumWeight * ((normalizedMagnitude * normalizedMagnitude) /
                                           (1.0 + normalizedMagnitude * normalizedMagnitude));
    const double unitEast = gradientEast / gradientMagnitude;
    const double unitNorth = gradientNorth / gradientMagnitude;
    nematicOne += weight * (unitNorth * unitNorth - unitEast * unitEast);
    nematicTwo += weight * (-2.0 * unitEast * unitNorth);
    return weight;
}

} // namespace

void buildCellNematicAndAsymmetryGuide(const CellDeformationStencilSample& sample, double& rawNematicOneOut,
                                       double& rawNematicTwoOut, double& asymmetryGuideEastOut,
                                       double& asymmetryGuideNorthOut) noexcept {
    double nematicOne = 0.0;
    double nematicTwo = 0.0;
    double primaryStructuralWeight = 0.0;
    if (sample.cellDeviatoricShearPerSecond > 1.0e-30) {
        const double normalizedStrain = sample.cellDeviatoricShearPerSecond / referenceDeviatoricStrainRatePerSecond;
        const double strainWeight = strainNematicMaximumWeight * ((normalizedStrain * normalizedStrain) /
                                                                  (1.0 + normalizedStrain * normalizedStrain));
        // +1 in shortening and pure strike-slip (strike perpendicular to maximum compressive axis), transitioning
        // smoothly through 0 in mild transtension to -1 in uniaxial extension (strike perpendicular to extension axis).
        const double convergenceToShearRatio = sample.signedConvergencePerSecond / sample.cellDeviatoricShearPerSecond;
        const double regimeSign = std::tanh((convergenceToShearRatio + 0.5) / 0.25);
        nematicOne += strainWeight * regimeSign *
                      (sample.deviatoricNormalDifferencePerSecond / sample.cellDeviatoricShearPerSecond);
        nematicTwo += strainWeight * regimeSign *
                      (sample.deviatoricShearComponentPerSecond / sample.cellDeviatoricShearPerSecond);
        primaryStructuralWeight += strainWeight * std::abs(regimeSign);
    }

    primaryStructuralWeight += accumulatePerpendicularGradientNematic(
        sample.crustalThicknessGradientEast, sample.crustalThicknessGradientNorth, referenceCrustalThicknessGradient,
        crustalThicknessNematicMaximumWeight, nematicOne, nematicTwo);
    primaryStructuralWeight += accumulatePerpendicularGradientNematic(
        sample.elevationGradientEast, sample.elevationGradientNorth, referenceElevationGradient,
        elevationNematicMaximumWeight, nematicOne, nematicTwo);

    double slabVectorEast = 0.0;
    double slabVectorNorth = 0.0;
    if (sample.slabPullForceNewtonsPerMeter > 0.0) {
        const double directionLength = std::hypot(sample.slabPullDirectionEast, sample.slabPullDirectionNorth);
        if (directionLength > 1.0e-6) {
            const double slabWeight = sample.slabPullForceNewtonsPerMeter /
                                      (sample.slabPullForceNewtonsPerMeter + referenceSlabPullForceNewtonsPerMeter);
            slabVectorEast = slabWeight * (sample.slabPullDirectionEast / directionLength);
            slabVectorNorth = slabWeight * (sample.slabPullDirectionNorth / directionLength);
            primaryStructuralWeight += accumulatePerpendicularGradientNematic(slabVectorEast, slabVectorNorth, 0.5, 1.0,
                                                                              nematicOne, nematicTwo);
        }
    }

    const double fabricGate = 1.0 / (1.0 + 100.0 * primaryStructuralWeight);
    (void)accumulatePerpendicularGradientNematic(
        sample.dimensionlessFabricGradientEast, sample.dimensionlessFabricGradientNorth,
        referenceDimensionlessFabricGradient, fabricNematicMaximumWeight * fabricGate, nematicOne, nematicTwo);

    rawNematicOneOut = nematicOne;
    rawNematicTwoOut = nematicTwo;
    asymmetryGuideEastOut = 2.0 * slabVectorEast + 0.65 * (sample.elevationGradientEast / referenceElevationGradient) +
                            0.35 * (sample.felsicThicknessGradientEast / referenceFelsicThicknessGradient);
    asymmetryGuideNorthOut = 2.0 * slabVectorNorth +
                             0.65 * (sample.elevationGradientNorth / referenceElevationGradient) +
                             0.35 * (sample.felsicThicknessGradientNorth / referenceFelsicThicknessGradient);
}

void resolveCoherentPrincipalStrikeAndPolarity(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                               const StaticStrainRateGeometry& strainRateGeometry,
                                               std::span<const double> rawNematicOne,
                                               std::span<const double> rawNematicTwo,
                                               std::span<const double> asymmetryGuideEast,
                                               std::span<const double> asymmetryGuideNorth,
                                               ColumnDeformationFieldSnapshot& snapshot) noexcept {
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto* stencils = strainRateGeometry.cellStencils.data();

    // Non-cardinal tangent hemisphere (22.5 deg = pi/8) keeps 0, 45, 90, and 135 deg strike belts far from branch cuts.
    const double canonicalFallbackEast = std::cos(std::numbers::pi * 0.125);
    const double canonicalFallbackNorth = std::sin(std::numbers::pi * 0.125);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& stencil = stencils[cellIndex];
        double smoothedNematicOne = rawNematicOne[cellIndex];
        double smoothedNematicTwo = rawNematicTwo[cellIndex];
        const std::uint8_t neighborCount = stencil.neighborCount;
        if (neighborCount > 0U) {
            const auto& normalSelf = grid.cellDirections[cellIndex];
            const auto& eastSelf = grid.cellEastTangents[cellIndex];
            const auto& northSelf = grid.cellNorthTangents[cellIndex];
            double neighborNematicOneSum = 0.0;
            double neighborNematicTwoSum = 0.0;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighborIndex = stencil.neighborIndices[slot];
                const double neighborOne = rawNematicOne[neighborIndex];
                const double neighborTwo = rawNematicTwo[neighborIndex];
                const double transportDenominator = 1.0 + stencil.cosineAngles[slot];
                if ((neighborOne == 0.0 && neighborTwo == 0.0) || !(transportDenominator > 1.0e-12)) {
                    continue;
                }
                // Exact isometric Levi-Civita parallel transport of neighbor's east tangent onto cellIndex's tangent
                // plane:
                //   P_{j->i}(e_j) = e_j - ((e_j . r_i) / (1 + r_i . r_j)) * (r_i + r_j).
                const auto& eastNeighbor = grid.cellEastTangents[neighborIndex];
                const auto& normalNeighbor = grid.cellDirections[neighborIndex];
                const double radialProjection =
                    core::computeDotProduct(eastNeighbor, normalSelf) / transportDenominator;
                const core::Vector3Double transportedEast = core::subtractVectors(
                    eastNeighbor, core::scaleVector(core::addVectors(normalSelf, normalNeighbor), radialProjection));
                const double cosineRotation = core::computeDotProduct(transportedEast, eastSelf);
                const double sineRotation = core::computeDotProduct(transportedEast, northSelf);
                const double cosineDoubleRotation = cosineRotation * cosineRotation - sineRotation * sineRotation;
                const double sineDoubleRotation = 2.0 * cosineRotation * sineRotation;
                neighborNematicOneSum += cosineDoubleRotation * neighborOne - sineDoubleRotation * neighborTwo;
                neighborNematicTwoSum += sineDoubleRotation * neighborOne + cosineDoubleRotation * neighborTwo;
            }
            const double blendWeight = neighborNematicBlendFactor / static_cast<double>(neighborCount);
            smoothedNematicOne += blendWeight * neighborNematicOneSum;
            smoothedNematicTwo += blendWeight * neighborNematicTwoSum;
        }

        double strikeEast = 1.0;
        double strikeNorth = 0.0;
        if (std::hypot(smoothedNematicOne, smoothedNematicTwo) > 1.0e-30) {
            const double strikeAngleRadians = 0.5 * std::atan2(smoothedNematicTwo, smoothedNematicOne);
            strikeEast = std::cos(strikeAngleRadians);
            strikeNorth = std::sin(strikeAngleRadians);

            const double guideEast = asymmetryGuideEast[cellIndex];
            const double guideNorth = asymmetryGuideNorth[cellIndex];
            const double guideMagnitude = std::hypot(guideEast, guideNorth);
            bool signResolved = false;
            if (guideMagnitude > minimumGuideMagnitudeForSignAlignment) {
                // dot(strike, cross(up, guide)) = strikeNorth * guideEast - strikeEast * guideNorth.
                const double topographicAlignment = strikeNorth * guideEast - strikeEast * guideNorth;
                if (std::abs(topographicAlignment) > minimumTopographicAlignmentSine * guideMagnitude) {
                    if (topographicAlignment < 0.0) {
                        strikeEast = -strikeEast;
                        strikeNorth = -strikeNorth;
                    }
                    signResolved = true;
                }
            }
            if (!signResolved) {
                const double fallbackAlignment =
                    strikeEast * canonicalFallbackEast + strikeNorth * canonicalFallbackNorth;
                const double orthogonalAlignment =
                    -strikeEast * canonicalFallbackNorth + strikeNorth * canonicalFallbackEast;
                if (fallbackAlignment < -1.0e-12 ||
                    (std::abs(fallbackAlignment) <= 1.0e-12 && orthogonalAlignment < 0.0)) {
                    strikeEast = -strikeEast;
                    strikeNorth = -strikeNorth;
                }
            }
            const double strikeLength = std::hypot(strikeEast, strikeNorth);
            if (strikeLength > 0.0) {
                strikeEast /= strikeLength;
                strikeNorth /= strikeLength;
            }
        }

        snapshot.principalStrikeEast[cellIndex] = static_cast<float>(strikeEast);
        snapshot.principalStrikeNorth[cellIndex] = static_cast<float>(strikeNorth);

        // Project asymmetry onto right-hand cross-strike normal (strikeNorth, -strikeEast) = cross(strike, up).
        const double crossStrikeAsymmetry = sanitizeFiniteDouble(strikeNorth * asymmetryGuideEast[cellIndex] -
                                                                 strikeEast * asymmetryGuideNorth[cellIndex]);
        snapshot.scarpPolarityCrossStrike[cellIndex] =
            static_cast<float>(std::clamp(std::tanh(crossStrikeAsymmetry), -1.0, 1.0));
    }
}

} // namespace derivean::simulation::columnTectonics::detail
