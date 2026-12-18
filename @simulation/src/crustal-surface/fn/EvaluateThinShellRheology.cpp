#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"

#include "crustal-surface/fn/ThinShellTriangleGeometry.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalSurface {

void evaluateThinShellTriangleRheology(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                       double planetRadiusMeters, const ThinShellCellInputs& inputs,
                                       std::span<const float> plasticDamage,
                                       std::span<const double> velocityEastNorthInterleaved,
                                       const CrustalSurfaceConfiguration& configuration,
                                       ThinShellAssembledSystem& systemOut, core::WorkQueue* workQueue,
                                       bool reuseCachedStaticRheology) {
    if (!systemOut.topology || systemOut.topology->cellCount != surfaceGrid.totalCellCount) {
        systemOut.topology = acquireThinShellMeshTopology(surfaceGrid);
    }
    const auto& triangleFrames = systemOut.topology->triangleFrames;
    const std::size_t triangleCount = surfaceGrid.triangles.size();
    systemOut.triangleEffectiveViscositiesPascalSeconds.resize(triangleCount);
    systemOut.triangleStrainRateInvariantsPerSecond.resize(triangleCount);
    systemOut.trianglePlasticYieldFractions.resize(triangleCount);

    const bool hasRegimeYieldInputs = inputs.intactThrustYieldStressPascals.size() == surfaceGrid.totalCellCount &&
                                      inputs.intactStrikeSlipYieldStressPascals.size() == surfaceGrid.totalCellCount &&
                                      inputs.intactNormalYieldStressPascals.size() == surfaceGrid.totalCellCount;
    const bool useCachedStatic =
        reuseCachedStaticRheology && systemOut.triangleAsthenosphereViscositiesPascalSeconds.size() == triangleCount &&
        systemOut.triangleCreepViscositiesPascalSeconds.size() == triangleCount &&
        systemOut.triangleEffectiveYieldStressesPascals.size() == triangleCount &&
        systemOut.triangleInternalFrictionCoefficients.size() == triangleCount &&
        systemOut.triangleHasRegimeSeparatedYieldStresses == hasRegimeYieldInputs &&
        (!hasRegimeYieldInputs || (systemOut.triangleThrustYieldStressesPascals.size() == triangleCount &&
                                   systemOut.triangleStrikeSlipYieldStressesPascals.size() == triangleCount &&
                                   systemOut.triangleNormalYieldStressesPascals.size() == triangleCount));
    if (!useCachedStatic) {
        systemOut.triangleAsthenosphereViscositiesPascalSeconds.resize(triangleCount);
        systemOut.triangleCreepViscositiesPascalSeconds.resize(triangleCount);
        systemOut.triangleEffectiveYieldStressesPascals.resize(triangleCount);
        systemOut.triangleInternalFrictionCoefficients.resize(triangleCount);
        systemOut.triangleHasRegimeSeparatedYieldStresses = hasRegimeYieldInputs;
        if (hasRegimeYieldInputs) {
            systemOut.triangleThrustYieldStressesPascals.resize(triangleCount);
            systemOut.triangleStrikeSlipYieldStressesPascals.resize(triangleCount);
            systemOut.triangleNormalYieldStressesPascals.resize(triangleCount);
        } else {
            systemOut.triangleThrustYieldStressesPascals.clear();
            systemOut.triangleStrikeSlipYieldStressesPascals.clear();
            systemOut.triangleNormalYieldStressesPascals.clear();
        }
    }

    const double inverseRadius = 1.0 / std::max(planetRadiusMeters, 1.0);
    const double maximumViscosityRatio = std::max(configuration.maximumLithosphereToAsthenosphereViscosityRatio, 1.0);
    const double damageYieldWeakening = std::clamp(configuration.maximumDamageYieldWeakeningFraction, 0.0, 0.98);
    const double damageCreepExponent = std::clamp(configuration.maximumDamageViscosityReductionExponent, 0.0, 0.98);
    const bool hasFrictionCoefficients = inputs.internalFrictionCoefficients.size() == surfaceGrid.totalCellCount;
    constexpr double defaultSilicateFrictionCoefficient = 0.60;
    const bool hasVelocity = velocityEastNorthInterleaved.size() >= 2U * surfaceGrid.totalCellCount;

    const auto evaluateRange = [&](std::size_t beginTriangle, std::size_t endTriangle) noexcept {
        for (std::size_t triangleIndex = beginTriangle; triangleIndex < endTriangle; ++triangleIndex) {
            const auto& vertices = surfaceGrid.triangles[triangleIndex].vertexIndices;
            const auto& frame = triangleFrames[triangleIndex];

            double meanAsthenosphereViscosity = 0.0;
            double creepViscosity = 0.0;
            double effectiveYieldStress = 0.0;
            double thrustYieldStress = 0.0;
            double strikeSlipYieldStress = 0.0;
            double normalYieldStress = 0.0;
            double meanFrictionCoefficient = defaultSilicateFrictionCoefficient;
            if (useCachedStatic) {
                meanAsthenosphereViscosity = systemOut.triangleAsthenosphereViscositiesPascalSeconds[triangleIndex];
                creepViscosity = systemOut.triangleCreepViscositiesPascalSeconds[triangleIndex];
                effectiveYieldStress = systemOut.triangleEffectiveYieldStressesPascals[triangleIndex];
                meanFrictionCoefficient = systemOut.triangleInternalFrictionCoefficients[triangleIndex];
                if (hasRegimeYieldInputs) {
                    thrustYieldStress = systemOut.triangleThrustYieldStressesPascals[triangleIndex];
                    strikeSlipYieldStress = systemOut.triangleStrikeSlipYieldStressesPascals[triangleIndex];
                    normalYieldStress = systemOut.triangleNormalYieldStressesPascals[triangleIndex];
                }
            } else {
                double meanIntactCreepViscosity = 0.0;
                double meanYieldStress = 0.0;
                double meanThrustYield = 0.0;
                double meanStrikeSlipYield = 0.0;
                double meanNormalYield = 0.0;
                double meanDamage = 0.0;
                double meanFluidMobility = 0.0;
                double frictionSum = 0.0;
                for (std::uint32_t cell : vertices) {
                    meanAsthenosphereViscosity += inputs.asthenosphereViscosityPascalSeconds[cell];
                    meanIntactCreepViscosity += inputs.intactCreepViscosityPascalSeconds[cell];
                    meanYieldStress += inputs.intactYieldStressPascals[cell];
                    if (hasRegimeYieldInputs) {
                        meanThrustYield += inputs.intactThrustYieldStressPascals[cell];
                        meanStrikeSlipYield += inputs.intactStrikeSlipYieldStressPascals[cell];
                        meanNormalYield += inputs.intactNormalYieldStressPascals[cell];
                    }
                    meanDamage += static_cast<double>(plasticDamage[cell]);
                    meanFluidMobility += inputs.fluidMobilityFactors[cell];
                    frictionSum += hasFrictionCoefficients ? std::max(inputs.internalFrictionCoefficients[cell], 0.0)
                                                           : defaultSilicateFrictionCoefficient;
                }
                constexpr double oneThird = 1.0 / 3.0;
                meanAsthenosphereViscosity = std::max(meanAsthenosphereViscosity * oneThird, 1.0);
                meanIntactCreepViscosity = std::max(meanIntactCreepViscosity * oneThird, meanAsthenosphereViscosity);
                meanYieldStress = std::max(meanYieldStress * oneThird, 1.0e4);
                meanDamage = std::clamp(meanDamage * oneThird, 0.0, 1.0);
                meanFluidMobility = std::clamp(meanFluidMobility * oneThird, 0.0, 1.0);
                meanFrictionCoefficient = std::max(frictionSum * oneThird, 0.0);

                // Percolation-localized grain-size reduction (Bercovici & Ricard 2014): isolated sub-yield microcracks
                // (D << 1) leave intact plate interiors rigid while connected shear-zone damage (D -> 1) collapses
                // viscosity, and partial-melt fluidMobility blends strictly in log-viscosity space (Costa et al. 2009).
                // Physical pore-fluid pressure ratio lambda and regime-separated Mohr-Coulomb brittle vs isotropic
                // ductile envelopes are integrated directly in PopulateThinShellInputs (Astra M2).
                const double localizedDamage = meanDamage * meanDamage;
                const double damageYieldFactor = 1.0 - damageYieldWeakening * localizedDamage;
                const double cappedIntactRatio =
                    std::clamp(meanIntactCreepViscosity / meanAsthenosphereViscosity, 1.0, maximumViscosityRatio);
                const double solidDamagedLogRatio =
                    (1.0 - damageCreepExponent * localizedDamage) * std::log(cappedIntactRatio);
                const double solidCoherence = 1.0 - meanFluidMobility;
                const double blendedRatio = std::exp(solidCoherence * solidDamagedLogRatio);
                creepViscosity = meanAsthenosphereViscosity * blendedRatio;
                effectiveYieldStress = std::max(1.0e4, meanYieldStress * damageYieldFactor);

                systemOut.triangleAsthenosphereViscositiesPascalSeconds[triangleIndex] = meanAsthenosphereViscosity;
                systemOut.triangleCreepViscositiesPascalSeconds[triangleIndex] = creepViscosity;
                systemOut.triangleEffectiveYieldStressesPascals[triangleIndex] = effectiveYieldStress;
                systemOut.triangleInternalFrictionCoefficients[triangleIndex] = meanFrictionCoefficient;
                if (hasRegimeYieldInputs) {
                    thrustYieldStress = std::max(1.0e4, (meanThrustYield * oneThird) * damageYieldFactor);
                    strikeSlipYieldStress = std::max(1.0e4, (meanStrikeSlipYield * oneThird) * damageYieldFactor);
                    normalYieldStress = std::max(1.0e4, (meanNormalYield * oneThird) * damageYieldFactor);
                    systemOut.triangleThrustYieldStressesPascals[triangleIndex] = thrustYieldStress;
                    systemOut.triangleStrikeSlipYieldStressesPascals[triangleIndex] = strikeSlipYieldStress;
                    systemOut.triangleNormalYieldStressesPascals[triangleIndex] = normalYieldStress;
                }
            }

            double strainRateInvariant = 0.0;
            double horizontalDivergence = 0.0;
            if (frame.valid && hasVelocity) {
                const std::array<double, 3> vertexVelocityEast{
                    velocityEastNorthInterleaved[2U * vertices[0]],
                    velocityEastNorthInterleaved[2U * vertices[1]],
                    velocityEastNorthInterleaved[2U * vertices[2]],
                };
                const std::array<double, 3> vertexVelocityNorth{
                    velocityEastNorthInterleaved[2U * vertices[0] + 1U],
                    velocityEastNorthInterleaved[2U * vertices[1] + 1U],
                    velocityEastNorthInterleaved[2U * vertices[2] + 1U],
                };
                const TriangleSymmetricStrainRate strain =
                    evaluateTriangleSymmetricStrainRate(frame, inverseRadius, vertexVelocityEast, vertexVelocityNorth);
                const double strainAxisUU = strain.epsilonAxisUUPerSecond;
                const double strainAxisWW = strain.epsilonAxisWWPerSecond;
                const double shearStrainUW = strain.epsilonAxisUWPerSecond;
                horizontalDivergence = strainAxisUU + strainAxisWW;
                const double invariantSquared = strainAxisUU * strainAxisUU + strainAxisWW * strainAxisWW +
                                                strainAxisUU * strainAxisWW + shearStrainUW * shearStrainUW;
                strainRateInvariant = std::sqrt(std::max(0.0, invariantSquared));
            }

            // Exact Andersonian Mohr-Coulomb differential yield stress asymmetry derived directly from local EOS
            // internal friction coefficient mu (Anderson 1905; Sibson 1974; Byerlee 1978; Kohlstedt et al. 1995;
            // Turcotte & Schubert 2014). When regime-separated yield profiles are supplied from
            // PopulateThinShellInputs, brittle asymmetry was applied strictly to the brittle branch before min(brittle,
            // ductile), preserving exact 1:1:1 isotropy in purely ductile hot columns (Astra M2).
            const double extensionFactor =
                strainRateInvariant > 1.0e-30 ? std::clamp(horizontalDivergence / strainRateInvariant, -1.0, 1.0) : 0.0;
            double regimeEffectiveYieldStress = effectiveYieldStress;
            if (hasRegimeYieldInputs) {
                const double interpolatedRegimeYield =
                    extensionFactor >= 0.0
                        ? (strikeSlipYieldStress + extensionFactor * (normalYieldStress - strikeSlipYieldStress))
                        : (strikeSlipYieldStress + (-extensionFactor) * (thrustYieldStress - strikeSlipYieldStress));
                regimeEffectiveYieldStress = std::max(1.0e4, interpolatedRegimeYield);
            } else {
                const double regimeYieldScale =
                    computeAndersonMohrCoulombYieldRatio(meanFrictionCoefficient, extensionFactor);
                regimeEffectiveYieldStress = std::max(1.0e4, effectiveYieldStress * regimeYieldScale);
            }

            const double unconstrainedViscousStress = 2.0 * creepViscosity * strainRateInvariant;
            const double rawEffectiveViscosity =
                creepViscosity / (1.0 + unconstrainedViscousStress / regimeEffectiveYieldStress);
            const double effectiveViscosity = std::max(rawEffectiveViscosity, meanAsthenosphereViscosity);
            const double plasticYieldFraction = creepViscosity > meanAsthenosphereViscosity
                                                    ? std::clamp(1.0 - (effectiveViscosity / creepViscosity), 0.0, 1.0)
                                                    : 0.0;

            systemOut.triangleEffectiveViscositiesPascalSeconds[triangleIndex] = effectiveViscosity;
            systemOut.triangleStrainRateInvariantsPerSecond[triangleIndex] = strainRateInvariant;
            systemOut.trianglePlasticYieldFractions[triangleIndex] = plasticYieldFraction;
        }
    };

    constexpr std::size_t chunkSize = 1024U;
    if (workQueue != nullptr && triangleCount >= 2U * chunkSize) {
        const std::size_t chunkCount = (triangleCount + chunkSize - 1U) / chunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t beginIndex = chunkIndex * chunkSize;
            const std::size_t endIndex = std::min(beginIndex + chunkSize, triangleCount);
            evaluateRange(beginIndex, endIndex);
        });
    } else {
        evaluateRange(0U, triangleCount);
    }
}

} // namespace derivean::simulation::crustalSurface
