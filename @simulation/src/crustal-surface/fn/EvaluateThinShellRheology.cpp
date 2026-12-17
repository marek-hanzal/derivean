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

    const bool useCachedStatic = reuseCachedStaticRheology &&
                                 systemOut.triangleAsthenosphereViscositiesPascalSeconds.size() == triangleCount &&
                                 systemOut.triangleCreepViscositiesPascalSeconds.size() == triangleCount &&
                                 systemOut.triangleEffectiveYieldStressesPascals.size() == triangleCount;
    if (!useCachedStatic) {
        systemOut.triangleAsthenosphereViscositiesPascalSeconds.resize(triangleCount);
        systemOut.triangleCreepViscositiesPascalSeconds.resize(triangleCount);
        systemOut.triangleEffectiveYieldStressesPascals.resize(triangleCount);
    }

    const double inverseRadius = 1.0 / std::max(planetRadiusMeters, 1.0);
    const double maximumViscosityRatio = std::max(configuration.maximumLithosphereToAsthenosphereViscosityRatio, 1.0);
    const double yieldStrengthScale = std::clamp(configuration.lithosphericYieldStrengthScaleFactor, 1.0e-3, 1.0);
    const double damageYieldWeakening = std::clamp(configuration.maximumDamageYieldWeakeningFraction, 0.0, 0.98);
    const double damageCreepExponent = std::clamp(configuration.maximumDamageViscosityReductionExponent, 0.0, 0.98);
    const bool hasVelocity = velocityEastNorthInterleaved.size() >= 2U * surfaceGrid.totalCellCount;

    const auto evaluateRange = [&](std::size_t beginTriangle, std::size_t endTriangle) noexcept {
        for (std::size_t triangleIndex = beginTriangle; triangleIndex < endTriangle; ++triangleIndex) {
            const auto& vertices = surfaceGrid.triangles[triangleIndex].vertexIndices;
            const auto& frame = triangleFrames[triangleIndex];

            double meanAsthenosphereViscosity = 0.0;
            double creepViscosity = 0.0;
            double effectiveYieldStress = 0.0;
            if (useCachedStatic) {
                meanAsthenosphereViscosity = systemOut.triangleAsthenosphereViscositiesPascalSeconds[triangleIndex];
                creepViscosity = systemOut.triangleCreepViscositiesPascalSeconds[triangleIndex];
                effectiveYieldStress = systemOut.triangleEffectiveYieldStressesPascals[triangleIndex];
            } else {
                double meanIntactCreepViscosity = 0.0;
                double meanYieldStress = 0.0;
                double meanDamage = 0.0;
                double meanFluidMobility = 0.0;
                for (std::uint32_t cell : vertices) {
                    meanAsthenosphereViscosity += inputs.asthenosphereViscosityPascalSeconds[cell];
                    meanIntactCreepViscosity += inputs.intactCreepViscosityPascalSeconds[cell];
                    meanYieldStress += inputs.intactYieldStressPascals[cell];
                    meanDamage += static_cast<double>(plasticDamage[cell]);
                    meanFluidMobility += inputs.fluidMobilityFactors[cell];
                }
                constexpr double oneThird = 1.0 / 3.0;
                meanAsthenosphereViscosity = std::max(meanAsthenosphereViscosity * oneThird, 1.0);
                meanIntactCreepViscosity = std::max(meanIntactCreepViscosity * oneThird, meanAsthenosphereViscosity);
                meanYieldStress = std::max(meanYieldStress * oneThird, 1.0e4);
                meanDamage = std::clamp(meanDamage * oneThird, 0.0, 1.0);
                meanFluidMobility = std::clamp(meanFluidMobility * oneThird, 0.0, 1.0);

                // Percolation-localized grain-size reduction (Bercovici & Ricard 2014): isolated sub-yield microcracks
                // (D << 1) leave intact plate interiors rigid while connected shear-zone damage (D -> 1) collapses
                // viscosity.
                const double localizedDamage = meanDamage * meanDamage;
                const double cappedIntactRatio =
                    std::clamp(meanIntactCreepViscosity / meanAsthenosphereViscosity, 1.0, maximumViscosityRatio);
                const double solidDamagedRatio =
                    std::pow(cappedIntactRatio, 1.0 - damageCreepExponent * localizedDamage);
                const double blendedRatio = 1.0 + (1.0 - meanFluidMobility) * (solidDamagedRatio - 1.0);
                creepViscosity = meanAsthenosphereViscosity * blendedRatio;
                effectiveYieldStress = std::max(1.0e4, meanYieldStress * yieldStrengthScale *
                                                           (1.0 - damageYieldWeakening * localizedDamage));

                systemOut.triangleAsthenosphereViscositiesPascalSeconds[triangleIndex] = meanAsthenosphereViscosity;
                systemOut.triangleCreepViscositiesPascalSeconds[triangleIndex] = creepViscosity;
                systemOut.triangleEffectiveYieldStressesPascals[triangleIndex] = effectiveYieldStress;
            }

            double strainRateInvariant = 0.0;
            if (frame.valid && hasVelocity) {
                double strainAxisUU = 0.0;
                double strainAxisWW = 0.0;
                double engineeringShearUW = 0.0;
                for (std::size_t localVertex = 0U; localVertex < 3U; ++localVertex) {
                    const std::uint32_t cell = vertices[localVertex];
                    const double velocityEast = velocityEastNorthInterleaved[2U * cell];
                    const double velocityNorth = velocityEastNorthInterleaved[2U * cell + 1U];
                    const auto& projection = frame.tangentProjectionMatrices[localVertex];
                    const double velocityU = projection[0] * velocityEast + projection[1] * velocityNorth;
                    const double velocityW = projection[2] * velocityEast + projection[3] * velocityNorth;
                    strainAxisUU += frame.gradientAlongAxisU[localVertex] * velocityU;
                    strainAxisWW += frame.gradientAlongAxisW[localVertex] * velocityW;
                    engineeringShearUW += frame.gradientAlongAxisW[localVertex] * velocityU +
                                          frame.gradientAlongAxisU[localVertex] * velocityW;
                }
                strainAxisUU *= inverseRadius;
                strainAxisWW *= inverseRadius;
                const double shearStrainUW = 0.5 * engineeringShearUW * inverseRadius;
                const double invariantSquared = strainAxisUU * strainAxisUU + strainAxisWW * strainAxisWW +
                                                strainAxisUU * strainAxisWW + shearStrainUW * shearStrainUW;
                strainRateInvariant = std::sqrt(std::max(0.0, invariantSquared));
            }

            const double unconstrainedViscousStress = 2.0 * creepViscosity * strainRateInvariant;
            const double rawEffectiveViscosity =
                creepViscosity / (1.0 + unconstrainedViscousStress / effectiveYieldStress);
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
