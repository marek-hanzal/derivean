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
    systemOut.triangleDamageYieldActivities.resize(triangleCount);

    const bool useCachedStatic = reuseCachedStaticRheology &&
                                 systemOut.triangleAsthenosphereViscositiesPascalSeconds.size() == triangleCount &&
                                 systemOut.triangleCreepViscositiesPascalSeconds.size() == triangleCount &&
                                 systemOut.triangleEffectiveYieldStressesPascals.size() == triangleCount &&
                                 systemOut.triangleIntactCreepViscositiesPascalSeconds.size() == triangleCount &&
                                 systemOut.triangleIntactYieldStressesPascals.size() == triangleCount;
    if (!useCachedStatic) {
        systemOut.triangleAsthenosphereViscositiesPascalSeconds.resize(triangleCount);
        systemOut.triangleCreepViscositiesPascalSeconds.resize(triangleCount);
        systemOut.triangleEffectiveYieldStressesPascals.resize(triangleCount);
        systemOut.triangleIntactCreepViscositiesPascalSeconds.resize(triangleCount);
        systemOut.triangleIntactYieldStressesPascals.resize(triangleCount);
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
            double intactCreepViscosity = 0.0;
            double intactYieldStress = 0.0;
            if (useCachedStatic) {
                meanAsthenosphereViscosity = systemOut.triangleAsthenosphereViscositiesPascalSeconds[triangleIndex];
                creepViscosity = systemOut.triangleCreepViscositiesPascalSeconds[triangleIndex];
                effectiveYieldStress = systemOut.triangleEffectiveYieldStressesPascals[triangleIndex];
                intactCreepViscosity = systemOut.triangleIntactCreepViscositiesPascalSeconds[triangleIndex];
                intactYieldStress = systemOut.triangleIntactYieldStressesPascals[triangleIndex];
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
                // viscosity, and partial-melt fluidMobility blends strictly in log-viscosity space (Costa et al. 2009).
                const double localizedDamage = meanDamage * meanDamage;
                const double cappedIntactRatio =
                    std::clamp(meanIntactCreepViscosity / meanAsthenosphereViscosity, 1.0, maximumViscosityRatio);
                const double intactLogRatio = std::log(cappedIntactRatio);
                const double solidDamagedLogRatio = (1.0 - damageCreepExponent * localizedDamage) * intactLogRatio;
                const double solidCoherence = 1.0 - meanFluidMobility;
                const double blendedRatio = std::exp(solidCoherence * solidDamagedLogRatio);
                creepViscosity = meanAsthenosphereViscosity * blendedRatio;
                intactCreepViscosity = meanAsthenosphereViscosity * std::exp(solidCoherence * intactLogRatio);
                intactYieldStress = std::max(1.0e4, meanYieldStress * yieldStrengthScale);
                effectiveYieldStress =
                    std::max(1.0e4, intactYieldStress * (1.0 - damageYieldWeakening * localizedDamage));

                systemOut.triangleAsthenosphereViscositiesPascalSeconds[triangleIndex] = meanAsthenosphereViscosity;
                systemOut.triangleCreepViscositiesPascalSeconds[triangleIndex] = creepViscosity;
                systemOut.triangleEffectiveYieldStressesPascals[triangleIndex] = effectiveYieldStress;
                systemOut.triangleIntactCreepViscositiesPascalSeconds[triangleIndex] = intactCreepViscosity;
                systemOut.triangleIntactYieldStressesPascals[triangleIndex] = intactYieldStress;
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

            // Andersonian / Mohr-Coulomb depth-integrated brittle yield asymmetry (Byerlee 1978; Brace & Kohlstedt
            // 1980; Turcotte & Schubert 2014): for friction mu ~ 0.6, normal faulting (extensionFactor = +1) yields
            // at ~0.40x thrust compression (extensionFactor = -1), with strike-slip intermediate at 0.70x.
            const double extensionFactor =
                strainRateInvariant > 1.0e-30 ? std::clamp(horizontalDivergence / strainRateInvariant, -1.0, 1.0) : 0.0;
            const double regimeYieldScale = 0.70 - 0.30 * extensionFactor;
            const double regimeEffectiveYieldStress = std::max(1.0e4, effectiveYieldStress * regimeYieldScale);

            const double unconstrainedViscousStress = 2.0 * creepViscosity * strainRateInvariant;
            const double rawEffectiveViscosity =
                creepViscosity / (1.0 + unconstrainedViscousStress / regimeEffectiveYieldStress);
            const double effectiveViscosity = std::max(rawEffectiveViscosity, meanAsthenosphereViscosity);
            const double plasticYieldFraction = creepViscosity > meanAsthenosphereViscosity
                                                    ? std::clamp(1.0 - (effectiveViscosity / creepViscosity), 0.0, 1.0)
                                                    : 0.0;

            // Evaluate damage-driving shear-zone yield activity against intact creep vs. intact regime yield stress
            // (Bercovici & Ricard 2014): matches plasticYieldFraction identically on intact plates (D = 0) while
            // preventing exponential viscosity weakening from self-extinguishing active mature boundaries (D -> 1).
            const double intactRegimeYieldStress = std::max(1.0e4, intactYieldStress * regimeYieldScale);
            const double intactViscousStress = 2.0 * intactCreepViscosity * strainRateInvariant;
            const double rawIntactEffectiveViscosity =
                intactCreepViscosity / (1.0 + intactViscousStress / intactRegimeYieldStress);
            const double intactEffectiveViscosity = std::max(rawIntactEffectiveViscosity, meanAsthenosphereViscosity);
            const double damageYieldActivity =
                intactCreepViscosity > meanAsthenosphereViscosity
                    ? std::clamp(1.0 - (intactEffectiveViscosity / intactCreepViscosity), 0.0, 1.0)
                    : 0.0;

            systemOut.triangleEffectiveViscositiesPascalSeconds[triangleIndex] = effectiveViscosity;
            systemOut.triangleStrainRateInvariantsPerSecond[triangleIndex] = strainRateInvariant;
            systemOut.trianglePlasticYieldFractions[triangleIndex] = plasticYieldFraction;
            systemOut.triangleDamageYieldActivities[triangleIndex] = damageYieldActivity;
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
