#pragma once

#include "surface-relief/fn/InternalNematicOrientationInterpolation.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalColumnProvenanceHelpers.hpp"
#include "terrain-archetypes/fn/InternalDirectColumnTriangleCacheHelpers.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

inline void populateDirectColumnScalarsFromCachedEntry(const DirectColumnTriangleCache::CachedTriangleEntry& entry,
                                                       const std::array<double, 3U>& barycentricWeights,
                                                       WorldArchetypeContext& contextInOut) noexcept {
    double fabricSum = 0.0;
    if (entry.hasSourceColumns) {
        double lithosphereSum = 0.0;
        double crustalThicknessSum = 0.0;
        double soilThicknessSum = 0.0;
        double poreMoistureSum = 0.0;
        double snowMassSum = 0.0;
        double basaltSum = 0.0;
        double felsicSum = 0.0;
        double carbonateSum = 0.0;
        double biogenicCarbonateSum = 0.0;
        double surfaceIronSum = 0.0;
        double coarseSiliciclasticSum = 0.0;
        double fineSiliciclasticSum = 0.0;
        double carbonateThicknessSum = 0.0;
        double evaporiteThicknessSum = 0.0;
        double lithificationSum = 0.0;
        double glacialErosionSum = 0.0;
        double vegetationCarbonSum = 0.0;
        double extrusiveEdificeSum = 0.0;
        double strainRateSum = 0.0;
        double signedConvergenceSum = 0.0;
        double heatFluxSum = 0.0;

        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const double weight = barycentricWeights[corner];
            if (!(weight > 0.0)) {
                continue;
            }
            const auto& scalars = entry.columnCorners[corner];
            lithosphereSum += weight * scalars.lithosphereThicknessMeters;
            crustalThicknessSum += weight * scalars.crustalTotalThicknessMeters;
            soilThicknessSum += weight * scalars.soilThicknessMeters;
            poreMoistureSum += weight * scalars.poreMoistureFraction;
            snowMassSum += weight * scalars.snowMassKilogramsPerSquareMeter;
            basaltSum += weight * scalars.basaltFraction;
            felsicSum += weight * scalars.felsicFraction;
            carbonateSum += weight * scalars.carbonateFraction;
            biogenicCarbonateSum += weight * scalars.biogenicCarbonateFraction;
            surfaceIronSum += weight * scalars.surfaceIronFraction;
            coarseSiliciclasticSum += weight * scalars.coarseSiliciclasticThicknessMeters;
            fineSiliciclasticSum += weight * scalars.fineSiliciclasticThicknessMeters;
            carbonateThicknessSum += weight * scalars.carbonateThicknessMeters;
            evaporiteThicknessSum += weight * scalars.evaporiteThicknessMeters;
            lithificationSum += weight * scalars.sedimentLithificationFraction;
            glacialErosionSum += weight * scalars.glacialErosionDepthMeters;
            vegetationCarbonSum += weight * scalars.vegetationCarbonKilogramsPerSquareMeter;
            extrusiveEdificeSum += weight * scalars.extrusiveEdificeThicknessMeters;
            strainRateSum += weight * scalars.strainRatePerSecond;
            if (!entry.hasValidProcessFields) {
                signedConvergenceSum += weight * scalars.signedConvergencePerSecond;
            }
            fabricSum += weight * scalars.lithosphereFabric;
            heatFluxSum += weight * scalars.liveThermalFluxWattsPerSquareMeter;
        }

        contextInOut.lithosphereThicknessMeters = lithosphereSum;
        contextInOut.crustalTotalThicknessMeters = crustalThicknessSum;
        contextInOut.soilThicknessMeters = soilThicknessSum;
        contextInOut.poreMoistureFraction = std::clamp(poreMoistureSum, 0.0, 1.0);
        contextInOut.snowMassKilogramsPerSquareMeter = std::max(0.0, snowMassSum);
        contextInOut.basaltFraction = std::clamp(basaltSum, 0.0, 1.0);
        contextInOut.felsicFraction = std::clamp(felsicSum, 0.0, 1.0);
        contextInOut.carbonateFraction = std::clamp(carbonateSum, 0.0, 1.0);
        contextInOut.biogenicCarbonateFraction = std::clamp(biogenicCarbonateSum, 0.0, 1.0);
        contextInOut.surfaceIronFraction = std::clamp(surfaceIronSum, 0.0, 1.0);
        contextInOut.coarseSiliciclasticThicknessMeters = std::max(0.0, coarseSiliciclasticSum);
        contextInOut.fineSiliciclasticThicknessMeters = std::max(0.0, fineSiliciclasticSum);
        contextInOut.carbonateThicknessMeters = std::max(0.0, carbonateThicknessSum);
        contextInOut.evaporiteThicknessMeters = std::max(0.0, evaporiteThicknessSum);
        contextInOut.sedimentLithificationFraction = std::clamp(lithificationSum, 0.0, 1.0);
        contextInOut.glacialErosionDepthMeters = std::max(0.0, glacialErosionSum);
        contextInOut.vegetationCarbonKilogramsPerSquareMeter = std::max(0.0, vegetationCarbonSum);
        contextInOut.extrusiveEdificeThicknessMeters = std::max(0.0, extrusiveEdificeSum);
        contextInOut.strainRatePerSecond = std::max(0.0, strainRateSum);
        if (!entry.hasValidProcessFields) {
            contextInOut.signedConvergencePerSecond = sanitizeFiniteDouble(signedConvergenceSum, 0.0);
        }
        contextInOut.liveThermalFluxWattsPerSquareMeter = std::max(0.0, heatFluxSum);
    }

    if (entry.hasValidProcessFields) {
        const float weightZero = static_cast<float>(barycentricWeights[0U]);
        const float weightOne = static_cast<float>(barycentricWeights[1U]);
        const float weightTwo = static_cast<float>(barycentricWeights[2U]);
        const auto& corners = entry.processCorners;
        const auto blendFloat = [&](auto memberPointer) noexcept -> float {
            return weightZero * (corners[0U].*memberPointer) + weightOne * (corners[1U].*memberPointer) +
                   weightTwo * (corners[2U].*memberPointer);
        };

        contextInOut.budykoAridityIndex = std::clamp(
            sanitizeFiniteDouble(
                static_cast<double>(blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::budykoAridityIndex)),
                1.0),
            0.0, 100.0);
        contextInOut.runoffDischargeCubicMetersPerSecond = sanitizeNonNegativeDouble(static_cast<double>(
            blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::runoffDischargeCubicMetersPerSecond)));
        contextInOut.signedConvergencePerSecond =
            sanitizeFiniteDouble(static_cast<double>(blendFloat(
                                     &DirectColumnTriangleCache::ProcessCornerScalars::signedConvergencePerSecond)),
                                 contextInOut.signedConvergencePerSecond);

        double resolvedStrikeEast = 1.0;
        double resolvedStrikeNorth = 0.0;
        double resolvedStrikeCoherence = 0.0;
        if (!entry.allCornersZeroStrikeCoherence) {
            std::array<glm::dvec2, 3U> resolvedCornerStrikes{};
            const glm::dvec3 targetDirectionUnit{contextInOut.unitDirection.coordinateX,
                                                 contextInOut.unitDirection.coordinateY,
                                                 contextInOut.unitDirection.coordinateZ};
            if (entry.allCornersHaveDirections && glm::dot(targetDirectionUnit, targetDirectionUnit) > 1.0e-12) {
                const glm::dvec3 targetNormal = glm::normalize(targetDirectionUnit);
                glm::dvec3 targetEast{};
                glm::dvec3 targetNorth{};
                surfaceExplorer::detail::computeSphericalEastNorthAxes(targetNormal, targetEast, targetNorth);
                for (std::size_t corner = 0U; corner < 3U; ++corner) {
                    const glm::dvec3 transported = surfaceExplorer::detail::parallelTransportTangentVector(
                        corners[corner].cornerNormalUnit, targetNormal, corners[corner].principalStrikeWorldVector);
                    resolvedCornerStrikes[corner] = {glm::dot(transported, targetEast),
                                                     glm::dot(transported, targetNorth)};
                }
            } else {
                for (std::size_t corner = 0U; corner < 3U; ++corner) {
                    resolvedCornerStrikes[corner] = {static_cast<double>(corners[corner].principalStrikeEast),
                                                     static_cast<double>(corners[corner].principalStrikeNorth)};
                }
            }
            const std::array<double, 3U> cornerCoherences{static_cast<double>(corners[0U].principalStrikeCoherence),
                                                          static_cast<double>(corners[1U].principalStrikeCoherence),
                                                          static_cast<double>(corners[2U].principalStrikeCoherence)};
            const surfaceExplorer::NematicStrikeInterpolationResult resolvedStrike =
                surfaceExplorer::interpolateNematicStrikeWithCoherence(resolvedCornerStrikes, barycentricWeights,
                                                                       cornerCoherences);
            resolvedStrikeEast = static_cast<double>(static_cast<float>(resolvedStrike.strikeEastNorth.x));
            resolvedStrikeNorth = static_cast<double>(static_cast<float>(resolvedStrike.strikeEastNorth.y));
            resolvedStrikeCoherence = sanitizeClampedUnitDouble(resolvedStrike.coherence);
        }

        const double strikeLength = std::hypot(resolvedStrikeEast, resolvedStrikeNorth);
        if (std::isfinite(strikeLength) && strikeLength > 1.0e-6) {
            contextInOut.tectonicStrikeWorldUnit =
                computeTectonicStrikeWorldUnitFromEastNorth(contextInOut.unitDirection, resolvedStrikeEast,
                                                            resolvedStrikeNorth, core::Vector3Double{0.0, 0.0, 0.0});
            contextInOut.lithosphereFabricStrength =
                std::max(resolvedStrikeCoherence, std::clamp(std::abs(fabricSum), 0.0, 1.0));
        } else {
            contextInOut.tectonicStrikeWorldUnit =
                computeTectonicStrikeWorldUnitFromFabric(contextInOut.unitDirection, fabricSum);
            contextInOut.lithosphereFabricStrength = std::clamp(std::abs(fabricSum), 0.0, 1.0);
        }
        const double windEast = static_cast<double>(
            blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::surfaceWindEastMetersPerSecond));
        const double windNorth = static_cast<double>(
            blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::surfaceWindNorthMetersPerSecond));
        contextInOut.prevailingWindWorldVectorMetersPerSecond =
            computeTangentWorldVectorFromEastNorth(contextInOut.unitDirection, windEast, windNorth);

        if (!entry.hasSourceColumns) {
            contextInOut.crustalTotalThicknessMeters = sanitizeNonNegativeDouble(static_cast<double>(
                blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::crustalThicknessMeters)));
            contextInOut.soilThicknessMeters = sanitizeNonNegativeDouble(
                static_cast<double>(blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::soilThicknessMeters)));
            contextInOut.strainRatePerSecond =
                std::max(sanitizeNonNegativeDouble(static_cast<double>(blendFloat(
                             &DirectColumnTriangleCache::ProcessCornerScalars::deviatoricShearRatePerSecond))),
                         std::abs(contextInOut.signedConvergencePerSecond));
            contextInOut.coarseSiliciclasticThicknessMeters = sanitizeNonNegativeDouble(static_cast<double>(
                blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::coarseSiliciclasticThicknessMeters)));
            contextInOut.fineSiliciclasticThicknessMeters = sanitizeNonNegativeDouble(static_cast<double>(
                blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::fineSiliciclasticThicknessMeters)));
            const float blendedCarbonateThickness =
                blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::carbonateThicknessMeters);
            contextInOut.carbonateThicknessMeters =
                sanitizeNonNegativeDouble(static_cast<double>(blendedCarbonateThickness));
            contextInOut.evaporiteThicknessMeters = sanitizeNonNegativeDouble(static_cast<double>(
                blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::evaporiteThicknessMeters)));
            contextInOut.sedimentLithificationFraction = sanitizeClampedUnitDouble(static_cast<double>(
                blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::sedimentLithificationFraction)));
            contextInOut.glacialErosionDepthMeters = sanitizeNonNegativeDouble(static_cast<double>(
                blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::glacialErosionDepthMeters)));
            contextInOut.vegetationCarbonKilogramsPerSquareMeter =
                sanitizeNonNegativeDouble(static_cast<double>(blendFloat(
                    &DirectColumnTriangleCache::ProcessCornerScalars::vegetationBiomassKilogramsPerSquareMeter)));
            contextInOut.extrusiveEdificeThicknessMeters =
                sanitizeNonNegativeDouble(static_cast<double>(blendFloat(
                    &DirectColumnTriangleCache::ProcessCornerScalars::maficVolcanicEdificeThicknessMeters))) +
                sanitizeNonNegativeDouble(static_cast<double>(blendFloat(
                    &DirectColumnTriangleCache::ProcessCornerScalars::felsicVolcanicEdificeThicknessMeters)));

            const double carbonateExposure = evaluateHermiteSmoothStep(0.0, exposedCarbonateDominanceThicknessMeters,
                                                                       contextInOut.carbonateThicknessMeters);
            const float blendedBiogenicThickness =
                blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::biogenicCarbonateThicknessMeters);
            const double biogenicShare = blendedCarbonateThickness > 1.0e-6f
                                             ? std::clamp(static_cast<double>(blendedBiogenicThickness) /
                                                              static_cast<double>(blendedCarbonateThickness),
                                                          0.0, 1.0)
                                             : 0.0;
            const double felsicShare = sanitizeClampedUnitDouble(static_cast<double>(
                blendFloat(&DirectColumnTriangleCache::ProcessCornerScalars::felsicSilicateFraction)));
            const double residualSilicate = 1.0 - carbonateExposure;
            contextInOut.basaltFraction = (1.0 - felsicShare) * residualSilicate;
            contextInOut.felsicFraction = felsicShare * residualSilicate;
            contextInOut.carbonateFraction = carbonateExposure;
            contextInOut.biogenicCarbonateFraction = carbonateExposure * biogenicShare;
        }
    } else {
        contextInOut.tectonicStrikeWorldUnit =
            computeTectonicStrikeWorldUnitFromFabric(contextInOut.unitDirection, fabricSum);
        contextInOut.lithosphereFabricStrength = std::clamp(std::abs(fabricSum), 0.0, 1.0);
    }
}

inline void populateInterpolatedDirectColumnScalars(const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                    const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                    const std::array<double, 3U>& barycentricWeights,
                                                    WorldArchetypeContext& contextInOut) noexcept {
    const DirectColumnTriangleCache::CachedTriangleEntry transientEntry =
        buildDirectColumnTriangleEntry(planetary, vertexCellIndices, contextInOut.planetRadiusMeters);
    populateDirectColumnScalarsFromCachedEntry(transientEntry, barycentricWeights, contextInOut);
}

} // namespace derivean::engine::terrainArchetypes::detail
