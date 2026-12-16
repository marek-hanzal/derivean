#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/UpdateSurvivingMacroCraters.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalImpacts {
namespace {

constexpr std::uint64_t fallbackNonZeroBombardmentSeed = 0x517CC1B727220A95ULL;

[[nodiscard]] core::Vector3Double sampleUniformSphereDirection(std::uint64_t hashA, std::uint64_t hashB) noexcept {
    const double cosinePolar = 1.0 - 2.0 * hashToUnitOpenClosedDouble(hashA);
    const double sinePolar = std::sqrt(std::max(0.0, 1.0 - cosinePolar * cosinePolar));
    const double azimuthRadians = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashB);
    return {sinePolar * std::cos(azimuthRadians), cosinePolar, sinePolar * std::sin(azimuthRadians)};
}

// Seeded stochastic Poisson count draw (Knuth exact for mean < 32, Box-Muller normal for larger means).
[[nodiscard]] std::uint32_t sampleDeterministicPoissonCount(double expectedMean, std::uint64_t& streamState) noexcept {
    if (!(expectedMean > 0.0)) {
        return 0U;
    }
    if (expectedMean < 32.0) {
        const double threshold = std::exp(-expectedMean);
        double product = 1.0;
        std::uint32_t count = 0U;
        while (count < 256U) {
            streamState = advanceDeterministicImpactHash(streamState);
            product *= hashToUnitOpenClosedDouble(streamState);
            if (product <= threshold) {
                break;
            }
            ++count;
        }
        return count;
    }
    streamState = advanceDeterministicImpactHash(streamState);
    const double uniformFirst = std::max(hashToUnitOpenClosedDouble(streamState), 1.0e-12);
    streamState = advanceDeterministicImpactHash(streamState);
    const double uniformSecond = hashToUnitOpenClosedDouble(streamState);
    const double standardNormal =
        std::sqrt(-2.0 * std::log(uniformFirst)) * std::cos(2.0 * std::numbers::pi * uniformSecond);
    const double sampled = std::round(expectedMean + std::sqrt(expectedMean) * standardNormal);
    return static_cast<std::uint32_t>(std::clamp(sampled, 0.0, 4096.0));
}

void ensureCatalogArraysSized(ImpactCraterCatalog& catalog, std::uint32_t cellCount) {
    if (catalog.cellImpactFluencePerSquareKilometer.size() != cellCount) {
        catalog.cellImpactFluencePerSquareKilometer.assign(cellCount, 0.0F);
    }
    if (catalog.cellImpactBurialDepthMeters.size() != cellCount) {
        catalog.cellImpactBurialDepthMeters.assign(cellCount, 0.0F);
    }
    if (catalog.cellImpactBurialFluenceCeiling.size() != cellCount) {
        catalog.cellImpactBurialFluenceCeiling.assign(cellCount, 0.0F);
    }
    if (catalog.cellImpactDegradation.size() != cellCount) {
        catalog.cellImpactDegradation.assign(cellCount, 0.0F);
    }
}

} // namespace

CrustalImpactEvolutionSummary evolveCrustalImpacts(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                   const CrustalImpactEvolutionInputs& inputs,
                                                   ImpactCraterCatalog& catalogInOut) {
    CrustalImpactEvolutionSummary summary{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || !(inputs.stepDurationSeconds > 0.0) || !(inputs.planetRadiusMeters > 0.0)) {
        return summary;
    }
    ensureCatalogArraysSized(catalogInOut, cellCount);
    if (catalogInOut.bombardmentSeed == 0U) {
        catalogInOut.bombardmentSeed = fallbackNonZeroBombardmentSeed;
    }

    const double beginSeconds = std::max(catalogInOut.elapsedBombardmentSeconds, 0.0);
    const double endSeconds = beginSeconds + inputs.stepDurationSeconds;
    const double stepFluence = integrateBombardmentFluencePerSquareKilometer(beginSeconds, endSeconds);

    double weightedGravitySum = 0.0;
    double solidAngleSum = 0.0;
    double solidCrustAngleSum = 0.0;
    double weightedFluenceSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        solidAngleSum += solidAngle;
        const double gravity = cellIndex < inputs.surfaceGravityMetersPerSecondSquared.size()
                                   ? std::clamp(inputs.surfaceGravityMetersPerSecondSquared[cellIndex], 0.1, 100.0)
                                   : earthReferenceSurfaceGravityMetersPerSecondSquared;
        weightedGravitySum += solidAngle * gravity;

        const double skinKelvin = cellIndex < inputs.surfaceSkinTemperatureKelvin.size()
                                      ? static_cast<double>(inputs.surfaceSkinTemperatureKelvin[cellIndex])
                                      : 300.0;
        const double solidusKelvin = cellIndex < inputs.structuralCrustSolidusTemperatureKelvin.size()
                                         ? std::max(inputs.structuralCrustSolidusTemperatureKelvin[cellIndex], 500.0)
                                         : 1320.0;

        if (!(skinKelvin < solidusKelvin)) {
            catalogInOut.cellImpactFluencePerSquareKilometer[cellIndex] = 0.0F;
            catalogInOut.cellImpactBurialDepthMeters[cellIndex] = 0.0F;
            catalogInOut.cellImpactBurialFluenceCeiling[cellIndex] = 0.0F;
            catalogInOut.cellImpactDegradation[cellIndex] = 0.0F;
            continue;
        }
        solidCrustAngleSum += solidAngle;

        const double depositedFluidMeters =
            cellIndex < inputs.stepDepositedSurfaceFluidThicknessMeters.size()
                ? std::max(static_cast<double>(inputs.stepDepositedSurfaceFluidThicknessMeters[cellIndex]), 0.0)
                : 0.0;
        const double priorFluence = static_cast<double>(catalogInOut.cellImpactFluencePerSquareKilometer[cellIndex]);
        double retainedFluence = priorFluence;
        if (depositedFluidMeters > 0.0) {
            // Volcanic flood resurfacing exponentially buries pre-eruption craters (Marchi et al. 2014): thin flows
            // partially embay older bowls, while deep flood sheets (>150 m) reset the exposed surface so fresh
            // post-solidification impacts accumulate cleanly on top of the new basalt plain.
            const double survivalFraction = std::exp(-std::min(depositedFluidMeters / 150.0, 40.0));
            retainedFluence = priorFluence * survivalFraction;
            if (depositedFluidMeters >= 150.0) {
                catalogInOut.cellImpactBurialDepthMeters[cellIndex] = 0.0F;
                catalogInOut.cellImpactBurialFluenceCeiling[cellIndex] = 0.0F;
                catalogInOut.cellImpactDegradation[cellIndex] = 0.0F;
            } else {
                catalogInOut.cellImpactBurialDepthMeters[cellIndex] += static_cast<float>(depositedFluidMeters);
                catalogInOut.cellImpactBurialFluenceCeiling[cellIndex] = static_cast<float>(retainedFluence);
            }
        }

        const double strainRate =
            cellIndex < inputs.strainRateInvariantPerSecond.size()
                ? std::max(static_cast<double>(inputs.strainRateInvariantPerSecond[cellIndex]), 0.0)
                : 0.0;
        const double damage = cellIndex < inputs.plasticDamage.size()
                                  ? std::clamp(static_cast<double>(inputs.plasticDamage[cellIndex]), 0.0, 1.0)
                                  : 0.0;
        const double finiteStrainIncrement =
            (strainRate * inputs.stepDurationSeconds) * (1.0 + 1.5 * damage) / craterTectonicDegradationStrainScale;
        const double updatedDegradation =
            std::clamp(static_cast<double>(catalogInOut.cellImpactDegradation[cellIndex]) + finiteStrainIncrement, 0.0,
                       maximumCraterDegradationFraction);
        catalogInOut.cellImpactDegradation[cellIndex] = static_cast<float>(updatedDegradation);

        const double updatedFluence = retainedFluence + stepFluence;
        catalogInOut.cellImpactFluencePerSquareKilometer[cellIndex] = static_cast<float>(updatedFluence);
        weightedFluenceSum += solidAngle * updatedFluence;
    }

    if (solidAngleSum > 0.0) {
        catalogInOut.referenceGravityMetersPerSecondSquared = weightedGravitySum / solidAngleSum;
        summary.stepSolidCrustAreaFraction = solidCrustAngleSum / solidAngleSum;
        summary.meanImpactFluencePerSquareKilometer = weightedFluenceSum / solidAngleSum;
    }

    std::vector<ImpactCraterRecord> retainedMacroCraters =
        updateSurvivingMacroCraters(surfaceGrid, inputs, catalogInOut.macroCraters);

    // Emit stochastic Poisson macro impacts (D = 4..300 km) strictly where solid crust exists (T_skin < T_solidus).
    std::uint64_t stepStream = advanceDeterministicImpactHash(
        catalogInOut.bombardmentSeed ^ ((catalogInOut.completedStepCount + 1U) * 0x9E3779B97F4A7C15ULL));
    const double expectedMacroCount =
        integrateExpectedMacroImpactCount(beginSeconds, endSeconds, inputs.planetRadiusMeters);
    const std::uint32_t candidateMacroCount = sampleDeterministicPoissonCount(expectedMacroCount, stepStream);

    std::uint32_t locationHint = std::numeric_limits<std::uint32_t>::max();
    for (std::uint32_t impactIndex = 0U; impactIndex < candidateMacroCount; ++impactIndex) {
        stepStream = advanceDeterministicImpactHash(stepStream);
        const std::uint64_t hashA = stepStream;
        stepStream = advanceDeterministicImpactHash(stepStream);
        const std::uint64_t hashB = stepStream;
        stepStream = advanceDeterministicImpactHash(stepStream);
        const std::uint64_t hashDiameter = stepStream;

        const core::Vector3Double direction = sampleUniformSphereDirection(hashA, hashB);
        const double diameterMeters = samplePowerLawCraterDiameterMeters(
            hashToUnitOpenClosedDouble(hashDiameter), minimumMacroCraterDiameterMeters,
            maximumMacroCraterDiameterMeters, differentialSizeFrequencyExponent);

        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(surfaceGrid, direction, locationHint);
        const std::uint32_t hostCell = location.nearestCellIndex;
        if (hostCell >= cellCount) {
            continue;
        }
        const double skinKelvin = hostCell < inputs.surfaceSkinTemperatureKelvin.size()
                                      ? static_cast<double>(inputs.surfaceSkinTemperatureKelvin[hostCell])
                                      : 300.0;
        const double solidusKelvin = hostCell < inputs.structuralCrustSolidusTemperatureKelvin.size()
                                         ? std::max(inputs.structuralCrustSolidusTemperatureKelvin[hostCell], 500.0)
                                         : 1320.0;
        if (!(skinKelvin < solidusKelvin)) {
            continue;
        }

        const double localGravity = hostCell < inputs.surfaceGravityMetersPerSecondSquared.size()
                                        ? std::clamp(inputs.surfaceGravityMetersPerSecondSquared[hostCell], 0.1, 100.0)
                                        : catalogInOut.referenceGravityMetersPerSecondSquared;
        const auto dimensions = computeVolumeConservingCraterDimensions(diameterMeters, localGravity);
        retainedMacroCraters.push_back(ImpactCraterRecord{
            .centerDirectionX = static_cast<float>(direction.coordinateX),
            .centerDirectionY = static_cast<float>(direction.coordinateY),
            .centerDirectionZ = static_cast<float>(direction.coordinateZ),
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .burialFillMeters = 0.0F,
            .degradationFraction = 0.0F,
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
            .hostCellIndex = hostCell,
        });
        ++summary.newlyFormedMacroCraterCount;
    }

    pruneMacroCratersToRetentionBound(retainedMacroCraters);
    catalogInOut.macroCraters = std::move(retainedMacroCraters);
    catalogInOut.elapsedBombardmentSeconds = endSeconds;
    ++catalogInOut.completedStepCount;
    summary.survivingMacroCraterCount = static_cast<std::uint32_t>(catalogInOut.macroCraters.size());
    return summary;
}

} // namespace derivean::simulation::crustalImpacts
