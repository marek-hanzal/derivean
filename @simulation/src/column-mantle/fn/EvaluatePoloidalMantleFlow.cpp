#include "column-mantle/fn/EvaluatePoloidalMantleFlow.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "thermodynamics/fn/HighwayMathBatch.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnMantle::detail {

double computeMantleTemperatureMeanAndAnomaly(const planetColumns::PlanetColumns& columns, std::size_t chunkSize,
                                              std::size_t chunkCount, std::vector<double>& chunkWeightedTemperature,
                                              std::vector<double>& chunkSolidAngle,
                                              std::vector<double>& temperatureAnomalyKelvin,
                                              core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    chunkWeightedTemperature.resize(chunkCount);
    chunkSolidAngle.resize(chunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localTemperature{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                world::accumulate(localTemperature, solidAngle * columns.mantleTemperatureKelvin[cellIndex]);
                world::accumulate(localSolidAngle, solidAngle);
            }
            chunkWeightedTemperature[chunkIndex] = world::combined(localTemperature);
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
        });
    const double totalSolidAngle = std::max(planetColumns::sumDeterministicChunkTotals(chunkSolidAngle), 1.0e-12);
    const double meanMantleTemperature =
        planetColumns::sumDeterministicChunkTotals(chunkWeightedTemperature) / totalSolidAngle;

    temperatureAnomalyKelvin.resize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                temperatureAnomalyKelvin[cellIndex] =
                    columns.mantleTemperatureKelvin[cellIndex] - meanMantleTemperature;
            }
        });
    return meanMantleTemperature;
}

// Boundary-layer Ra^(2/3) convective channel velocity factor (Turcotte & Schubert 2014 Ch. 6 Eq. 6.369) paired with
// exact no-slip-lid / free-slip-base 1/96 overturning channel geometry: equals linear Stokes scaling at the 1600 K
// reference viscosity (3.5e20 Pa*s) while scaling as eta^(-2/3) across hot Archean mantle softening.
double computeStokesVelocityFactor(const planetColumns::PlanetColumns& columns, double meanMantleTemperatureKelvin,
                                   double convectionDepthMeters) noexcept {
    const double effectiveChannelViscosityPascalSeconds =
        computeEffectiveChannelViscosityPascalSeconds(meanMantleTemperatureKelvin);
    const double surfaceGravityMetersPerSecondSquared =
        std::max(0.0, columns.parameters.surfaceGravityMetersPerSecondSquared);
    return (planetColumns::referenceMantleDensityKilogramsPerCubicMeter * surfaceGravityMetersPerSecondSquared *
            planetColumns::mantleThermalExpansionCoefficientPerKelvin * convectionDepthMeters * convectionDepthMeters *
            convectionDepthMeters) /
           (stokesChannelFlowGeometricFactor * effectiveChannelViscosityPascalSeconds);
}

void evaluatePoloidalMantleVelocityAndTraction(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::span<const double> smoothedPotentialKelvin, double convectionDepthMeters,
    std::vector<core::Vector3Double>* mantleVelocityVectorsOutput, std::vector<double>& chunkMaximumVelocity,
    std::vector<double>& chunkMaximumTraction, ColumnMantleStepSummary* summaryOutput, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    const bool computeTractionAndSummary = (summaryOutput != nullptr);
    if (computeTractionAndSummary) {
        chunkMaximumVelocity.assign(chunkCount, 0.0);
        chunkMaximumTraction.assign(chunkCount, 0.0);
    }

    const double surfaceGravityMetersPerSecondSquared =
        std::max(0.0, columns.parameters.surfaceGravityMetersPerSecondSquared);
    const double stokesBuoyancyNumerator =
        (planetColumns::referenceMantleDensityKilogramsPerCubicMeter * surfaceGravityMetersPerSecondSquared *
         planetColumns::mantleThermalExpansionCoefficientPerKelvin * convectionDepthMeters * convectionDepthMeters *
         convectionDepthMeters) /
        stokesChannelFlowGeometricFactor;

    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data();
    const core::Vector3Double* halfLengthTangents = compactGeometry.cellGradientHalfLengthTangents.data();
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();
    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == cellCount;

    // Precompute exact Karato-Wu (1993) + Turcotte-Schubert (2014) Ra^(2/3) effective channel viscosity constants:
    //   eta_eff(T) = eta_ref * exp((2/3) * clamp((E_a + P_ref * V_a) / R * (1 / max(T, 600) - 1 / T_ref), lnMin,
    //   lnMax))
    constexpr double referenceUpperMantleViscosity =
        upperMantleToBulkReferenceViscosityRatio *
        thermodynamics::forsteriteEquationOfState.solidReferenceViscosityPascalSeconds;
    constexpr double referenceEnthalpyOverGasConstant =
        (thermodynamics::forsteriteEquationOfState.solidActivationEnergyJoulesPerMole +
         thermodynamics::forsteriteEquationOfState.solidReferencePressurePascals *
             thermodynamics::forsteriteEquationOfState.activationVolumeCubicMetersPerMole) /
        material::universalGasConstantJoulesPerMoleKelvin;
    constexpr double inverseReferenceTemperature =
        1.0 / thermodynamics::forsteriteEquationOfState.solidReferenceTemperatureKelvin;
    const double minimumLogRatio =
        std::log(minimumConvectingMantleViscosityPascalSeconds / referenceUpperMantleViscosity);
    const double maximumLogRatio =
        std::log(maximumConvectingMantleViscosityPascalSeconds / referenceUpperMantleViscosity);
    constexpr double twoThirds = 2.0 / 3.0;
    const double* mantleTemperatures = columns.mantleTemperatureKelvin.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumVelocity = 0.0;
            double localMaximumTraction = 0.0;
            constexpr std::size_t viscosityTileSize = 64U;
            alignas(64) std::array<double, viscosityTileSize> scaledExponents{};
            alignas(64) std::array<double, viscosityTileSize> viscosityFactors{};

            for (std::size_t tileBegin = beginIndex; tileBegin < endIndex; tileBegin += viscosityTileSize) {
                const std::size_t tileCount = std::min(viscosityTileSize, endIndex - tileBegin);
                for (std::size_t offset = 0U; offset < tileCount; ++offset) {
                    const double clampedTemperature = std::max(mantleTemperatures[tileBegin + offset], 600.0);
                    const double rawExponent =
                        referenceEnthalpyOverGasConstant * ((1.0 / clampedTemperature) - inverseReferenceTemperature);
                    scaledExponents[offset] = twoThirds * std::clamp(rawExponent, minimumLogRatio, maximumLogRatio);
                }
                thermodynamics::evaluateExponentialBatchHighway(scaledExponents.data(), viscosityFactors.data(),
                                                                tileCount);

                for (std::size_t offset = 0U; offset < tileCount; ++offset) {
                    const std::size_t cellIndex = tileBegin + offset;
                    const double inverseArea = hasInverseAreas
                                                   ? inverseAreas[cellIndex]
                                                   : (1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0));
                    const double potentialSelf = smoothedPotentialKelvin[cellIndex];
                    const std::size_t baseSlot = cellIndex * 6U;
                    core::Vector3Double gradient{};
                    for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                        const double deltaPotential =
                            smoothedPotentialKelvin[incidentNeighbors[baseSlot + slot]] - potentialSelf;
                        const auto& halfTangent = halfLengthTangents[baseSlot + slot];
                        gradient.coordinateX += halfTangent.coordinateX * deltaPotential;
                        gradient.coordinateY += halfTangent.coordinateY * deltaPotential;
                        gradient.coordinateZ += halfTangent.coordinateZ * deltaPotential;
                    }
                    gradient = core::scaleVector(gradient, inverseArea);
                    const auto& normal = grid.cellDirections[cellIndex];
                    gradient = core::subtractVectors(
                        gradient, core::scaleVector(normal, core::computeDotProduct(gradient, normal)));

                    const double localEffectiveChannelViscosity =
                        referenceUpperMantleViscosity * viscosityFactors[offset];
                    const double localStokesVelocityFactor = stokesBuoyancyNumerator / localEffectiveChannelViscosity;
                    const core::Vector3Double velocity = core::scaleVector(gradient, -localStokesVelocityFactor);
                    if (mantleVelocityVectorsOutput != nullptr) {
                        (*mantleVelocityVectorsOutput)[cellIndex] = velocity;
                    }
                    if (!computeTractionAndSummary) {
                        continue;
                    }

                    const double velocityEast = core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
                    const double velocityNorth = core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
                    columns.mantleVelocityEastMetersPerSecond[cellIndex] = velocityEast;
                    columns.mantleVelocityNorthMetersPerSecond[cellIndex] = velocityNorth;
                    localMaximumVelocity = std::max(
                        localMaximumVelocity, std::sqrt(velocityEast * velocityEast + velocityNorth * velocityNorth));

                    const double localAsthenosphereViscosity =
                        asthenosphereViscosityRatio * localEffectiveChannelViscosity;
                    const double tractionFactor = localAsthenosphereViscosity / asthenosphereChannelThicknessMeters;
                    const double tractionEast =
                        tractionFactor * (velocityEast - columns.plateVelocityEastMetersPerSecond[cellIndex]);
                    const double tractionNorth =
                        tractionFactor * (velocityNorth - columns.plateVelocityNorthMetersPerSecond[cellIndex]);
                    localMaximumTraction = std::max(
                        localMaximumTraction, std::sqrt(tractionEast * tractionEast + tractionNorth * tractionNorth));
                }
            }
            if (computeTractionAndSummary) {
                chunkMaximumVelocity[chunkIndex] = localMaximumVelocity;
                chunkMaximumTraction[chunkIndex] = localMaximumTraction;
            }
        });

    if (computeTractionAndSummary) {
        summaryOutput->maximumMantleVelocityMetersPerSecond = 0.0;
        summaryOutput->maximumBasalTractionPascals = 0.0;
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            summaryOutput->maximumMantleVelocityMetersPerSecond =
                std::max(summaryOutput->maximumMantleVelocityMetersPerSecond, chunkMaximumVelocity[chunkIndex]);
            summaryOutput->maximumBasalTractionPascals =
                std::max(summaryOutput->maximumBasalTractionPascals, chunkMaximumTraction[chunkIndex]);
        }
    }
}

} // namespace derivean::simulation::columnMantle::detail
