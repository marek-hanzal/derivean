// Cohesive deterministic SCVT planet initializer: seeded waves, surface temperatures, emergent 2-layer post-Theia mantle fluctuations & CG Helmholtz equilibrium, initial crust & Slice 4.3 3-layer baseline (502 lines).
#include "planet/fn/InitializePlanetState.hpp"

#include "interior/fn/CrustalDifferentiationAndIsostasy.hpp"
#include "interior/fn/InteriorThermalEngine.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/fn/RadiativeTransfer.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "pipeline/fn/CompileSimulationGraph.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <numbers>

namespace derivean::simulation::planet {

namespace {

struct ImpactWaveMode {
    math::Vector3Double axisDirection;
    double waveNumber = 1.0;
    double phaseOffsetRadians = 0.0;
    double amplitudeWeight = 0.0;
};

std::array<ImpactWaveMode, 6> buildSeededWaveModes(std::uint64_t seedValue, std::uint64_t saltValue) noexcept {
    std::array<ImpactWaveMode, 6> modes{};
    constexpr std::array<double, 6> waveNumbers = {2.0, 3.0, 4.0, 5.0, 7.0, 9.0};
    constexpr std::array<double, 6> weights = {0.42, 0.28, 0.18, 0.14, 0.09, 0.06};

    for (std::uint64_t modeIndex = 0; modeIndex < modes.size(); ++modeIndex) {
        const std::uint64_t baseHashIndex = saltValue + modeIndex * 16ULL;
        const double rawX = math::sampleDeterministicSignedUnit(seedValue, baseHashIndex + 1ULL);
        const double rawY = math::sampleDeterministicSignedUnit(seedValue, baseHashIndex + 2ULL);
        const double rawZ = math::sampleDeterministicSignedUnit(seedValue, baseHashIndex + 3ULL);
        const double rawPhase = math::sampleDeterministicSignedUnit(seedValue, baseHashIndex + 4ULL);

        math::Vector3Double direction = math::normalizeVector(math::Vector3Double{rawX, rawY, rawZ});
        if (math::computeVectorLengthSquared(direction) < 0.5) {
            direction = math::Vector3Double{1.0, 0.0, 0.0};
        }
        modes[modeIndex] = ImpactWaveMode{
            direction,
            waveNumbers[modeIndex],
            rawPhase * std::numbers::pi,
            weights[modeIndex],
        };
    }
    return modes;
}

void removeAreaWeightedMean(
    const sphere::VoronoiSphereGrid& grid,
    std::vector<double>& field
) noexcept {
    if (grid.totalSurfaceAreaSquareMeters <= 0.0 || field.size() < grid.totalCellCount) {
        return;
    }
    double weightedSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        weightedSum += field[cellIndex] * grid.cellAreasSquareMeters[cellIndex];
    }
    const double meanValue = weightedSum / grid.totalSurfaceAreaSquareMeters;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        field[cellIndex] -= meanValue;
    }
}

void diffuseScalarFieldByPhysicalLength(
    const sphere::VoronoiSphereGrid& grid,
    std::vector<double>& field,
    double smoothingLengthMeters,
    double minimumCellAreaSquareMeters
) {
    if (smoothingLengthMeters <= 0.0 || grid.totalCellCount == 0U || minimumCellAreaSquareMeters <= 0.0 ||
        field.size() < grid.totalCellCount) {
        return;
    }
    const double totalDiffusivityTime = 0.5 * smoothingLengthMeters * smoothingLengthMeters;
    // Orthogonal SCVT Voronoi-Delaunay Laplacian sum(L_ij / d_ij) ~= 3.5 -> 0.22 * A_min keeps explicit stability < 0.78.
    const double maximumSafeStep = 0.22 * minimumCellAreaSquareMeters;
    const int stepCount = std::clamp(
        static_cast<int>(std::ceil(totalDiffusivityTime / std::max(maximumSafeStep, 1.0))),
        1,
        128
    );
    const double stepDiffusivityTime = std::min(totalDiffusivityTime / static_cast<double>(stepCount), maximumSafeStep);

    std::vector<double> fluxAccumulator(grid.totalCellCount, 0.0);
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        std::fill(fluxAccumulator.begin(), fluxAccumulator.end(), 0.0);
        for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
            const double geometricFactor = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
            const double flux = geometricFactor * (field[edge.firstCellIndex] - field[edge.secondCellIndex]);
            fluxAccumulator[edge.firstCellIndex] -= flux;
            fluxAccumulator[edge.secondCellIndex] += flux;
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            field[cellIndex] += stepDiffusivityTime * fluxAccumulator[cellIndex] *
                                grid.cellInverseAreasPerSquareMeter[cellIndex];
        }
    }
}

// Solves the exact SPD screened Helmholtz equilibrium (M + L^2 * L_scvt) x = M * rhs via Conjugate Gradient
// so initial broadUpperMantleDeltaKelvin starts in exact equilibrium with the runtime Helmholtz PDE (~24 iterations).
void solveScreenedHelmholtzEquilibrium(
    const sphere::VoronoiSphereGrid& grid,
    const std::vector<double>& rhsField,
    double screeningLengthMeters,
    std::vector<double>& outField
) {
    const std::uint32_t cellCount = grid.totalCellCount;
    outField = rhsField;
    if (screeningLengthMeters <= 0.0 || cellCount == 0U || rhsField.size() < cellCount) {
        return;
    }
    const double lengthSquared = screeningLengthMeters * screeningLengthMeters;
    auto applyOperator = [&](const std::vector<double>& x, std::vector<double>& outAx) {
        for (std::uint32_t i = 0U; i < cellCount; ++i) {
            outAx[i] = grid.cellAreasSquareMeters[i] * x[i];
        }
        for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
            const double weight = lengthSquared * (edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0));
            const double diff = weight * (x[edge.firstCellIndex] - x[edge.secondCellIndex]);
            outAx[edge.firstCellIndex] += diff;
            outAx[edge.secondCellIndex] -= diff;
        }
    };

    // Start from the exact area-weighted global mean (zero-frequency exact eigenmode).
    double weightedSum = 0.0;
    for (std::uint32_t i = 0U; i < cellCount; ++i) {
        weightedSum += rhsField[i] * grid.cellAreasSquareMeters[i];
    }
    const double globalMean =
        (grid.totalSurfaceAreaSquareMeters > 0.0) ? (weightedSum / grid.totalSurfaceAreaSquareMeters) : 0.0;
    std::fill(outField.begin(), outField.end(), globalMean);

    std::vector<double> residual(cellCount, 0.0);
    std::vector<double> direction(cellCount, 0.0);
    std::vector<double> operatorDirection(cellCount, 0.0);
    double rDotR = 0.0;
    for (std::uint32_t i = 0U; i < cellCount; ++i) {
        residual[i] = grid.cellAreasSquareMeters[i] * (rhsField[i] - globalMean);
        direction[i] = residual[i];
        rDotR += residual[i] * residual[i];
    }
    const double initialNormSquared = rDotR;
    if (initialNormSquared <= 1.0e-30) {
        return;
    }

    for (int iter = 0; iter < 48; ++iter) {
        applyOperator(direction, operatorDirection);
        double pDotAp = 0.0;
        for (std::uint32_t i = 0U; i < cellCount; ++i) {
            pDotAp += direction[i] * operatorDirection[i];
        }
        if (pDotAp <= 1.0e-30) {
            break;
        }
        const double alpha = rDotR / pDotAp;
        double nextRDotR = 0.0;
        for (std::uint32_t i = 0U; i < cellCount; ++i) {
            outField[i] += alpha * direction[i];
            residual[i] -= alpha * operatorDirection[i];
            nextRDotR += residual[i] * residual[i];
        }
        if (nextRDotR <= initialNormSquared * 1.0e-12) {
            break;
        }
        const double beta = nextRDotR / rDotR;
        for (std::uint32_t i = 0U; i < cellCount; ++i) {
            direction[i] = residual[i] + beta * direction[i];
        }
        rDotR = nextRDotR;
    }
}

} // namespace

PlanetState initializePlanetState(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration
) {
    // Validate the canonical planet step and radiative-jump Pass DAG invariants on startup.
    const auto planetStepGraph = pipeline::buildCanonicalPlanetStepGraph();
    const auto radiativeJumpGraph = pipeline::buildCanonicalRadiativeJumpGraph();
    assert(planetStepGraph.isValid && radiativeJumpGraph.isValid);
    (void)planetStepGraph;
    (void)radiativeJumpGraph;

    PlanetState state{};
    const std::uint32_t totalCellCount = grid.totalCellCount;
    state.primaryFluidMaterial = configuration.primaryFluidMaterial;

    state.fluidDepthMeters.resize(totalCellCount, configuration.referenceFluidDepthMeters);
    state.bedrockElevationMeters.resize(totalCellCount, 0.0);
    state.momentumComponentX.resize(totalCellCount, 0.0);
    state.momentumComponentY.resize(totalCellCount, 0.0);
    state.momentumComponentZ.resize(totalCellCount, 0.0);
    state.depthTemperatureProduct.resize(totalCellCount, 0.0);
    state.temperatureKelvin.resize(totalCellCount, configuration.initialMeanTemperatureKelvin);
    state.solidFraction.resize(totalCellCount, 0.0);
    state.cellMaterialIdentifiers.resize(totalCellCount, configuration.primaryFluidMaterial);
    state.depthRateMetersPerSecond.resize(totalCellCount, 0.0);
    state.temperatureRateKelvinPerSecond.resize(totalCellCount, 0.0);
    state.outgoingLongwaveFluxWattsPerSquareMeter.resize(totalCellCount, 0.0);
    state.cumulativeRadiatedDepthTemperature.resize(totalCellCount, 0.0);
    state.incomingShortwaveFluxWattsPerSquareMeter.resize(totalCellCount, 0.0);
    state.cumulativeAbsorbedSolarDepthTemperature.resize(totalCellCount, 0.0);
    state.mantleTemperatureDeltaKelvin.resize(totalCellCount, 0.0);
    state.lowerMantleTemperatureDeltaKelvin.resize(totalCellCount, 0.0);
    state.broadUpperMantleDeltaKelvin.resize(totalCellCount, 0.0);
    state.crustThicknessMeters.resize(totalCellCount, 0.0);
    state.basalGeothermalFluxWattsPerSquareMeter.resize(totalCellCount, 0.0);
    state.cumulativeRadiogenicMantleDeltaKelvin.resize(totalCellCount, 0.0);
    state.cumulativeGeothermalDepthTemperature.resize(totalCellCount, 0.0);
    state.chemicalCrustThicknessMeters.resize(totalCellCount, 0.0);
    state.chemicalCrustMassKilogramsPerSquareMeter.resize(totalCellCount, 0.0);
    state.mantleSourceMassDeltaKilogramsPerSquareMeter.resize(totalCellCount, 0.0);
    state.mantleFelsicMassDeltaKilogramsPerSquareMeter.resize(totalCellCount, 0.0);
    state.crustFelsicFraction.resize(totalCellCount, 0.0);
    state.crustAgeSeconds.resize(totalCellCount, 0.0);
    state.lithosphereThicknessMeters.resize(totalCellCount, 0.0);
    state.crustBulkDensityKilogramsPerCubicMeter.resize(
        totalCellCount,
        configuration.interiorConfiguration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter
    );
    state.asthenosphereLog10ViscosityPascalSeconds.resize(totalCellCount, 22.29);
    state.dynamicTopographyMeters.resize(totalCellCount, 0.0);
    state.isostaticElevationMeters.resize(totalCellCount, 0.0);

    state.scratchVelocityX.resize(totalCellCount, 0.0);
    state.scratchVelocityY.resize(totalCellCount, 0.0);
    state.scratchVelocityZ.resize(totalCellCount, 0.0);
    state.scratchWaveSpeedMetersPerSecond.resize(totalCellCount, 0.0);
    state.scratchHydrostaticPressure.resize(totalCellCount, 0.0);
    state.scratchDepthFluxAccumulator.resize(totalCellCount, 0.0);
    state.scratchEnthalpyFluxAccumulator.resize(totalCellCount, 0.0);
    state.scratchMomentumFluxX.resize(totalCellCount, 0.0);
    state.scratchMomentumFluxY.resize(totalCellCount, 0.0);
    state.scratchMomentumFluxZ.resize(totalCellCount, 0.0);
    state.scratchMantleFluxAccumulator.resize(totalCellCount, 0.0);
    state.scratchLowerMantleFluxAccumulator.resize(totalCellCount, 0.0);
    state.scratchBroadMantleFluxAccumulator.resize(totalCellCount, 0.0);

    const auto elevationModes = buildSeededWaveModes(configuration.randomSeed, 100ULL);
    const auto temperatureModes = buildSeededWaveModes(configuration.randomSeed, 500ULL);

    const auto& interiorConfig = configuration.interiorConfiguration;
    const bool twoLayerActive = interior::isTwoLayerMantleConvectionActive(interiorConfig);
    std::vector<double> upperMantleInitialDeltas(totalCellCount, 0.0);
    std::vector<double> lowerMantleInitialDeltas(totalCellCount, 0.0);
    std::vector<double> broadUpperMantleInitialDeltas(totalCellCount, 0.0);

    if (twoLayerActive && totalCellCount > 0U) {
        double minimumCellArea = grid.cellAreasSquareMeters[0];
        for (std::uint32_t cellIndex = 1U; cellIndex < totalCellCount; ++cellIndex) {
            minimumCellArea = std::min(minimumCellArea, grid.cellAreasSquareMeters[cellIndex]);
        }

        // Post-Theia tiny zero-mean thermal fluctuations smoothed over a physical correlation length
        // and normalized by area-weighted RMS so volcanic plumes self-nucleate organically (#106).
        std::vector<double> upperPerturbation(totalCellCount, 0.0);
        std::vector<double> lowerPerturbation(totalCellCount, 0.0);
        if (interiorConfig.initialMantlePerturbationRmsKelvin > 0.0) {
            for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
                upperPerturbation[cellIndex] =
                    math::sampleDeterministicSignedUnit(configuration.randomSeed, 200000ULL + cellIndex);
                lowerPerturbation[cellIndex] =
                    math::sampleDeterministicSignedUnit(configuration.randomSeed, 400000ULL + cellIndex);
            }
            removeAreaWeightedMean(grid, upperPerturbation);
            removeAreaWeightedMean(grid, lowerPerturbation);
            diffuseScalarFieldByPhysicalLength(
                grid, upperPerturbation, interiorConfig.initialMantlePerturbationSmoothingLengthMeters, minimumCellArea
            );
            diffuseScalarFieldByPhysicalLength(
                grid, lowerPerturbation, interiorConfig.initialMantlePerturbationSmoothingLengthMeters, minimumCellArea
            );
            removeAreaWeightedMean(grid, upperPerturbation);
            removeAreaWeightedMean(grid, lowerPerturbation);

            double upperSquaredAreaSum = 0.0;
            double lowerSquaredAreaSum = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
                const double cellArea = grid.cellAreasSquareMeters[cellIndex];
                upperSquaredAreaSum += upperPerturbation[cellIndex] * upperPerturbation[cellIndex] * cellArea;
                lowerSquaredAreaSum += lowerPerturbation[cellIndex] * lowerPerturbation[cellIndex] * cellArea;
            }
            const double upperRms = (grid.totalSurfaceAreaSquareMeters > 0.0)
                ? std::sqrt(upperSquaredAreaSum / grid.totalSurfaceAreaSquareMeters)
                : 0.0;
            const double lowerRms = (grid.totalSurfaceAreaSquareMeters > 0.0)
                ? std::sqrt(lowerSquaredAreaSum / grid.totalSurfaceAreaSquareMeters)
                : 0.0;
            const double targetRms = interiorConfig.initialMantlePerturbationRmsKelvin;
            const double upperScale = (upperRms > 1.0e-12) ? (targetRms / upperRms) : 0.0;
            const double lowerScale = (lowerRms > 1.0e-12) ? (targetRms / lowerRms) : 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
                upperPerturbation[cellIndex] *= upperScale;
                lowerPerturbation[cellIndex] *= lowerScale;
            }
        }

        // Optional disabled-by-default legacy Gaussian plume fallback.
        if (interiorConfig.enableSeededPlumeFallback && interiorConfig.initialMantlePlumeCount > 0U &&
            interiorConfig.plumeExcessTemperatureKelvin > 0.0) {
            std::vector<math::Vector3Double> plumeAxes;
            plumeAxes.reserve(interiorConfig.initialMantlePlumeCount);
            for (std::uint32_t plumeIndex = 0U; plumeIndex < interiorConfig.initialMantlePlumeCount; ++plumeIndex) {
                const std::uint64_t baseHash = 1300ULL + static_cast<std::uint64_t>(plumeIndex) * 16ULL;
                math::Vector3Double axis = math::normalizeVector(math::Vector3Double{
                    math::sampleDeterministicSignedUnit(configuration.randomSeed, baseHash + 1ULL),
                    math::sampleDeterministicSignedUnit(configuration.randomSeed, baseHash + 2ULL),
                    math::sampleDeterministicSignedUnit(configuration.randomSeed, baseHash + 3ULL),
                });
                if (math::computeVectorLengthSquared(axis) < 0.5) {
                    axis = math::Vector3Double{0.0, 1.0, 0.0};
                }
                plumeAxes.push_back(axis);
            }
            const double radiusRadians = std::max(interiorConfig.plumeAngularRadiusRadians, 0.02);
            const double inverseTwoSigmaSquared = 1.0 / (2.0 * radiusRadians * radiusRadians);
            for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
                const math::Vector3Double& direction = grid.cellDirections[cellIndex];
                double plumeExcess = 0.0;
                for (const math::Vector3Double& plumeAxis : plumeAxes) {
                    const double cosineAngle = std::clamp(math::computeDotProduct(direction, plumeAxis), -1.0, 1.0);
                    const double angularDistance = std::acos(cosineAngle);
                    plumeExcess = std::max(
                        plumeExcess,
                        interiorConfig.plumeExcessTemperatureKelvin *
                            std::exp(-angularDistance * angularDistance * inverseTwoSigmaSquared)
                    );
                }
                upperPerturbation[cellIndex] += plumeExcess;
            }
            removeAreaWeightedMean(grid, upperPerturbation);
        }

        const double upperBaseDelta =
            interior::computeUpperMantleInitialReferenceTemperatureKelvin(interiorConfig) -
            interiorConfig.initialMantlePotentialTemperatureKelvin;
        const double lowerBaseDelta =
            interior::computeLowerMantleInitialReferenceTemperatureKelvin(interiorConfig) -
            interiorConfig.initialMantlePotentialTemperatureKelvin;
        for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
            upperMantleInitialDeltas[cellIndex] = upperBaseDelta + upperPerturbation[cellIndex];
            lowerMantleInitialDeltas[cellIndex] = lowerBaseDelta + lowerPerturbation[cellIndex];
        }

        solveScreenedHelmholtzEquilibrium(
            grid, upperMantleInitialDeltas, interiorConfig.broadInhibitionLengthMeters, broadUpperMantleInitialDeltas
        );
    }

    double areaWeightedElevationSum = 0.0;
    std::vector<double> rawElevationPerturbations(totalCellCount, 0.0);

    for (std::uint32_t cellIndex = 0; cellIndex < totalCellCount; ++cellIndex) {
        const math::Vector3Double& direction = grid.cellDirections[cellIndex];
        double elevationSignal = 0.0;
        for (const ImpactWaveMode& mode : elevationModes) {
            const double projectedCoordinate = math::computeDotProduct(direction, mode.axisDirection);
            elevationSignal += mode.amplitudeWeight * std::cos(mode.waveNumber * projectedCoordinate + mode.phaseOffsetRadians);
        }
        rawElevationPerturbations[cellIndex] = elevationSignal * configuration.initialWaveAmplitudeMeters;
        areaWeightedElevationSum += rawElevationPerturbations[cellIndex] * grid.cellAreasSquareMeters[cellIndex];
    }

    const double meanElevationPerturbation = areaWeightedElevationSum / grid.totalSurfaceAreaSquareMeters;
    const material::MaterialProperties materialProperties =
        material::getMaterialProperties(configuration.primaryFluidMaterial);

    double totalVolumeCubicMeters = 0.0;
    double totalDepthTemperatureVolume = 0.0;
    double initialRadiatedPowerWatts = 0.0;
    double initialGeothermalPowerWatts = 0.0;
    const bool isMoltenSilicateRegime = material::isMoltenMaterial(configuration.primaryFluidMaterial);
    const double mantleArealHeatCapacity =
        interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interiorConfig);

    for (std::uint32_t cellIndex = 0; cellIndex < totalCellCount; ++cellIndex) {
        const math::Vector3Double& direction = grid.cellDirections[cellIndex];
        const double depthMeters = std::max(
            1.0,
            configuration.referenceFluidDepthMeters + rawElevationPerturbations[cellIndex] - meanElevationPerturbation
        );

        double temperatureSignal = 0.0;
        for (const ImpactWaveMode& mode : temperatureModes) {
            const double projectedCoordinate = math::computeDotProduct(direction, mode.axisDirection);
            temperatureSignal += mode.amplitudeWeight * std::sin(mode.waveNumber * projectedCoordinate + mode.phaseOffsetRadians);
        }
        const double temperatureKelvin = std::clamp(
            configuration.initialMeanTemperatureKelvin + temperatureSignal * configuration.initialTemperatureAnomalyKelvin,
            configuration.minimumTemperatureKelvin,
            configuration.maximumTemperatureKelvin
        );

        const double specificEnthalpyEquivalentKelvin =
            material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, configuration.primaryFluidMaterial);
        const material::PhaseEquilibriumState equilibrium =
            material::equilibratePhaseFromEnthalpy(specificEnthalpyEquivalentKelvin, configuration.primaryFluidMaterial);

        state.fluidDepthMeters[cellIndex] = depthMeters;
        state.depthTemperatureProduct[cellIndex] = depthMeters * specificEnthalpyEquivalentKelvin;
        state.temperatureKelvin[cellIndex] = equilibrium.temperatureKelvin;
        state.solidFraction[cellIndex] = equilibrium.solidFraction;
        state.cellMaterialIdentifiers[cellIndex] = equilibrium.effectiveMaterialIdentifier;

        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double cellOutgoingFlux = configuration.enableRadiativeCoolingToSpace
            ? material::computeRadiativeHeatFluxWattsPerSquareMeter(
                  materialProperties.thermalEmissivity,
                  equilibrium.temperatureKelvin,
                  configuration.spaceBackgroundTemperatureKelvin
              )
            : 0.0;
        state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = cellOutgoingFlux;
        initialRadiatedPowerWatts += cellArea * cellOutgoingFlux;

        const double cellMantleDeltaKelvin = upperMantleInitialDeltas[cellIndex];
        const double cellMantleTemperatureKelvin = std::max(
            interiorConfig.initialMantlePotentialTemperatureKelvin + cellMantleDeltaKelvin,
            interiorConfig.minimumMantleTemperatureKelvin
        );
        const double initialCrustMeters = interior::resolveInitialCrustThicknessMeters(
            interiorConfig,
            cellMantleTemperatureKelvin,
            equilibrium.temperatureKelvin,
            equilibrium.solidFraction,
            isMoltenSilicateRegime
        );
        const double initialGeothermalFlux = interior::computeInstantaneousGeothermalFluxWattsPerSquareMeter(
            interiorConfig,
            cellMantleTemperatureKelvin,
            equilibrium.temperatureKelvin,
            initialCrustMeters
        );
        state.mantleTemperatureDeltaKelvin[cellIndex] = cellMantleDeltaKelvin;
        state.lowerMantleTemperatureDeltaKelvin[cellIndex] = lowerMantleInitialDeltas[cellIndex];
        state.broadUpperMantleDeltaKelvin[cellIndex] = broadUpperMantleInitialDeltas[cellIndex];
        state.crustThicknessMeters[cellIndex] = initialCrustMeters;
        state.basalGeothermalFluxWattsPerSquareMeter[cellIndex] = initialGeothermalFlux;
        state.lithosphereThicknessMeters[cellIndex] = interior::computeMechanicalLithosphereThicknessMeters(
            interiorConfig,
            initialCrustMeters,
            0.0,
            equilibrium.temperatureKelvin,
            cellMantleTemperatureKelvin
        );
        state.crustBulkDensityKilogramsPerCubicMeter[cellIndex] =
            interior::computeCrustBulkDensityKilogramsPerCubicMeter(interiorConfig, 0.0);
        state.asthenosphereLog10ViscosityPascalSeconds[cellIndex] =
            interior::computeAsthenosphereLog10ViscosityPascalSeconds(interiorConfig, cellMantleTemperatureKelvin);
        state.isostaticElevationMeters[cellIndex] = interior::computeIsostaticElevationMeters(
            interiorConfig,
            0.0,
            0.0,
            state.lithosphereThicknessMeters[cellIndex],
            equilibrium.temperatureKelvin,
            cellMantleTemperatureKelvin
        );
        initialGeothermalPowerWatts += cellArea * initialGeothermalFlux;

        totalVolumeCubicMeters += cellArea * depthMeters;
        totalDepthTemperatureVolume += cellArea * depthMeters * specificEnthalpyEquivalentKelvin;
    }

    state.lastInstantaneousRadiatedPowerWatts = initialRadiatedPowerWatts;
    state.lastInstantaneousGeothermalPowerWatts = initialGeothermalPowerWatts;
    const double initialPlanetaryAgeSeconds = configuration.astronomyConfiguration.initialEpochAgeSeconds;
    const double initialRadiogenicSpecificPower =
        interiorConfig.enableInteriorGeothermalHeat
            ? interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfig, initialPlanetaryAgeSeconds)
            : 0.0;
    const double totalMantleMassKilograms =
        grid.totalSurfaceAreaSquareMeters *
        interiorConfig.mantleReferenceDensityKilogramsPerCubicMeter *
        interiorConfig.mantleEffectiveThermalThicknessMeters;
    state.lastInstantaneousRadiogenicPowerWatts = totalMantleMassKilograms * initialRadiogenicSpecificPower;

    state.initialTotalFluidMassKilograms =
        totalVolumeCubicMeters * materialProperties.referenceDensityKilogramsPerCubicMeter;
    state.initialTotalThermalEnergyJoules =
        totalDepthTemperatureVolume *
        materialProperties.referenceDensityKilogramsPerCubicMeter *
        materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    state.initialTotalMantleEnergyJoules =
        grid.totalSurfaceAreaSquareMeters *
        mantleArealHeatCapacity *
        interiorConfig.initialMantlePotentialTemperatureKelvin;

    return state;
}

} // namespace derivean::simulation::planet
