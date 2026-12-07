// Cohesive material-agnostic conservative SCVT continuum solver with phase-aware hydrostatic reconstruction, 2-layer interior heat & Slice 4.3 isostasy coupling (640 lines).
#include "planet/fn/AdvancePlanetContinuum.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/fn/CrustalDifferentiationAndIsostasy.hpp"
#include "interior/fn/InteriorThermalEngine.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/fn/RadiativeTransfer.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

namespace {

constexpr double kMinimumSafeDepthMeters = 1.0e-3;

double prepareCellDerivedFieldsAndMaximumSpeed(
    const PlanetConfiguration& configuration,
    PlanetState& state
) noexcept {
    const double gravity = configuration.surfaceGravityMetersPerSecondSquared;
    const double halfGravity = 0.5 * gravity;
    const std::size_t cellCount = state.fluidDepthMeters.size();

    double maximumWaveSpeed = 1.0e-3;
    for (std::size_t cellIndex = 0; cellIndex < cellCount; ++cellIndex) {
        const double depth = std::max(state.fluidDepthMeters[cellIndex], kMinimumSafeDepthMeters);
        const double solidFraction =
            (cellIndex < state.solidFraction.size()) ? state.solidFraction[cellIndex] : 0.0;
        const double mobileFraction = material::computeMobileLiquidFraction(solidFraction);
        const double mobileDepth = depth * mobileFraction;
        const double inverseDepth = 1.0 / depth;
        const double velocityX = state.momentumComponentX[cellIndex] * inverseDepth;
        const double velocityY = state.momentumComponentY[cellIndex] * inverseDepth;
        const double velocityZ = state.momentumComponentZ[cellIndex] * inverseDepth;

        state.scratchVelocityX[cellIndex] = velocityX;
        state.scratchVelocityY[cellIndex] = velocityY;
        state.scratchVelocityZ[cellIndex] = velocityZ;
        state.scratchHydrostaticPressure[cellIndex] = halfGravity * mobileDepth * mobileDepth;

        const double speed = std::sqrt(velocityX * velocityX + velocityY * velocityY + velocityZ * velocityZ);
        const double gravityWaveSpeed = std::sqrt(gravity * mobileDepth);
        const double cellWaveSpeed = speed + gravityWaveSpeed;
        state.scratchWaveSpeedMetersPerSecond[cellIndex] = cellWaveSpeed;
        maximumWaveSpeed = std::max(maximumWaveSpeed, cellWaveSpeed);
    }
    return maximumWaveSpeed;
}

void executeSingleContinuumSubstep(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double substepDeltaSeconds
) noexcept {
    const std::uint32_t cellCount = grid.totalCellCount;
    const double gravity = configuration.surfaceGravityMetersPerSecondSquared;
    const double halfGravity = 0.5 * gravity;

    std::fill(state.scratchDepthFluxAccumulator.begin(), state.scratchDepthFluxAccumulator.end(), 0.0);
    std::fill(state.scratchEnthalpyFluxAccumulator.begin(), state.scratchEnthalpyFluxAccumulator.end(), 0.0);
    std::fill(state.scratchMomentumFluxX.begin(), state.scratchMomentumFluxX.end(), 0.0);
    std::fill(state.scratchMomentumFluxY.begin(), state.scratchMomentumFluxY.end(), 0.0);
    std::fill(state.scratchMomentumFluxZ.begin(), state.scratchMomentumFluxZ.end(), 0.0);
    if (state.scratchMantleFluxAccumulator.size() < cellCount) {
        state.scratchMantleFluxAccumulator.resize(cellCount, 0.0);
    }
    if (state.scratchLowerMantleFluxAccumulator.size() < cellCount) {
        state.scratchLowerMantleFluxAccumulator.resize(cellCount, 0.0);
    }
    if (state.scratchBroadMantleFluxAccumulator.size() < cellCount) {
        state.scratchBroadMantleFluxAccumulator.resize(cellCount, 0.0);
    }
    std::fill(state.scratchMantleFluxAccumulator.begin(), state.scratchMantleFluxAccumulator.end(), 0.0);
    std::fill(state.scratchLowerMantleFluxAccumulator.begin(), state.scratchLowerMantleFluxAccumulator.end(), 0.0);
    std::fill(state.scratchBroadMantleFluxAccumulator.begin(), state.scratchBroadMantleFluxAccumulator.end(), 0.0);
    const auto& interiorEdgeConfig = configuration.interiorConfiguration;
    const bool twoLayerMantleActive =
        interior::isTwoLayerMantleConvectionActive(interiorEdgeConfig) &&
        state.mantleTemperatureDeltaKelvin.size() >= cellCount &&
        state.lowerMantleTemperatureDeltaKelvin.size() >= cellCount &&
        state.broadUpperMantleDeltaKelvin.size() >= cellCount;
    const bool applyLateralMantleDiffusion =
        twoLayerMantleActive &&
        (interiorEdgeConfig.upperMantleLateralDiffusivitySquareMetersPerSecond > 0.0 ||
         interiorEdgeConfig.lowerMantleLateralDiffusivitySquareMetersPerSecond > 0.0 ||
         interiorEdgeConfig.broadInhibitionDiffusivitySquareMetersPerSecond > 0.0);
    const double* upperMantleDeltas = applyLateralMantleDiffusion ? state.mantleTemperatureDeltaKelvin.data() : nullptr;
    const double* lowerMantleDeltas =
        applyLateralMantleDiffusion ? state.lowerMantleTemperatureDeltaKelvin.data() : nullptr;
    const double* broadMantleDeltas = applyLateralMantleDiffusion ? state.broadUpperMantleDeltaKelvin.data() : nullptr;
    double* mantleFluxAccumulator = state.scratchMantleFluxAccumulator.data();
    double* lowerMantleFluxAccumulator = state.scratchLowerMantleFluxAccumulator.data();
    double* broadMantleFluxAccumulator = state.scratchBroadMantleFluxAccumulator.data();

    const double* depths = state.fluidDepthMeters.data();
    const double* bedrockElevations = state.bedrockElevationMeters.data();
    const double* depthEnthalpyProducts = state.depthTemperatureProduct.data();
    const double* solidFractions = state.solidFraction.data();
    const double* velocitiesX = state.scratchVelocityX.data();
    const double* velocitiesY = state.scratchVelocityY.data();
    const double* velocitiesZ = state.scratchVelocityZ.data();

    double* depthFluxAccumulator = state.scratchDepthFluxAccumulator.data();
    double* enthalpyFluxAccumulator = state.scratchEnthalpyFluxAccumulator.data();
    double* momentumFluxX = state.scratchMomentumFluxX.data();
    double* momentumFluxY = state.scratchMomentumFluxY.data();
    double* momentumFluxZ = state.scratchMomentumFluxZ.data();

    for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;

        // Slice 4.2b: Conservative passive lateral diffusion across upper, lower, and broad-inhibition mantle layers.
        if (applyLateralMantleDiffusion) {
            const double minIncidentArea = std::min(
                grid.cellAreasSquareMeters[firstIndex],
                grid.cellAreasSquareMeters[secondIndex]
            );
            const double upperFlux = interior::computePassiveMantleEdgeDiffusiveFlux(
                interiorEdgeConfig.upperMantleLateralDiffusivitySquareMetersPerSecond,
                upperMantleDeltas[firstIndex],
                upperMantleDeltas[secondIndex],
                edge.edgeLengthMeters,
                edge.centerDistanceMeters,
                minIncidentArea,
                substepDeltaSeconds
            );
            const double lowerFlux = interior::computePassiveMantleEdgeDiffusiveFlux(
                interiorEdgeConfig.lowerMantleLateralDiffusivitySquareMetersPerSecond,
                lowerMantleDeltas[firstIndex],
                lowerMantleDeltas[secondIndex],
                edge.edgeLengthMeters,
                edge.centerDistanceMeters,
                minIncidentArea,
                substepDeltaSeconds
            );
            const double broadFlux = interior::computePassiveMantleEdgeDiffusiveFlux(
                interiorEdgeConfig.broadInhibitionDiffusivitySquareMetersPerSecond,
                broadMantleDeltas[firstIndex],
                broadMantleDeltas[secondIndex],
                edge.edgeLengthMeters,
                edge.centerDistanceMeters,
                minIncidentArea,
                substepDeltaSeconds
            );
            mantleFluxAccumulator[firstIndex] -= upperFlux;
            mantleFluxAccumulator[secondIndex] += upperFlux;
            lowerMantleFluxAccumulator[firstIndex] -= lowerFlux;
            lowerMantleFluxAccumulator[secondIndex] += lowerFlux;
            broadMantleFluxAccumulator[firstIndex] -= broadFlux;
            broadMantleFluxAccumulator[secondIndex] += broadFlux;
        }

        const double firstDepth = std::max(depths[firstIndex], kMinimumSafeDepthMeters);
        const double secondDepth = std::max(depths[secondIndex], kMinimumSafeDepthMeters);
        const double firstMobileDepth = firstDepth * material::computeMobileLiquidFraction(solidFractions[firstIndex]);
        const double secondMobileDepth = secondDepth * material::computeMobileLiquidFraction(solidFractions[secondIndex]);
        if (firstMobileDepth <= 0.0 && secondMobileDepth <= 0.0) {
            continue;
        }

        // Solidified crust thickness (h - h_mobile) joins bedrock so b_eff + h_mobile == b + h exactly
        // while locking immobilized solid regions against Audusse et al. (2004) free-surface flux leakage.
        const double firstEffectiveBedrock = bedrockElevations[firstIndex] + (firstDepth - firstMobileDepth);
        const double secondEffectiveBedrock = bedrockElevations[secondIndex] + (secondDepth - secondMobileDepth);

        const double interfaceBedrock = std::max(firstEffectiveBedrock, secondEffectiveBedrock);
        const double firstReconstructedDepth = std::max(0.0, firstMobileDepth + firstEffectiveBedrock - interfaceBedrock);
        const double secondReconstructedDepth = std::max(0.0, secondMobileDepth + secondEffectiveBedrock - interfaceBedrock);

        const double firstVelocityX = velocitiesX[firstIndex];
        const double firstVelocityY = velocitiesY[firstIndex];
        const double firstVelocityZ = velocitiesZ[firstIndex];
        const double secondVelocityX = velocitiesX[secondIndex];
        const double secondVelocityY = velocitiesY[secondIndex];
        const double secondVelocityZ = velocitiesZ[secondIndex];

        const double firstTangentX = edge.outwardTangentFromFirst.coordinateX;
        const double firstTangentY = edge.outwardTangentFromFirst.coordinateY;
        const double firstTangentZ = edge.outwardTangentFromFirst.coordinateZ;

        const double secondTangentX = edge.outwardTangentFromSecond.coordinateX;
        const double secondTangentY = edge.outwardTangentFromSecond.coordinateY;
        const double secondTangentZ = edge.outwardTangentFromSecond.coordinateZ;

        const double firstNormalVelocity =
            firstVelocityX * firstTangentX + firstVelocityY * firstTangentY + firstVelocityZ * firstTangentZ;
        const double secondNormalVelocity =
            -(secondVelocityX * secondTangentX + secondVelocityY * secondTangentY + secondVelocityZ * secondTangentZ);

        const double firstWaveSpeed = std::abs(firstNormalVelocity) + std::sqrt(gravity * firstReconstructedDepth);
        const double secondWaveSpeed = std::abs(secondNormalVelocity) + std::sqrt(gravity * secondReconstructedDepth);
        const double rusanovWaveSpeed = std::max(firstWaveSpeed, secondWaveSpeed);

        const double firstNormalFlux = firstReconstructedDepth * firstNormalVelocity;
        const double secondNormalFlux = secondReconstructedDepth * secondNormalVelocity;
        const double volumeFlux =
            edge.edgeLengthMeters *
            (0.5 * (firstNormalFlux + secondNormalFlux) -
             0.5 * rusanovWaveSpeed * (secondReconstructedDepth - firstReconstructedDepth));

        depthFluxAccumulator[firstIndex] -= volumeFlux;
        depthFluxAccumulator[secondIndex] += volumeFlux;

        const bool flowFirstToSecond = (volumeFlux >= 0.0);
        const double upwindSpecificEnthalpy = flowFirstToSecond
            ? (depthEnthalpyProducts[firstIndex] / firstDepth)
            : (depthEnthalpyProducts[secondIndex] / secondDepth);
        const double enthalpyFlux = volumeFlux * upwindSpecificEnthalpy;
        enthalpyFluxAccumulator[firstIndex] -= enthalpyFlux;
        enthalpyFluxAccumulator[secondIndex] += enthalpyFlux;

        const double firstReconstructedPressure = halfGravity * firstReconstructedDepth * firstReconstructedDepth;
        const double secondReconstructedPressure = halfGravity * secondReconstructedDepth * secondReconstructedDepth;
        const double normalMomentumFlux =
            0.5 * (firstNormalFlux * firstNormalVelocity + firstReconstructedPressure +
                   secondNormalFlux * secondNormalVelocity + secondReconstructedPressure) -
            0.5 * rusanovWaveSpeed * (secondNormalFlux - firstNormalFlux);

        const double netNormalFirst = (normalMomentumFlux - firstReconstructedPressure) * edge.edgeLengthMeters;
        const double netNormalSecond = (normalMomentumFlux - secondReconstructedPressure) * edge.edgeLengthMeters;

        const double upwindTangentialX = flowFirstToSecond
            ? (firstVelocityX - firstTangentX * firstNormalVelocity)
            : (secondVelocityX + secondTangentX * secondNormalVelocity);
        const double upwindTangentialY = flowFirstToSecond
            ? (firstVelocityY - firstTangentY * firstNormalVelocity)
            : (secondVelocityY + secondTangentY * secondNormalVelocity);
        const double upwindTangentialZ = flowFirstToSecond
            ? (firstVelocityZ - firstTangentZ * firstNormalVelocity)
            : (secondVelocityZ + secondTangentZ * secondNormalVelocity);

        const double tangentialMomentumFluxX = volumeFlux * upwindTangentialX;
        const double tangentialMomentumFluxY = volumeFlux * upwindTangentialY;
        const double tangentialMomentumFluxZ = volumeFlux * upwindTangentialZ;

        momentumFluxX[firstIndex] -= netNormalFirst * firstTangentX + tangentialMomentumFluxX;
        momentumFluxY[firstIndex] -= netNormalFirst * firstTangentY + tangentialMomentumFluxY;
        momentumFluxZ[firstIndex] -= netNormalFirst * firstTangentZ + tangentialMomentumFluxZ;

        momentumFluxX[secondIndex] -= netNormalSecond * secondTangentX - tangentialMomentumFluxX;
        momentumFluxY[secondIndex] -= netNormalSecond * secondTangentY - tangentialMomentumFluxY;
        momentumFluxZ[secondIndex] -= netNormalSecond * secondTangentZ - tangentialMomentumFluxZ;
    }

    const material::MaterialProperties materialProperties =
        material::getMaterialProperties(state.primaryFluidMaterial);
    const double referenceDensity = materialProperties.referenceDensityKilogramsPerCubicMeter;
    const double specificHeat = materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double volumetricHeatCapacity = referenceDensity * specificHeat;
    const double inverseReferenceDensity = 1.0 / referenceDensity;
    const double dragCoefficient = std::max(configuration.turbulentBasalDragCoefficient, materialProperties.basalDragCoefficient);
    const double coulombFrictionTangent = material::computeCoulombFrictionTangent(state.primaryFluidMaterial);
    const bool applyRadiativeCooling = configuration.enableRadiativeCoolingToSpace && (materialProperties.thermalEmissivity > 0.0);
    const bool applySolarInsolation = applyRadiativeCooling && configuration.astronomyConfiguration.enableSolarInsolation;
    const bool applyInteriorGeothermal = configuration.interiorConfiguration.enableInteriorGeothermalHeat;
    const bool applyCoriolis = configuration.astronomyConfiguration.enableCoriolisForce;
    const astronomy::PlanetaryAstronomyState astronomyState =
        astronomy::evaluatePlanetaryAstronomy(configuration.astronomyConfiguration, state.elapsedTimeSeconds + 0.5 * substepDeltaSeconds);
    const double spinAngularVelocity = astronomyState.spinAngularVelocityRadiansPerSecond;
    const auto& interiorConfig = configuration.interiorConfiguration;
    const double mantleArealHeatCapacity =
        interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interiorConfig);
    const double startPlanetaryAgeSeconds =
        configuration.astronomyConfiguration.initialEpochAgeSeconds + state.elapsedTimeSeconds;
    const double substepRadiogenicMantleDeltaKelvin = applyInteriorGeothermal
        ? interior::computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
              interiorConfig, startPlanetaryAgeSeconds, substepDeltaSeconds
          )
        : 0.0;
    const double minimumSpecificEnthalpy = std::min(
        configuration.spaceBackgroundTemperatureKelvin,
        material::computeSpecificEnthalpyEquivalentKelvin(
            configuration.minimumTemperatureKelvin, state.primaryFluidMaterial
        )
    );
    const double maximumSpecificEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(
        configuration.maximumTemperatureKelvin, state.primaryFluidMaterial
    );

    double substepRadiatedEnergyJoules = 0.0;
    double substepAbsorbedSolarEnergyJoules = 0.0;
    double substepRadiogenicEnergyJoules = 0.0;
    double instantaneousPowerWatts = 0.0;
    double instantaneousSolarPowerWatts = 0.0;
    double instantaneousGeothermalPowerWatts = 0.0;

    if (state.incomingShortwaveFluxWattsPerSquareMeter.size() < cellCount) {
        state.incomingShortwaveFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (state.cumulativeAbsorbedSolarDepthTemperature.size() < cellCount) {
        state.cumulativeAbsorbedSolarDepthTemperature.resize(cellCount, 0.0);
    }
    if (state.mantleTemperatureDeltaKelvin.size() < cellCount) {
        state.mantleTemperatureDeltaKelvin.resize(cellCount, 0.0);
    }
    if (state.lowerMantleTemperatureDeltaKelvin.size() < cellCount) {
        state.lowerMantleTemperatureDeltaKelvin.resize(cellCount, 0.0);
    }
    if (state.broadUpperMantleDeltaKelvin.size() < cellCount) {
        state.broadUpperMantleDeltaKelvin.resize(cellCount, 0.0);
    }
    if (state.crustThicknessMeters.size() < cellCount) {
        state.crustThicknessMeters.resize(cellCount, 0.0);
    }
    if (state.basalGeothermalFluxWattsPerSquareMeter.size() < cellCount) {
        state.basalGeothermalFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (state.cumulativeRadiogenicMantleDeltaKelvin.size() < cellCount) {
        state.cumulativeRadiogenicMantleDeltaKelvin.resize(cellCount, 0.0);
    }
    if (state.cumulativeGeothermalDepthTemperature.size() < cellCount) {
        state.cumulativeGeothermalDepthTemperature.resize(cellCount, 0.0);
    }

    for (std::uint32_t cellIndex = 0; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
        const math::Vector3Double& unitNormal = grid.cellDirections[cellIndex];
        const double depthRate = depthFluxAccumulator[cellIndex] * inverseArea;
        const double enthalpyRate = enthalpyFluxAccumulator[cellIndex] * inverseArea;

        const double updatedDepth = std::max(
            kMinimumSafeDepthMeters,
            state.fluidDepthMeters[cellIndex] + substepDeltaSeconds * depthRate
        );
        const double advectedDepthEnthalpy =
            state.depthTemperatureProduct[cellIndex] + substepDeltaSeconds * enthalpyRate;
        const double advectedSpecificEnthalpy = advectedDepthEnthalpy / updatedDepth;

        double cooledSpecificEnthalpy = advectedSpecificEnthalpy;
        double updatedDepthEnthalpy = advectedDepthEnthalpy;
        double cellSolarFlux = 0.0;
        if (applyRadiativeCooling) {
            if (applySolarInsolation) {
                const material::MaterialIdentifier cellMaterialId =
                    (cellIndex < state.cellMaterialIdentifiers.size())
                        ? state.cellMaterialIdentifiers[cellIndex]
                        : state.primaryFluidMaterial;
                const double surfaceAlbedo =
                    material::computeSurfaceSolarAlbedo(material::getMaterialProperties(cellMaterialId));
                cellSolarFlux = astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(
                    configuration.astronomyConfiguration,
                    unitNormal,
                    state.elapsedTimeSeconds,
                    substepDeltaSeconds,
                    surfaceAlbedo
                );
            }
            const material::NetRadiativeBalanceResult balance = material::advanceEnthalpyNetRadiativeBalance(
                advectedSpecificEnthalpy,
                materialProperties,
                updatedDepth,
                cellSolarFlux,
                configuration.spaceBackgroundTemperatureKelvin,
                substepDeltaSeconds
            );
            cooledSpecificEnthalpy = balance.updatedSpecificEnthalpyEquivalentKelvin;
            updatedDepthEnthalpy = updatedDepth * cooledSpecificEnthalpy;
            const double absorbedDepthEnthalpy = updatedDepth * balance.absorbedSolarEnthalpyEquivalentKelvin;
            const double radiatedDepthEnthalpy = updatedDepth * balance.radiatedEnthalpyEquivalentKelvin;
            state.cumulativeAbsorbedSolarDepthTemperature[cellIndex] += absorbedDepthEnthalpy;
            state.cumulativeRadiatedDepthTemperature[cellIndex] += radiatedDepthEnthalpy;
            substepAbsorbedSolarEnergyJoules += absorbedDepthEnthalpy * cellArea * volumetricHeatCapacity;
            substepRadiatedEnergyJoules += radiatedDepthEnthalpy * cellArea * volumetricHeatCapacity;
            state.incomingShortwaveFluxWattsPerSquareMeter[cellIndex] = cellSolarFlux;
            instantaneousSolarPowerWatts += cellArea * cellSolarFlux;
        } else {
            state.incomingShortwaveFluxWattsPerSquareMeter[cellIndex] = 0.0;
        }

        // Slice 4.1 + 4.2b: 2-layer emergent Rayleigh-Benard mantle convection, 4-isotope radiogenic heating,
        // conductive/heat-pipe geothermal flux, and Stefan crustal growth before mandatory final phase equilibration.
        const double previousConductiveLidMeters = state.crustThicknessMeters[cellIndex];
        if (applyInteriorGeothermal) {
            double upperMantleDeltaKelvin =
                state.mantleTemperatureDeltaKelvin[cellIndex] +
                (applyLateralMantleDiffusion ? (substepDeltaSeconds * mantleFluxAccumulator[cellIndex] * inverseArea) : 0.0);
            double lowerMantleDeltaKelvin =
                state.lowerMantleTemperatureDeltaKelvin[cellIndex] +
                (applyLateralMantleDiffusion ? (substepDeltaSeconds * lowerMantleFluxAccumulator[cellIndex] * inverseArea) : 0.0);
            double broadMantleDeltaKelvin =
                state.broadUpperMantleDeltaKelvin[cellIndex] +
                (applyLateralMantleDiffusion ? (substepDeltaSeconds * broadMantleFluxAccumulator[cellIndex] * inverseArea) : 0.0);
            if (twoLayerMantleActive) {
                broadMantleDeltaKelvin = interior::advanceBroadInhibitionRelaxationKelvin(
                    interiorConfig, broadMantleDeltaKelvin, upperMantleDeltaKelvin, substepDeltaSeconds
                );
                interior::advanceTwoLayerRayleighBenardVerticalExchange(
                    interiorConfig,
                    configuration.surfaceGravityMetersPerSecondSquared,
                    upperMantleDeltaKelvin,
                    lowerMantleDeltaKelvin,
                    broadMantleDeltaKelvin,
                    substepDeltaSeconds
                );
            }
            const material::PhaseEquilibriumState preGeothermalEquilibrium =
                material::equilibratePhaseFromEnthalpy(cooledSpecificEnthalpy, state.primaryFluidMaterial);
            const interior::InteriorThermalStepResult interiorStep = interior::advanceCellInteriorThermalExchange(
                interiorConfig,
                materialProperties,
                updatedDepth,
                cooledSpecificEnthalpy,
                preGeothermalEquilibrium.temperatureKelvin,
                preGeothermalEquilibrium.solidFraction,
                upperMantleDeltaKelvin,
                state.crustThicknessMeters[cellIndex],
                substepRadiogenicMantleDeltaKelvin,
                minimumSpecificEnthalpy,
                maximumSpecificEnthalpy,
                substepDeltaSeconds
            );
            cooledSpecificEnthalpy = interiorStep.updatedSurfaceSpecificEnthalpyEquivalentKelvin;
            updatedDepthEnthalpy = updatedDepth * cooledSpecificEnthalpy;
            state.mantleTemperatureDeltaKelvin[cellIndex] = interiorStep.updatedMantleTemperatureDeltaKelvin;
            if (twoLayerMantleActive) {
                state.lowerMantleTemperatureDeltaKelvin[cellIndex] =
                    lowerMantleDeltaKelvin + interiorStep.radiogenicMantleDeltaTemperatureKelvin;
                state.broadUpperMantleDeltaKelvin[cellIndex] = broadMantleDeltaKelvin;
            }
            state.crustThicknessMeters[cellIndex] = interiorStep.updatedCrustThicknessMeters;
            state.basalGeothermalFluxWattsPerSquareMeter[cellIndex] = interiorStep.basalGeothermalFluxWattsPerSquareMeter;
            state.cumulativeRadiogenicMantleDeltaKelvin[cellIndex] += interiorStep.radiogenicMantleDeltaTemperatureKelvin;
            state.cumulativeGeothermalDepthTemperature[cellIndex] +=
                updatedDepth * interiorStep.geothermalSurfaceDeltaEnthalpyEquivalentKelvin;
            substepRadiogenicEnergyJoules +=
                cellArea * mantleArealHeatCapacity * interiorStep.radiogenicMantleDeltaTemperatureKelvin;
            instantaneousGeothermalPowerWatts += cellArea * interiorStep.basalGeothermalFluxWattsPerSquareMeter;
        } else {
            state.basalGeothermalFluxWattsPerSquareMeter[cellIndex] = 0.0;
        }

        // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
        const material::PhaseEquilibriumState equilibrium =
            material::equilibratePhaseFromEnthalpy(cooledSpecificEnthalpy, state.primaryFluidMaterial);

        if (applyRadiativeCooling) {
            const double cellOutgoingFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(
                materialProperties.thermalEmissivity,
                equilibrium.temperatureKelvin,
                configuration.spaceBackgroundTemperatureKelvin
            );
            state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = cellOutgoingFlux;
            instantaneousPowerWatts += cellArea * cellOutgoingFlux;
        } else {
            state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = 0.0;
        }

        state.depthRateMetersPerSecond[cellIndex] = depthRate;
        state.temperatureRateKelvinPerSecond[cellIndex] =
            (equilibrium.temperatureKelvin - state.temperatureKelvin[cellIndex]) / substepDeltaSeconds;

        state.fluidDepthMeters[cellIndex] = updatedDepth;
        state.depthTemperatureProduct[cellIndex] = updatedDepthEnthalpy;
        state.temperatureKelvin[cellIndex] = equilibrium.temperatureKelvin;
        state.solidFraction[cellIndex] = equilibrium.solidFraction;
        state.cellMaterialIdentifiers[cellIndex] = equilibrium.effectiveMaterialIdentifier;

        // Slice 4.3 (#95): 3-layer Crust / Lithosphere / Asthenosphere separation, emergent differentiation,
        // crust age, and Airy + thermal isostatic topography (preserves exact fluid mass & enthalpy).
        if (cellIndex < state.chemicalCrustThicknessMeters.size()) {
            const double upperMantleTempKelvin = std::max(
                interiorConfig.initialMantlePotentialTemperatureKelvin + state.mantleTemperatureDeltaKelvin[cellIndex],
                interiorConfig.minimumMantleTemperatureKelvin
            );
            const double currentMantleMassDelta =
                (cellIndex < state.mantleSourceMassDeltaKilogramsPerSquareMeter.size())
                    ? state.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex]
                    : 0.0;
            const double currentMantleFelsicDelta =
                (cellIndex < state.mantleFelsicMassDeltaKilogramsPerSquareMeter.size())
                    ? state.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex]
                    : 0.0;
            const double currentCrustMass =
                (cellIndex < state.chemicalCrustMassKilogramsPerSquareMeter.size())
                    ? state.chemicalCrustMassKilogramsPerSquareMeter[cellIndex]
                    : -1.0;
            const interior::CrustalIsostasyStepResult isostasyStep = interior::advanceCrustalDifferentiationAndIsostasy(
                interiorConfig,
                state.primaryFluidMaterial,
                previousConductiveLidMeters,
                state.crustThicknessMeters[cellIndex],
                state.chemicalCrustThicknessMeters[cellIndex],
                state.crustFelsicFraction[cellIndex],
                state.crustAgeSeconds[cellIndex],
                state.isostaticElevationMeters[cellIndex],
                state.bedrockElevationMeters[cellIndex],
                equilibrium.temperatureKelvin,
                equilibrium.solidFraction,
                upperMantleTempKelvin,
                substepDeltaSeconds,
                currentMantleMassDelta,
                currentMantleFelsicDelta,
                currentCrustMass
            );
            state.chemicalCrustThicknessMeters[cellIndex] = isostasyStep.updatedChemicalCrustThicknessMeters;
            if (cellIndex < state.chemicalCrustMassKilogramsPerSquareMeter.size()) {
                state.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] =
                    isostasyStep.updatedChemicalCrustMassKilogramsPerSquareMeter;
            }
            if (cellIndex < state.mantleSourceMassDeltaKilogramsPerSquareMeter.size()) {
                state.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] =
                    isostasyStep.updatedMantleSourceMassDeltaKilogramsPerSquareMeter;
            }
            if (cellIndex < state.mantleFelsicMassDeltaKilogramsPerSquareMeter.size()) {
                state.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex] =
                    isostasyStep.updatedMantleFelsicMassDeltaKilogramsPerSquareMeter;
            }
            state.crustFelsicFraction[cellIndex] = isostasyStep.updatedCrustFelsicFraction;
            state.crustAgeSeconds[cellIndex] = isostasyStep.updatedCrustAgeSeconds;
            state.lithosphereThicknessMeters[cellIndex] = isostasyStep.updatedLithosphereThicknessMeters;
            state.crustBulkDensityKilogramsPerCubicMeter[cellIndex] =
                isostasyStep.updatedCrustBulkDensityKilogramsPerCubicMeter;
            state.asthenosphereLog10ViscosityPascalSeconds[cellIndex] =
                isostasyStep.updatedAsthenosphereLog10ViscosityPascalSeconds;
            state.dynamicTopographyMeters[cellIndex] = isostasyStep.updatedDynamicTopographyMeters;
            state.isostaticElevationMeters[cellIndex] = isostasyStep.updatedIsostaticElevationMeters;
            state.bedrockElevationMeters[cellIndex] = isostasyStep.updatedBedrockElevationMeters;
            if (equilibrium.isRheologicallyLocked && interiorConfig.enableDifferentiationAndIsostasy) {
                state.cellMaterialIdentifiers[cellIndex] = isostasyStep.resolvedSolidLithology;
            }
        }

        if (equilibrium.isRheologicallyLocked) {
            state.momentumComponentX[cellIndex] = 0.0;
            state.momentumComponentY[cellIndex] = 0.0;
            state.momentumComponentZ[cellIndex] = 0.0;
            continue;
        }

        double updatedMomentumX = state.momentumComponentX[cellIndex] +
                                  substepDeltaSeconds * momentumFluxX[cellIndex] * inverseArea;
        double updatedMomentumY = state.momentumComponentY[cellIndex] +
                                  substepDeltaSeconds * momentumFluxY[cellIndex] * inverseArea;
        double updatedMomentumZ = state.momentumComponentZ[cellIndex] +
                                  substepDeltaSeconds * momentumFluxZ[cellIndex] * inverseArea;

        const double radialComponent =
            updatedMomentumX * unitNormal.coordinateX +
            updatedMomentumY * unitNormal.coordinateY +
            updatedMomentumZ * unitNormal.coordinateZ;
        updatedMomentumX -= radialComponent * unitNormal.coordinateX;
        updatedMomentumY -= radialComponent * unitNormal.coordinateY;
        updatedMomentumZ -= radialComponent * unitNormal.coordinateZ;

        // Exact energy-conserving tangent-plane Coriolis rotation by -2 * Omega * sin(lat) * dt (Slice 3).
        if (applyCoriolis && spinAngularVelocity > 0.0) {
            const double coriolisAngle = 2.0 * spinAngularVelocity * unitNormal.coordinateY * substepDeltaSeconds;
            const double cosAngle = std::cos(coriolisAngle);
            const double sinAngle = std::sin(coriolisAngle);
            const double crossX = unitNormal.coordinateY * updatedMomentumZ - unitNormal.coordinateZ * updatedMomentumY;
            const double crossY = unitNormal.coordinateZ * updatedMomentumX - unitNormal.coordinateX * updatedMomentumZ;
            const double crossZ = unitNormal.coordinateX * updatedMomentumY - unitNormal.coordinateY * updatedMomentumX;
            updatedMomentumX = cosAngle * updatedMomentumX - sinAngle * crossX;
            updatedMomentumY = cosAngle * updatedMomentumY - sinAngle * crossY;
            updatedMomentumZ = cosAngle * updatedMomentumZ - sinAngle * crossZ;
        }

        // Material-driven rheology: Newtonian, VFT + Roscoe crystal suspension, or Coulomb granular friction.
        const double viscosityPascalSeconds = material::computeSuspensionDynamicViscosityPascalSeconds(
            state.primaryFluidMaterial,
            equilibrium.temperatureKelvin,
            equilibrium.solidFraction
        );
        const double kinematicViscosity = viscosityPascalSeconds * inverseReferenceDensity;
        const double inverseUpdatedDepth = 1.0 / updatedDepth;
        const double flowSpeed = std::sqrt(
            updatedMomentumX * updatedMomentumX +
            updatedMomentumY * updatedMomentumY +
            updatedMomentumZ * updatedMomentumZ
        ) * inverseUpdatedDepth;

        const double molecularDragRate = (3.0 * kinematicViscosity) * inverseUpdatedDepth * inverseUpdatedDepth;
        const double turbulentDragRate = (dragCoefficient * flowSpeed) * inverseUpdatedDepth;
        const double dampingScale = 1.0 / (1.0 + substepDeltaSeconds * (molecularDragRate + turbulentDragRate));

        updatedMomentumX *= dampingScale;
        updatedMomentumY *= dampingScale;
        updatedMomentumZ *= dampingScale;

        // Savage & Hutter (1989) Coulomb yield friction for granular flows (sand, snow, avalanches).
        if (coulombFrictionTangent > 0.0 && flowSpeed > 0.0) {
            const double dampedSpeed = flowSpeed * dampingScale;
            const double coulombDeceleration = coulombFrictionTangent * gravity * substepDeltaSeconds;
            if (dampedSpeed <= coulombDeceleration) {
                updatedMomentumX = 0.0;
                updatedMomentumY = 0.0;
                updatedMomentumZ = 0.0;
            } else {
                const double granularScale = (dampedSpeed - coulombDeceleration) / dampedSpeed;
                updatedMomentumX *= granularScale;
                updatedMomentumY *= granularScale;
                updatedMomentumZ *= granularScale;
            }
        }

        state.momentumComponentX[cellIndex] = updatedMomentumX;
        state.momentumComponentY[cellIndex] = updatedMomentumY;
        state.momentumComponentZ[cellIndex] = updatedMomentumZ;
    }

    state.cumulativeRadiatedEnergyJoules += substepRadiatedEnergyJoules;
    state.lastInstantaneousRadiatedPowerWatts = instantaneousPowerWatts;
    state.cumulativeAbsorbedSolarEnergyJoules += substepAbsorbedSolarEnergyJoules;
    state.lastInstantaneousAbsorbedSolarPowerWatts = instantaneousSolarPowerWatts;
    state.cumulativeRadiogenicEnergyJoules += substepRadiogenicEnergyJoules;
    state.lastInstantaneousGeothermalPowerWatts = instantaneousGeothermalPowerWatts;
    const double endPlanetaryAgeSeconds =
        configuration.astronomyConfiguration.initialEpochAgeSeconds + state.elapsedTimeSeconds + substepDeltaSeconds;
    state.lastInstantaneousRadiogenicPowerWatts = applyInteriorGeothermal
        ? (grid.totalSurfaceAreaSquareMeters *
           interiorConfig.mantleReferenceDensityKilogramsPerCubicMeter *
           interiorConfig.mantleEffectiveThermalThicknessMeters *
           interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfig, endPlanetaryAgeSeconds))
        : 0.0;
    state.elapsedTimeSeconds += substepDeltaSeconds;
    state.completedStepCount += 1ULL;
}

} // namespace

PlanetStepMetrics advancePlanetContinuum(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double requestedDeltaSeconds,
    std::uint32_t maximumSubstepBudget
) {
    PlanetStepMetrics metrics{};
    if (requestedDeltaSeconds <= 0.0 || grid.totalCellCount == 0U || grid.minimumCellWidthMeters <= 0.0) {
        return metrics;
    }

    constexpr double minimumRemainingEpsilonSeconds = 1.0e-12;
    double remainingSeconds = requestedDeltaSeconds;

    while (remainingSeconds > minimumRemainingEpsilonSeconds &&
           (maximumSubstepBudget == 0U || metrics.executedSubstepCount < maximumSubstepBudget)) {
        const double maximumWaveSpeed = prepareCellDerivedFieldsAndMaximumSpeed(configuration, state);
        const double maximumStableSubstepSeconds =
            (configuration.maximumCourantNumber * grid.minimumCellWidthMeters) / std::max(maximumWaveSpeed, 1.0e-9);
        const double substepDeltaSeconds = std::min(remainingSeconds, maximumStableSubstepSeconds);

        executeSingleContinuumSubstep(grid, configuration, state, substepDeltaSeconds);

        const double realizedCourant =
            (substepDeltaSeconds * maximumWaveSpeed) / grid.minimumCellWidthMeters;
        metrics.executedSubstepCount += 1U;
        metrics.actualSubstepSeconds = substepDeltaSeconds;
        metrics.executedDeltaSeconds += substepDeltaSeconds;
        metrics.maximumCourantNumber = std::max(metrics.maximumCourantNumber, realizedCourant);
        remainingSeconds = std::max(0.0, remainingSeconds - substepDeltaSeconds);
    }

    metrics.remainingDeltaSeconds = (remainingSeconds > minimumRemainingEpsilonSeconds) ? remainingSeconds : 0.0;
    metrics.substepBudgetExhausted = (metrics.remainingDeltaSeconds > 0.0);
    state.lastCourantFriedrichsLewyNumber = metrics.maximumCourantNumber;
    return metrics;
}

} // namespace derivean::simulation::planet
