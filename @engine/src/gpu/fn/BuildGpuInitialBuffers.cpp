#include "gpu/fn/BuildGpuInitialBuffers.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::engine::gpu {

namespace {

float srgbChannelToLinear(std::uint32_t channelByte) noexcept {
    const float normalized = static_cast<float>(channelByte) / 255.0f;
    return std::pow(normalized, 2.2f);
}

GpuMaterialParameters packGpuMaterialEntry(simulation::material::MaterialIdentifier identifier) noexcept {
    const auto properties = simulation::material::getMaterialProperties(identifier);
    const double coulombTangent = simulation::material::computeCoulombFrictionTangent(identifier);

    const std::uint32_t colorHex = properties.drySurfaceColorHex;
    const float linearRed = srgbChannelToLinear((colorHex >> 16U) & 0xFFU);
    const float linearGreen = srgbChannelToLinear((colorHex >> 8U) & 0xFFU);
    const float linearBlue = srgbChannelToLinear(colorHex & 0xFFU);

    const float vftAOrViscosity =
        (properties.rheologyModel == simulation::material::RheologyModel::VogelFulcherTammannMelt)
            ? static_cast<float>(properties.vogelFulcherConstantA)
            : static_cast<float>(properties.referenceDynamicViscosityPascalSeconds);

    const float minimumTemperature =
        static_cast<float>(simulation::material::cosmicMicrowaveBackgroundTemperatureKelvin);
    const float maximumTemperature = 3400.0f;
    const double safeDensity = std::max(properties.referenceDensityKilogramsPerCubicMeter, 1.0);
    const double safeSpecificHeat = std::max(properties.specificHeatCapacityJoulesPerKilogramKelvin, 1.0);

    return GpuMaterialParameters{
        static_cast<float>(properties.referenceDensityKilogramsPerCubicMeter),
        static_cast<float>(1.0 / safeDensity),
        static_cast<float>(properties.solidusTemperatureKelvin),
        static_cast<float>(properties.liquidusTemperatureKelvin),
        static_cast<float>(static_cast<std::uint32_t>(properties.rheologyModel)),
        vftAOrViscosity,
        static_cast<float>(properties.vogelFulcherConstantB),
        static_cast<float>(properties.vogelFulcherConstantC),
        static_cast<float>(properties.basalDragCoefficient),
        static_cast<float>(coulombTangent),
        minimumTemperature,
        maximumTemperature,
        linearRed,
        linearGreen,
        linearBlue,
        static_cast<float>(properties.thermalEmissivity),
        static_cast<float>(properties.specificHeatCapacityJoulesPerKilogramKelvin),
        static_cast<float>(1.0 / (safeDensity * safeSpecificHeat)),
        static_cast<float>(properties.thermalConductivityWattsPerMeterKelvin),
        static_cast<float>(properties.latentHeatFusionJoulesPerKilogram),
    };
}

} // namespace

std::vector<GpuMaterialParameters> buildGpuMaterialParametersTable() {
    std::vector<GpuMaterialParameters> table(simulation::material::gpuMaterialTableSlotCount);
    const std::uint32_t baseCount =
        static_cast<std::uint32_t>(simulation::material::MaterialIdentifier::BaseMaterialCount);
    for (std::uint32_t baseIndex = 0U; baseIndex < simulation::material::maximumBaseMaterialSlots; ++baseIndex) {
        const auto identifier =
            (baseIndex < baseCount)
                ? static_cast<simulation::material::MaterialIdentifier>(baseIndex)
                : simulation::material::MaterialIdentifier::SilicateMagma;
        table[baseIndex] = packGpuMaterialEntry(identifier);
        table[baseIndex + simulation::material::maximumBaseMaterialSlots] =
            packGpuMaterialEntry(simulation::material::makeMoltenMaterial(identifier));
    }
    return table;
}

std::vector<GpuPlanetEdgeGeometry> buildGpuPlanetEdgeGeometry(
    const simulation::sphere::VoronoiSphereGrid& planetGrid
) {
    std::vector<GpuPlanetEdgeGeometry> gpuEdges;
    gpuEdges.resize(planetGrid.edges.size());
    for (std::size_t edgeIndex = 0; edgeIndex < planetGrid.edges.size(); ++edgeIndex) {
        const auto& edge = planetGrid.edges[edgeIndex];
        gpuEdges[edgeIndex] = GpuPlanetEdgeGeometry{
            edge.firstCellIndex,
            edge.secondCellIndex,
            static_cast<float>(edge.edgeLengthMeters),
            static_cast<float>(edge.centerDistanceMeters),
            static_cast<float>(edge.outwardTangentFromFirst.coordinateX),
            static_cast<float>(edge.outwardTangentFromFirst.coordinateY),
            static_cast<float>(edge.outwardTangentFromFirst.coordinateZ),
            0.0f,
            static_cast<float>(edge.outwardTangentFromSecond.coordinateX),
            static_cast<float>(edge.outwardTangentFromSecond.coordinateY),
            static_cast<float>(edge.outwardTangentFromSecond.coordinateZ),
            0.0f,
        };
    }
    return gpuEdges;
}

std::vector<GpuPlanetCellTopology> buildGpuPlanetCellTopology(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration
) {
    std::vector<GpuPlanetCellTopology> topologies;
    topologies.resize(planetGrid.totalCellCount);
    for (std::uint32_t cellIndex = 0; cellIndex < planetGrid.totalCellCount; ++cellIndex) {
        const auto& direction = planetGrid.cellDirections[cellIndex];
        const auto& incidentEdges = planetGrid.cellIncidentEdgeIndices[cellIndex];
        const auto& incidentSigns = planetGrid.cellIncidentEdgeSigns[cellIndex];
        const std::uint8_t vertexCount = planetGrid.cellPolygonVertexCounts[cellIndex];

        topologies[cellIndex] = GpuPlanetCellTopology{
            static_cast<float>(direction.coordinateX),
            static_cast<float>(direction.coordinateY),
            static_cast<float>(direction.coordinateZ),
            static_cast<float>(planetGrid.cellInverseAreasPerSquareMeter[cellIndex]),
            static_cast<float>(planetGrid.cellAreasSquareMeters[cellIndex]),
            static_cast<float>(planetConfiguration.referenceFluidDepthMeters),
            static_cast<float>(vertexCount),
            0.0f,
            incidentEdges[0],
            incidentEdges[1],
            incidentEdges[2],
            incidentEdges[3],
            incidentEdges[4],
            incidentEdges[5],
            static_cast<std::uint32_t>(vertexCount),
            0U,
            static_cast<float>(incidentSigns[0]),
            static_cast<float>(incidentSigns[1]),
            static_cast<float>(incidentSigns[2]),
            static_cast<float>(incidentSigns[3]),
            static_cast<float>(incidentSigns[4]),
            static_cast<float>(incidentSigns[5]),
            0.0f,
            0.0f,
        };
    }
    return topologies;
}

std::vector<GpuPlanetCellState> buildGpuPlanetInitialCellStates(
    const simulation::planet::PlanetState& planetState
) {
    const std::size_t cellCount = planetState.fluidDepthMeters.size();
    const float gpuMaterialIndex =
        static_cast<float>(simulation::material::computeGpuMaterialTableIndex(planetState.primaryFluidMaterial));
    std::vector<GpuPlanetCellState> states(cellCount);
    for (std::size_t cellIndex = 0; cellIndex < cellCount; ++cellIndex) {
        const float cumulativeRadiated =
            (cellIndex < planetState.cumulativeRadiatedDepthTemperature.size())
                ? static_cast<float>(planetState.cumulativeRadiatedDepthTemperature[cellIndex])
                : 0.0f;
        const float outgoingFlux =
            (cellIndex < planetState.outgoingLongwaveFluxWattsPerSquareMeter.size())
                ? static_cast<float>(planetState.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex])
                : 0.0f;
        states[cellIndex] = GpuPlanetCellState{
            static_cast<float>(planetState.fluidDepthMeters[cellIndex]),
            static_cast<float>(planetState.momentumComponentX[cellIndex]),
            static_cast<float>(planetState.momentumComponentY[cellIndex]),
            static_cast<float>(planetState.momentumComponentZ[cellIndex]),
            static_cast<float>(planetState.depthTemperatureProduct[cellIndex]),
            static_cast<float>(planetState.temperatureKelvin[cellIndex]),
            static_cast<float>(planetState.depthRateMetersPerSecond[cellIndex]),
            static_cast<float>(planetState.temperatureRateKelvinPerSecond[cellIndex]),
            static_cast<float>(planetState.bedrockElevationMeters[cellIndex]),
            0.0f,
            gpuMaterialIndex,
            0.0f,
            cumulativeRadiated,
            outgoingFlux,
            0.0f,
            0.0f,
        };
    }
    return states;
}

std::vector<GpuPlanetGlobeVertex> buildGpuPlanetGlobeVertices(
    const simulation::sphere::VoronoiSphereGrid& planetGrid
) {
    std::vector<GpuPlanetGlobeVertex> vertices;
    vertices.reserve(static_cast<std::size_t>(planetGrid.totalCellCount) * 18U);

    for (std::uint32_t cellIndex = 0; cellIndex < planetGrid.totalCellCount; ++cellIndex) {
        const std::uint8_t vertexCount = planetGrid.cellPolygonVertexCounts[cellIndex];
        const auto& corners = planetGrid.cellPolygonCornerDirections[cellIndex];
        const auto& center = planetGrid.cellDirections[cellIndex];

        const float normalX = static_cast<float>(center.coordinateX);
        const float normalY = static_cast<float>(center.coordinateY);
        const float normalZ = static_cast<float>(center.coordinateZ);

        for (std::uint8_t cornerSlot = 0; cornerSlot < vertexCount; ++cornerSlot) {
            const std::uint8_t nextSlot = static_cast<std::uint8_t>((cornerSlot + 1U) % vertexCount);
            const auto& firstCorner = corners[cornerSlot];
            const auto& secondCorner = corners[nextSlot];

            vertices.push_back(GpuPlanetGlobeVertex{normalX, normalY, normalZ, 0.5f, normalX, normalY, normalZ, cellIndex});
            vertices.push_back(GpuPlanetGlobeVertex{
                static_cast<float>(firstCorner.coordinateX),
                static_cast<float>(firstCorner.coordinateY),
                static_cast<float>(firstCorner.coordinateZ),
                0.0f,
                normalX,
                normalY,
                normalZ,
                cellIndex,
            });
            vertices.push_back(GpuPlanetGlobeVertex{
                static_cast<float>(secondCorner.coordinateX),
                static_cast<float>(secondCorner.coordinateY),
                static_cast<float>(secondCorner.coordinateZ),
                0.0f,
                normalX,
                normalY,
                normalZ,
                cellIndex,
            });
        }
    }
    return vertices;
}

std::vector<GpuSurfaceCellState> buildGpuInitialSurfaceDomains(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    threading::NativeThreadPool& performanceThreadPool
) {
    std::vector<GpuSurfaceCellState> allDomainStates(gpuSurfaceTotalCellCount);

    const simulation::planet::PlanetContinuousSample anchorSample =
        simulation::planet::samplePlanetContinuousAtDirection(
            planetGrid, planetConfiguration, livePlanetState, surfaceAnchor.anchorDirection
        );

    // Coherent physical multi-scale magma swell spectrum evaluated across all 4 domains simultaneously
    // so domains 0..3 start 100% continuous across every coarse-to-fine interface.
    struct CoherentWaveMode {
        double waveVectorEastRadiansPerMeter = 0.0;
        double waveVectorNorthRadiansPerMeter = 0.0;
        double amplitudeMeters = 0.0;
        double phaseRadians = 0.0;
        double temperatureAmplitudeKelvin = 0.0;
        double temperaturePhaseRadians = 0.0;
        double waveSpeedMetersPerSecond = 0.0;
    };

    constexpr std::size_t modeCount = 10U;
    constexpr std::array<double, modeCount> wavelengthsMeters = {
        3.2, 7.5, 18.0, 42.0, 110.0, 260.0, 640.0, 1500.0, 3600.0, 8200.0
    };
    // Physically bounded multi-scale magma ocean swell amplitudes (peak sum <= 2.15 m < Domain 0 reference depth 4.0 m)
    // so every domain stays strictly positive-depth and below CFL <= 0.35 while showing clear km-scale ocean swells.
    constexpr std::array<double, modeCount> waveAmplitudesMeters = {
        0.045, 0.075, 0.11, 0.15, 0.19, 0.24, 0.28, 0.32, 0.35, 0.38
    };
    constexpr std::array<double, modeCount> temperatureAmplitudesKelvin = {
        12.0, 16.0, 20.0, 26.0, 32.0, 38.0, 46.0, 54.0, 64.0, 74.0
    };

    const double gravity = planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double twoPi = 2.0 * std::numbers::pi;
    const std::uint64_t seedValue =
        planetConfiguration.randomSeed ^ (static_cast<std::uint64_t>(surfaceAnchor.hostingPlanetCellIndex) * 0x9E3779B97F4A7C15ULL);

    std::array<CoherentWaveMode, modeCount> waveModes{};
    for (std::size_t modeIndex = 0; modeIndex < modeCount; ++modeIndex) {
        const double angleRadians =
            simulation::math::sampleDeterministicSignedUnit(seedValue, modeIndex * 8ULL + 1ULL) * std::numbers::pi;
        const double waveNumber = twoPi / wavelengthsMeters[modeIndex];
        // Airy (1845) deep-fluid gravity wave angular frequency omega = sqrt(g * k) -> orbital speed = A * omega.
        const double airyAngularFrequency = std::sqrt(gravity * waveNumber);
        waveModes[modeIndex] = CoherentWaveMode{
            waveNumber * std::cos(angleRadians),
            waveNumber * std::sin(angleRadians),
            waveAmplitudesMeters[modeIndex],
            simulation::math::sampleDeterministicSignedUnit(seedValue, modeIndex * 8ULL + 2ULL) * std::numbers::pi,
            temperatureAmplitudesKelvin[modeIndex],
            simulation::math::sampleDeterministicSignedUnit(seedValue, modeIndex * 8ULL + 3ULL) * std::numbers::pi,
            airyAngularFrequency,
        };
    }

    // Populate all 4 domains x 512 rows in parallel on CPU P-cores.
    const std::uint32_t totalRowWorkItems = gpuSurfaceDomainCount * gpuSurfaceDomainDimension;
    performanceThreadPool.executeParallelFor(totalRowWorkItems, [&](std::uint32_t rowWorkIndex) {
        const std::uint32_t domainIndex = rowWorkIndex / gpuSurfaceDomainDimension;
        const std::uint32_t northIndex = rowWorkIndex % gpuSurfaceDomainDimension;

        const double cellSpacingMeters = static_cast<double>(gpuSurfaceDomainSpacingMeters[domainIndex]);
        const double referenceDepthMeters = static_cast<double>(gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
        const double halfSpanMeters = 0.5 * static_cast<double>(gpuSurfaceDomainDimension) * cellSpacingMeters;
        const double minimumResolvableWavelength = cellSpacingMeters * 5.0;

        const double centerNorthMeters = (static_cast<double>(northIndex) + 0.5) * cellSpacingMeters - halfSpanMeters;
        const std::size_t baseOffset =
            static_cast<std::size_t>(domainIndex) * gpuSurfaceCellsPerDomain +
            static_cast<std::size_t>(northIndex) * gpuSurfaceDomainDimension;

        for (std::uint32_t eastIndex = 0; eastIndex < gpuSurfaceDomainDimension; ++eastIndex) {
            const double centerEastMeters = (static_cast<double>(eastIndex) + 0.5) * cellSpacingMeters - halfSpanMeters;

            double surfaceElevationAnomalyMeters = 0.0;
            double velocityEastMetersPerSecond = 0.0;
            double velocityNorthMetersPerSecond = 0.0;
            double temperatureAnomalyKelvin = 0.0;

            for (std::size_t modeIndex = 0; modeIndex < modeCount; ++modeIndex) {
                if (wavelengthsMeters[modeIndex] < minimumResolvableWavelength) {
                    continue;
                }
                const CoherentWaveMode& mode = waveModes[modeIndex];
                const double phase =
                    mode.waveVectorEastRadiansPerMeter * centerEastMeters +
                    mode.waveVectorNorthRadiansPerMeter * centerNorthMeters -
                    mode.waveSpeedMetersPerSecond * elapsedSimulationSeconds +
                    mode.phaseRadians;
                const double waveContributionMeters = mode.amplitudeMeters * std::cos(phase);
                surfaceElevationAnomalyMeters += waveContributionMeters;

                const double waveNumberMagnitude = std::sqrt(
                    mode.waveVectorEastRadiansPerMeter * mode.waveVectorEastRadiansPerMeter +
                    mode.waveVectorNorthRadiansPerMeter * mode.waveVectorNorthRadiansPerMeter
                );
                // Deep-water Airy orbital velocity u = eta * omega, independent of artificial domain reference depth.
                const double orbitalSpeed = waveContributionMeters * mode.waveSpeedMetersPerSecond;
                velocityEastMetersPerSecond += orbitalSpeed * (mode.waveVectorEastRadiansPerMeter / waveNumberMagnitude);
                velocityNorthMetersPerSecond += orbitalSpeed * (mode.waveVectorNorthRadiansPerMeter / waveNumberMagnitude);

                const double temperaturePhase =
                    mode.waveVectorEastRadiansPerMeter * centerEastMeters +
                    mode.waveVectorNorthRadiansPerMeter * centerNorthMeters -
                    mode.waveSpeedMetersPerSecond * elapsedSimulationSeconds * 0.25 +
                    mode.temperaturePhaseRadians;
                temperatureAnomalyKelvin += mode.temperatureAmplitudeKelvin * std::sin(temperaturePhase);
            }

            const double depthMeters = std::max(referenceDepthMeters * 0.25, referenceDepthMeters + surfaceElevationAnomalyMeters);
            const double temperatureKelvin = std::clamp(
                anchorSample.temperatureKelvin + temperatureAnomalyKelvin,
                planetConfiguration.minimumTemperatureKelvin,
                planetConfiguration.maximumTemperatureKelvin
            );
            const float gpuMaterialIndex =
                static_cast<float>(simulation::material::computeGpuMaterialTableIndex(livePlanetState.primaryFluidMaterial));

            allDomainStates[baseOffset + eastIndex] = GpuSurfaceCellState{
                static_cast<float>(depthMeters),
                static_cast<float>(depthMeters * velocityEastMetersPerSecond),
                static_cast<float>(depthMeters * velocityNorthMetersPerSecond),
                static_cast<float>(temperatureKelvin),
                static_cast<float>(depthMeters * temperatureKelvin),
                0.0f,
                0.0f,
                0.0f,
                0.0f,
                gpuMaterialIndex,
                0.0f,
                0.0f,
            };
        }
    });

    // Global-Local Accounting Contract: enforce exact discrete zero-mean sub-grid mass and enthalpy anomaly
    // per domain so opening, moving, or closing a local surface region never creates or destroys planetary matter.
    const double targetMeanTemperature = std::clamp(
        anchorSample.temperatureKelvin,
        planetConfiguration.minimumTemperatureKelvin,
        planetConfiguration.maximumTemperatureKelvin
    );
    for (std::uint32_t domainIndex = 0U; domainIndex < gpuSurfaceDomainCount; ++domainIndex) {
        const std::size_t domainStart = static_cast<std::size_t>(domainIndex) * gpuSurfaceCellsPerDomain;
        const double referenceDepth = static_cast<double>(gpuSurfaceDomainReferenceDepthMeters[domainIndex]);

        double depthSum = 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            depthSum += static_cast<double>(allDomainStates[domainStart + offset].fluidDepthMeters);
        }
        const double meanDepthError =
            (depthSum / static_cast<double>(gpuSurfaceCellsPerDomain)) - referenceDepth;

        double correctedDepthSum = 0.0;
        double correctedEnthalpySum = 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            GpuSurfaceCellState& cell = allDomainStates[domainStart + offset];
            const double oldDepth = std::max(static_cast<double>(cell.fluidDepthMeters), 0.05);
            const double velocityEast = static_cast<double>(cell.momentumEastMetersSquaredPerSecond) / oldDepth;
            const double velocityNorth = static_cast<double>(cell.momentumNorthMetersSquaredPerSecond) / oldDepth;
            const double correctedDepth = std::max(referenceDepth * 0.25, oldDepth - meanDepthError);
            cell.fluidDepthMeters = static_cast<float>(correctedDepth);
            cell.momentumEastMetersSquaredPerSecond = static_cast<float>(correctedDepth * velocityEast);
            cell.momentumNorthMetersSquaredPerSecond = static_cast<float>(correctedDepth * velocityNorth);
            correctedDepthSum += correctedDepth;
            correctedEnthalpySum += correctedDepth * static_cast<double>(cell.temperatureKelvin);
        }

        const double meanTemperatureError =
            (correctedDepthSum > 0.0) ? ((correctedEnthalpySum / correctedDepthSum) - targetMeanTemperature) : 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            GpuSurfaceCellState& cell = allDomainStates[domainStart + offset];
            const double correctedTemperature = std::clamp(
                static_cast<double>(cell.temperatureKelvin) - meanTemperatureError,
                planetConfiguration.minimumTemperatureKelvin,
                planetConfiguration.maximumTemperatureKelvin
            );
            cell.temperatureKelvin = static_cast<float>(correctedTemperature);
            cell.depthTemperatureProduct = cell.fluidDepthMeters * cell.temperatureKelvin;
        }
    }

    return allDomainStates;
}

} // namespace derivean::engine::gpu
