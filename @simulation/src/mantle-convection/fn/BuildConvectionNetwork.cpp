// Cohesive mantle convection face-network builder (473 lines): evaluates parallel radial and lateral Voronoi
// face buoyancy/conductance profiles, exact EOS adiabatic pressure integrals, isolated core/mantle Rayleigh
// permeability scales, Brinkman-Stokes shear filtering, and canonical deterministic face assembly.
#include "mantle-convection/fn/BuildConvectionNetwork.hpp"

#include "mantle-convection/constant/MantleConvectionConstants.hpp"
#include "mantle-convection/fn/ApplyHorizontalViscousShearFilter.hpp"
#include "mantle-convection/fn/ColumnPressurePreconditioner.hpp"
#include "mantle-convection/fn/EvaluateConvectionBuoyancy.hpp"
#include "mantle-convection/fn/EvaluateStratificationDamping.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <utility>
#include <vector>

namespace derivean::simulation::mantleConvection {
namespace {

// Series Darcy/Stokes mobility M ~ 1/eta across two half-cells of thicknesses (h_1, h_2) requires harmonic
// averaging of mobility, which is distance-weighted ARITHMETIC averaging of viscosity:
//   eta_face = (h_1 * eta_1 + h_2 * eta_2) / (h_1 + h_2).
// Matching EvaluateSettlingInterface.cpp prevents a 10^7x LAB/CMB viscosity leak across stiff/soft boundaries.
[[nodiscard]] double computeSeriesFaceViscosityPascalSeconds(double firstViscosityPascalSeconds,
                                                             double secondViscosityPascalSeconds,
                                                             double firstHalfDistanceMeters,
                                                             double secondHalfDistanceMeters) noexcept {
    if (!(firstViscosityPascalSeconds > 0.0) || !(secondViscosityPascalSeconds > 0.0)) {
        return 0.0;
    }
    const double totalDistanceMeters = firstHalfDistanceMeters + secondHalfDistanceMeters;
    if (!(totalDistanceMeters > 0.0)) {
        return 0.5 * (firstViscosityPascalSeconds + secondViscosityPascalSeconds);
    }
    return (firstHalfDistanceMeters * firstViscosityPascalSeconds +
            secondHalfDistanceMeters * secondViscosityPascalSeconds) /
           totalDistanceMeters;
}

} // namespace

std::expected<ConvectionNetwork, std::string> buildConvectionNetwork(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const MantleConvectionConfiguration& configuration,
    core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U ||
        totalCells != world::totalColumnCellCount(fields.grid->totalCellCount, fields.radialLayerCount) ||
        states.size() != totalCells) {
        return std::unexpected("Convection network requires consistent Voronoi column material fields and states");
    }

    ConvectionNetwork network{};
    network.cellCount = totalCells;
    network.subdivisionLevel = fields.grid->subdivisionLevel;
    network.columnCount = fields.grid->totalCellCount;
    network.radialLayerCount = fields.radialLayerCount;
    if (auto populated = populateCellBuoyancyAndRheology(fields, states, laws, configuration, network, workQueue);
        !populated) {
        return std::unexpected(std::move(populated.error()));
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::uint32_t upperMantleLayer = radialLayerCount >= 2U ? (radialLayerCount - 2U) : 0U;

    world::CompensatedSum weightedSurfaceRadiusSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        world::accumulate(weightedSurfaceRadiusSum, solidAngle * fields.surfaceRadiusMeters[columnIndex]);
        world::accumulate(solidAngleSum, solidAngle);
    }
    const double meanSurfaceRadius = world::combined(solidAngleSum) > 0.0
                                         ? (world::combined(weightedSurfaceRadiusSum) / world::combined(solidAngleSum))
                                         : grid.planetRadiusMeters;

    const auto thermalProfiles = computeCellThermalTransportProfiles(states, laws, workQueue);
    const auto& cellThermalExpansions = thermalProfiles.thermalExpansionsPerKelvin;
    const SilicateMantleDepthProfile mantleProfile =
        computeSilicateMantleDepthProfile(fields, states, laws, network, thermalProfiles, meanSurfaceRadius);
    network.mantleBaseLayerIndex = mantleProfile.mantleBaseLayerIndex;
    network.coreMantleBoundaryRadiusMeters = mantleProfile.coreMantleBoundaryRadiusMeters;
    network.silicateMantleThicknessMeters = mantleProfile.silicateMantleThicknessMeters;
    network.mantleRayleighNumber = mantleProfile.globalMantleRayleighNumber;
    network.coreRayleighNumber = mantleProfile.coreRayleighNumber;
    network.characteristicLengthMeters =
        configuration.convectiveLengthFraction * mantleProfile.silicateMantleThicknessMeters;
    network.globalPermeabilityScaleSquareMeters = computeGlobalMantlePermeabilityScaleSquareMeters(
        network.characteristicLengthMeters, mantleProfile.silicateMantleThicknessMeters,
        mantleProfile.globalMantleRayleighNumber, configuration.stokesDragCoefficient);
    const double coreThicknessMeters = std::max(mantleProfile.coreMantleBoundaryRadiusMeters, 1.0);
    const double coreCharacteristicLengthMeters = configuration.convectiveLengthFraction * coreThicknessMeters;
    network.corePermeabilityScaleSquareMeters = computeGlobalMantlePermeabilityScaleSquareMeters(
        coreCharacteristicLengthMeters, coreThicknessMeters, mantleProfile.coreRayleighNumber,
        configuration.stokesDragCoefficient);
    const double globalPermeabilityScale = network.globalPermeabilityScaleSquareMeters;
    const double corePermeabilityScale = network.corePermeabilityScaleSquareMeters;

    network.cellInitialSpecificEnergyJoulesPerKilogram.assign(totalCells, 0.0);
    network.cellInitialTemperatureKelvin.assign(totalCells, 0.0);
    network.cellEffectiveSpecificHeatCapacityJoulesPerKilogramKelvin.assign(totalCells, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double cellMass = world::cellMassKilograms(fields, cellIndex);
        const double cellTemperature = states[cellIndex].temperatureKelvin;
        const double cellPressure = std::max(0.0, states[cellIndex].pressurePascals);
        if (!(cellMass > 0.0) || !(cellTemperature > 0.0)) {
            continue;
        }
        double effectiveHeatCapacityMassSum = 0.0;
        double componentMassSum = 0.0;
        for (const auto& phase : states[cellIndex].components) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
            const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
            if (equation == nullptr || !(speciesMass > 0.0)) {
                continue;
            }
            double speciesEffectiveHeatCapacity = equation->specificHeatCapacityJoulesPerKilogramKelvin;
            const auto [solidusKelvin, liquidusKelvin] =
                thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, cellPressure);
            if (cellTemperature > solidusKelvin && cellTemperature < liquidusKelvin && liquidusKelvin > solidusKelvin &&
                equation->latentHeatOfFusionJoulesPerKilogram > 0.0) {
                speciesEffectiveHeatCapacity +=
                    equation->latentHeatOfFusionJoulesPerKilogram / (liquidusKelvin - solidusKelvin);
            }
            effectiveHeatCapacityMassSum += speciesMass * speciesEffectiveHeatCapacity;
            componentMassSum += speciesMass;
        }
        if (componentMassSum > 0.0 && effectiveHeatCapacityMassSum > 0.0) {
            network.cellInitialSpecificEnergyJoulesPerKilogram[cellIndex] =
                fields.internalEnergyJoules[cellIndex] / cellMass;
            network.cellInitialTemperatureKelvin[cellIndex] = cellTemperature;
            network.cellEffectiveSpecificHeatCapacityJoulesPerKilogramKelvin[cellIndex] =
                effectiveHeatCapacityMassSum / componentMassSum;
        }
    }
    network.upperMantleCellVolumesCubicMeters.assign(columnCount, 0.0);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t upperCell = world::columnCellIndex(columnIndex, upperMantleLayer, radialLayerCount);
        network.upperMantleCellVolumesCubicMeters[columnIndex] = std::max(fields.volumeCubicMeters[upperCell], 0.0);
    }

    std::vector<double> centroidRadiiMeters(totalCells, 0.0);
    if (workQueue != nullptr && totalCells >= 8192U) {
        constexpr std::size_t centroidChunkSize = 4096U;
        const std::size_t chunkCount = (totalCells + centroidChunkSize - 1U) / centroidChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = std::max<std::size_t>(1U, chunkIndex * centroidChunkSize);
            const std::size_t end = std::min((chunkIndex + 1U) * centroidChunkSize, totalCells);
            for (std::size_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                centroidRadiiMeters[cellIndex] = world::columnCellCentroidRadiusMeters(
                    fields.innerRadiusMeters[cellIndex], fields.outerRadiusMeters[cellIndex]);
            }
        });
    } else {
        for (std::size_t cellIndex = 1U; cellIndex < totalCells; ++cellIndex) {
            centroidRadiiMeters[cellIndex] = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[cellIndex],
                                                                                   fields.outerRadiusMeters[cellIndex]);
        }
    }

    if (auto filtered = applyHorizontalViscousShearFilter(fields, states, laws, centroidRadiiMeters, meanSurfaceRadius,
                                                          configuration, network, workQueue);
        !filtered) {
        return std::unexpected(std::move(filtered.error()));
    }
    network.upperMantleDynamicPressurePascals.assign(columnCount, 0.0);

    network.upperMantleLateralFaceByVoronoiEdge.assign(grid.edges.size(), invalidVoronoiEdgeIndex);
    network.upperMantleBottomRadialFaceByColumn.assign(columnCount, invalidVoronoiEdgeIndex);

    const auto shellReferenceDensity = [&](std::uint32_t cellIndex) noexcept -> double {
        if (cellIndex == 0U) {
            return states[0].densityKilogramsPerCubicMeter;
        }
        return network.shellMeanDensitiesKilogramsPerCubicMeter[fields.layerIndexByCell[cellIndex]];
    };

    const auto evaluateCellAdiabaticIntegral = [&](std::uint32_t cellIndex, double lowerPressurePascals,
                                                   double upperPressurePascals) noexcept -> double {
        double massSum = 0.0;
        double integralSum = 0.0;
        for (const auto& phase : states[cellIndex].components) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
            const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
            if (equation == nullptr || !(speciesMass > 0.0)) {
                continue;
            }
            const double deltaPressureIntegral =
                thermodynamics::thermalExpansionPressureIntegralPascals(*equation, lowerPressurePascals) -
                thermodynamics::thermalExpansionPressureIntegralPascals(*equation, upperPressurePascals);
            massSum += speciesMass;
            integralSum +=
                speciesMass *
                (equation->thermalExpansionCoefficientPerKelvin / equation->referenceDensityKilogramsPerCubicMeter) *
                deltaPressureIntegral;
        }
        return massSum > 0.0 ? (integralSum / massSum) : 0.0;
    };

    const auto buildRadialFace = [&](std::uint32_t lowerCell, std::uint32_t upperCell, std::uint32_t upperLayer,
                                     double faceArea, double centerDistance, double lowerHalfDistance,
                                     double upperHalfDistance, std::vector<ConvectionFace>& outFaces) noexcept {
        if (!(faceArea > 0.0) || !(centerDistance > 0.0)) {
            return;
        }
        const double faceViscosity = computeSeriesFaceViscosityPascalSeconds(
            network.cellCreepingViscositiesPascalSeconds[lowerCell],
            network.cellCreepingViscositiesPascalSeconds[upperCell], lowerHalfDistance, upperHalfDistance);
        if (!(faceViscosity > 0.0)) {
            return;
        }
        const double referenceDensity = 0.5 * (shellReferenceDensity(lowerCell) + shellReferenceDensity(upperCell));
        if (!(referenceDensity > 0.0)) {
            return;
        }
        const double stratificationDamping =
            computeRadialStratificationDampingFactor(fields, states, laws, lowerCell, upperCell, configuration);
        const double faceGravity = 0.5 * (network.cellGravityMetersPerSecondSquared[lowerCell] +
                                          network.cellGravityMetersPerSecondSquared[upperCell]);
        const double faceExpansion = 0.5 * (cellThermalExpansions[lowerCell] + cellThermalExpansions[upperCell]);
        // Isolate silicate-mantle Ra_mantle permeability from metallic core cells.
        const bool lowerIsSilicateMantle =
            lowerCell > 0U && fields.layerIndexByCell[lowerCell] >= network.mantleBaseLayerIndex;
        const bool upperIsSilicateMantle = upperLayer >= network.mantleBaseLayerIndex;
        double facePermeabilityScale = globalPermeabilityScale;
        if (!lowerIsSilicateMantle && !upperIsSilicateMantle) {
            facePermeabilityScale = corePermeabilityScale;
        } else if (lowerIsSilicateMantle != upperIsSilicateMantle) {
            facePermeabilityScale = std::min(corePermeabilityScale, globalPermeabilityScale);
        }
        const double mobility = stratificationDamping * (facePermeabilityScale / faceViscosity);
        const double faceBuoyancy = 0.5 * (network.cellRadialBuoyancyNewtonsPerCubicMeter[lowerCell] +
                                           network.cellRadialBuoyancyNewtonsPerCubicMeter[upperCell]);
        const double conductance = referenceDensity * faceArea * (mobility / centerDistance);
        // Exact Anderson-Gruneisen EOS pressure integral integral(P_upper -> P_lower) (alpha_0 / rho_0) * c(P)^2 dP
        // [J/(kg*K)] matching Isentrope.cpp identically so an isentropic mantle is neutrally stable under advection.
        const double lowerShellPressure = (lowerCell == 0U)
                                              ? std::max(0.0, states[0].pressurePascals)
                                              : network.shellMeanPressuresPascals[fields.layerIndexByCell[lowerCell]];
        const double upperShellPressure = network.shellMeanPressuresPascals[upperLayer];
        double adiabaticCoefficient = faceExpansion * faceGravity * centerDistance;
        if (lowerShellPressure > upperShellPressure) {
            const double exactFaceIntegral =
                0.5 * (evaluateCellAdiabaticIntegral(lowerCell, lowerShellPressure, upperShellPressure) +
                       evaluateCellAdiabaticIntegral(upperCell, lowerShellPressure, upperShellPressure));
            if (std::isfinite(exactFaceIntegral) && exactFaceIntegral > 0.0) {
                adiabaticCoefficient = exactFaceIntegral;
            }
        }
        outFaces.push_back(ConvectionFace{
            .firstCellIndex = lowerCell,
            .secondCellIndex = upperCell,
            .layerIndex = upperLayer,
            .voronoiEdgeIndex = invalidVoronoiEdgeIndex,
            .isRadialFace = true,
            .faceAreaSquareMeters = faceArea,
            .centerDistanceMeters = centerDistance,
            .referenceDensityKilogramsPerCubicMeter = referenceDensity,
            .faceViscosityPascalSeconds = faceViscosity,
            .mobilityMetersSquaredPerPascalSecond = mobility,
            .pressureConductanceKilogramsPerPascalSecond = conductance,
            .adiabaticWorkCoefficientJoulesPerKilogramKelvin = adiabaticCoefficient,
            .preliminaryVelocityMetersPerSecond = mobility * faceBuoyancy,
        });
    };

    constexpr std::uint32_t columnChunkSize = 512U;
    constexpr std::uint32_t edgeChunkSize = 1024U;
    const std::size_t columnChunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(columnCount) + columnChunkSize - 1U) / columnChunkSize);
    const std::size_t edgeCount = grid.edges.size();
    const std::size_t edgeChunkCount =
        edgeCount > 0U ? std::max<std::size_t>(1U, (edgeCount + edgeChunkSize - 1U) / edgeChunkSize) : 0U;

    std::vector<std::vector<ConvectionFace>> coreChunks(columnChunkCount);
    std::vector<std::vector<ConvectionFace>> radialChunks(columnChunkCount);
    std::vector<std::vector<ConvectionFace>> lateralChunks(edgeChunkCount);
    const double coreRadiusMeters = fields.coreInnerRadiusMeters;

    const auto evaluateColumnChunk = [&](std::size_t chunkIndex) {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * columnChunkSize);
        const std::uint32_t endColumn =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginColumn + columnChunkSize, columnCount));
        auto& coreOut = coreChunks[chunkIndex];
        auto& radialOut = radialChunks[chunkIndex];
        coreOut.reserve(endColumn - beginColumn);
        radialOut.reserve(static_cast<std::size_t>(endColumn - beginColumn) *
                          (radialLayerCount > 1U ? (radialLayerCount - 1U) : 0U));
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
            const std::uint32_t innerCell = world::columnCellIndex(columnIndex, 0U, radialLayerCount);
            const double coreArea = world::radialFaceAreaSquareMeters(solidAngle, coreRadiusMeters);
            const double coreCentroidRadius = world::columnCellCentroidRadiusMeters(0.0, coreRadiusMeters);
            const double coreHalfDistance = std::max(coreRadiusMeters - coreCentroidRadius, 0.0);
            const double innerHalfDistance = std::max(centroidRadiiMeters[innerCell] - coreRadiusMeters, 0.0);
            const double coreDistance = std::max(centroidRadiiMeters[innerCell] - coreCentroidRadius,
                                                 0.5 * (fields.outerRadiusMeters[innerCell] - coreRadiusMeters));
            buildRadialFace(0U, innerCell, 0U, coreArea, coreDistance, coreHalfDistance, innerHalfDistance, coreOut);
            for (std::uint32_t layerIndex = 0U; layerIndex + 1U < radialLayerCount; ++layerIndex) {
                const std::uint32_t lowerCell = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
                const std::uint32_t upperCell = world::columnCellIndex(columnIndex, layerIndex + 1U, radialLayerCount);
                const double faceRadius = fields.outerRadiusMeters[lowerCell];
                const double faceArea = world::radialFaceAreaSquareMeters(solidAngle, faceRadius);
                const double lowerHalfDistance = std::max(faceRadius - centroidRadiiMeters[lowerCell], 0.0);
                const double upperHalfDistance = std::max(centroidRadiiMeters[upperCell] - faceRadius, 0.0);
                const double centerDistance = centroidRadiiMeters[upperCell] - centroidRadiiMeters[lowerCell];
                buildRadialFace(lowerCell, upperCell, layerIndex + 1U, faceArea, centerDistance, lowerHalfDistance,
                                upperHalfDistance, radialOut);
            }
        }
    };

    const auto evaluateEdgeChunk = [&](std::size_t chunkIndex) {
        const std::size_t beginEdge = chunkIndex * edgeChunkSize;
        const std::size_t endEdge = std::min(beginEdge + edgeChunkSize, edgeCount);
        auto& lateralOut = lateralChunks[chunkIndex];
        lateralOut.reserve((endEdge - beginEdge) * radialLayerCount);
        for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const double centerArcRadians =
                edge.centerArcRadians > 0.0
                    ? edge.centerArcRadians
                    : std::acos(std::clamp(core::computeDotProduct(grid.cellDirections[edge.firstCellIndex],
                                                                   grid.cellDirections[edge.secondCellIndex]),
                                           -1.0, 1.0));
            for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
                const std::uint32_t firstCell =
                    world::columnCellIndex(edge.firstCellIndex, layerIndex, radialLayerCount);
                const std::uint32_t secondCell =
                    world::columnCellIndex(edge.secondCellIndex, layerIndex, radialLayerCount);
                const double faceArea = world::lateralFaceAreaSquareMeters(
                    edge.edgeArcRadians, fields.innerRadiusMeters[firstCell], fields.outerRadiusMeters[firstCell],
                    fields.innerRadiusMeters[secondCell], fields.outerRadiusMeters[secondCell]);
                if (!(faceArea > 0.0)) {
                    continue;
                }
                const double midpointRadius = 0.5 * (centroidRadiiMeters[firstCell] + centroidRadiiMeters[secondCell]);
                const double centerDistance = midpointRadius * centerArcRadians;
                const double faceViscosity =
                    computeSeriesFaceViscosityPascalSeconds(network.cellCreepingViscositiesPascalSeconds[firstCell],
                                                            network.cellCreepingViscositiesPascalSeconds[secondCell],
                                                            0.5 * centerDistance, 0.5 * centerDistance);
                const double referenceDensity = network.shellMeanDensitiesKilogramsPerCubicMeter[layerIndex];
                if (!(centerDistance > 0.0) || !(faceViscosity > 0.0) || !(referenceDensity > 0.0)) {
                    continue;
                }
                const double layerPermeabilityScale =
                    (layerIndex >= network.mantleBaseLayerIndex) ? globalPermeabilityScale : corePermeabilityScale;
                const double mobility = layerPermeabilityScale / faceViscosity;
                const double conductance = referenceDensity * faceArea * (mobility / centerDistance);
                lateralOut.push_back(ConvectionFace{
                    .firstCellIndex = firstCell,
                    .secondCellIndex = secondCell,
                    .layerIndex = layerIndex,
                    .voronoiEdgeIndex = static_cast<std::uint32_t>(edgeIndex),
                    .isRadialFace = false,
                    .faceAreaSquareMeters = faceArea,
                    .centerDistanceMeters = centerDistance,
                    .referenceDensityKilogramsPerCubicMeter = referenceDensity,
                    .faceViscosityPascalSeconds = faceViscosity,
                    .mobilityMetersSquaredPerPascalSecond = mobility,
                    .pressureConductanceKilogramsPerPascalSecond = conductance,
                    .adiabaticWorkCoefficientJoulesPerKilogramKelvin = 0.0,
                    .preliminaryVelocityMetersPerSecond = 0.0,
                });
            }
        }
    };

    const std::size_t totalBuildTasks = columnChunkCount + edgeChunkCount;
    if (workQueue != nullptr && totalBuildTasks >= 2U) {
        workQueue->runBatch(totalBuildTasks, [&](std::size_t taskIndex) {
            if (taskIndex < columnChunkCount) {
                evaluateColumnChunk(taskIndex);
            } else {
                evaluateEdgeChunk(taskIndex - columnChunkCount);
            }
        });
    } else {
        for (std::size_t index = 0U; index < columnChunkCount; ++index) {
            evaluateColumnChunk(index);
        }
        for (std::size_t index = 0U; index < edgeChunkCount; ++index) {
            evaluateEdgeChunk(index);
        }
    }

    // Assemble network.faces in exact canonical order (core -> radial -> lateral) and populate upper-mantle indices.
    std::vector<std::size_t> coreOffsets(columnChunkCount + 1U, 0U);
    for (std::size_t index = 0U; index < columnChunkCount; ++index) {
        coreOffsets[index + 1U] = coreOffsets[index] + coreChunks[index].size();
    }
    std::vector<std::size_t> radialOffsets(columnChunkCount + 1U, coreOffsets.back());
    for (std::size_t index = 0U; index < columnChunkCount; ++index) {
        radialOffsets[index + 1U] = radialOffsets[index] + radialChunks[index].size();
    }
    std::vector<std::size_t> lateralOffsets(edgeChunkCount + 1U, radialOffsets.back());
    for (std::size_t index = 0U; index < edgeChunkCount; ++index) {
        lateralOffsets[index + 1U] = lateralOffsets[index] + lateralChunks[index].size();
    }

    network.faces.resize(lateralOffsets.back());
    const auto copyFaceChunk = [&](std::size_t taskIndex) noexcept {
        if (taskIndex < columnChunkCount) {
            const auto& coreSource = coreChunks[taskIndex];
            if (!coreSource.empty()) {
                const std::size_t destination = coreOffsets[taskIndex];
                std::memcpy(network.faces.data() + destination, coreSource.data(),
                            coreSource.size() * sizeof(ConvectionFace));
                if (0U == upperMantleLayer) {
                    for (std::size_t local = 0U; local < coreSource.size(); ++local) {
                        const std::uint32_t columnIndex = fields.columnIndexByCell[coreSource[local].secondCellIndex];
                        if (columnIndex < columnCount) {
                            network.upperMantleBottomRadialFaceByColumn[columnIndex] =
                                static_cast<std::uint32_t>(destination + local);
                        }
                    }
                }
            }
            const auto& radialSource = radialChunks[taskIndex];
            if (!radialSource.empty()) {
                const std::size_t destination = radialOffsets[taskIndex];
                std::memcpy(network.faces.data() + destination, radialSource.data(),
                            radialSource.size() * sizeof(ConvectionFace));
                for (std::size_t local = 0U; local < radialSource.size(); ++local) {
                    if (radialSource[local].layerIndex == upperMantleLayer) {
                        const std::uint32_t columnIndex = fields.columnIndexByCell[radialSource[local].secondCellIndex];
                        if (columnIndex < columnCount) {
                            network.upperMantleBottomRadialFaceByColumn[columnIndex] =
                                static_cast<std::uint32_t>(destination + local);
                        }
                    }
                }
            }
        } else {
            const std::size_t edgeChunk = taskIndex - columnChunkCount;
            const auto& lateralSource = lateralChunks[edgeChunk];
            if (!lateralSource.empty()) {
                const std::size_t destination = lateralOffsets[edgeChunk];
                std::memcpy(network.faces.data() + destination, lateralSource.data(),
                            lateralSource.size() * sizeof(ConvectionFace));
                for (std::size_t local = 0U; local < lateralSource.size(); ++local) {
                    if (lateralSource[local].layerIndex == upperMantleLayer) {
                        network.upperMantleLateralFaceByVoronoiEdge[lateralSource[local].voronoiEdgeIndex] =
                            static_cast<std::uint32_t>(destination + local);
                    }
                }
            }
        }
    };
    if (workQueue != nullptr && totalBuildTasks >= 2U) {
        workQueue->runBatch(totalBuildTasks, copyFaceChunk);
    } else {
        for (std::size_t index = 0U; index < totalBuildTasks; ++index) {
            copyFaceChunk(index);
        }
    }

    assemblePressureProjectionOperator(network, configuration.pressureGaugeRegularization, workQueue);
    return network;
}

} // namespace derivean::simulation::mantleConvection
