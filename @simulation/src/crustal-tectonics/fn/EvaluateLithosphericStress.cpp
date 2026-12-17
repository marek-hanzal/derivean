// Cohesive lithospheric stress and Anderson fault-regime evaluator (~264 lines): Voronoi tangent strain-rate tensor,
// depth-integrated dry Byerlee/Karato strength, Brinkman-scaled basal stress transfer, and strain-weakened faulting.
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/constant/CrustalTectonicsConstants.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStrength.hpp"
#include "crustal-tectonics/fn/ReconstructBasalVelocities.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <mutex>
#include <numbers>
#include <optional>
#include <vector>

namespace derivean::simulation::crustalTectonics {

std::expected<LithosphericStressField, std::string> evaluateLithosphericStress(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond,
    std::span<const double> cellCreepingViscositiesPascalSeconds,
    std::span<const double> columnConvectiveHeatFluxWattsPerSquareMeter,
    const CrustalTectonicsConfiguration& configuration, const PlanetaryMorphologyMemory* priorMorphologyMemory,
    core::WorkQueue* workQueue, std::span<const double> columnRadiatingSurfaceTemperaturesKelvin) {
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::uint32_t upperMantleLayer = radialLayerCount >= 2U ? (radialLayerCount - 2U) : 0U;

    if (upperMantleEdgeVelocitiesMetersPerSecond.size() != grid.edges.size() ||
        cellCreepingViscositiesPascalSeconds.size() != world::cellCount(fields) ||
        columnConvectiveHeatFluxWattsPerSquareMeter.size() != columnCount) {
        return std::unexpected("Lithospheric stress evaluation received inconsistent grid or field dimensions");
    }

    // 1. Reconstruct basal tangent velocity vectors in layer K-2 using exact Perot (2000) Voronoi duality.
    BasalVelocityReconstruction reconstructed =
        reconstructUpperMantleBasalVelocities(fields, upperMantleEdgeVelocitiesMetersPerSecond);
    auto& basalVelocities = reconstructed.basalVelocitiesMetersPerSecond;
    const auto& horizontalDivergences = reconstructed.horizontalDivergencesPerSecond;
    const auto& upperMantleRadii = reconstructed.upperMantleRadiiMeters;

    // 2. Compute discrete Gauss 2D strain-rate tensor, England & McKenzie (1982) series basal-lithosphere stress,
    // dry Kohlstedt-Byerlee brittle-ductile yield strength, and post-computation Anderson fault classification.
    const double totalPlanetMass = world::componentMassKilograms(fields.components);
    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    LithosphericStressField result{};
    result.columns.resize(columnCount);
    result.unconstrainedViscousStressPascals.assign(columnCount, 0.0);
    result.surfaceFluidMobilityFactors.assign(columnCount, 0.0);
    result.surfaceCohesionPascals.assign(columnCount, 0.0);
    result.conductiveCrustThicknessesMeters.assign(columnCount, 0.0);
    result.peakLithosphericStrengthsPascals.assign(columnCount, 0.0);
    result.surfaceSkinTemperaturesKelvin.assign(columnCount, 0.0);
    result.upperMantleViscositiesPascalSeconds.assign(columnCount, 0.0);
    result.intactYieldStressPascals.assign(columnCount, 0.0);
    result.lithosphereCreepViscositiesPascalSeconds.assign(columnCount, 0.0);
    result.basalShearThicknessesMeters.assign(columnCount, 0.0);
    result.accumulatedPlasticStrains.assign(columnCount, 0.0);

    std::atomic<std::uint32_t> firstFailedColumn{columnCount};
    std::mutex strengthErrorMutex;
    std::optional<std::string> strengthError;

    const auto evaluateStressRange = [&](std::uint32_t beginColumn, std::uint32_t endColumn) {
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            if (columnIndex >= firstFailedColumn.load(std::memory_order_relaxed)) {
                return;
            }
            const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
            const double radius = upperMantleRadii[columnIndex];
            const auto& normal = grid.cellDirections[columnIndex];
            const auto& east = grid.cellEastTangents[columnIndex];
            const auto& north = grid.cellNorthTangents[columnIndex];
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];

            double gradientEastEast = 0.0;
            double gradientEastNorth = 0.0;
            double gradientNorthEast = 0.0;
            double gradientNorthNorth = 0.0;
            const double inverseDenominator = (solidAngle > 0.0 && radius > 0.0) ? (1.0 / (solidAngle * radius)) : 0.0;

            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
                const std::int8_t edgeSign = grid.cellIncidentEdgeSigns[columnIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t neighborColumn = (edgeSign > 0) ? edge.secondCellIndex : edge.firstCellIndex;
                const auto& outwardTangent =
                    (edgeSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const core::Vector3Double transportedNeighbor =
                    core::projectOntoTangentPlane(basalVelocities[neighborColumn], normal);
                const core::Vector3Double midpointVelocity =
                    core::scaleVector(core::addVectors(basalVelocities[columnIndex], transportedNeighbor), 0.5);
                const double velocityEast = core::computeDotProduct(midpointVelocity, east);
                const double velocityNorth = core::computeDotProduct(midpointVelocity, north);
                const double tangentEast = core::computeDotProduct(outwardTangent, east);
                const double tangentNorth = core::computeDotProduct(outwardTangent, north);
                const double edgeWeight = edge.edgeArcRadians * inverseDenominator;

                gradientEastEast += edgeWeight * velocityEast * tangentEast;
                gradientEastNorth += edgeWeight * velocityEast * tangentNorth;
                gradientNorthEast += edgeWeight * velocityNorth * tangentEast;
                gradientNorthNorth += edgeWeight * velocityNorth * tangentNorth;
            }

            const double divergence = horizontalDivergences[columnIndex];
            const double meanStrainRate = 0.5 * divergence;
            const double deviatoricDifference = 0.5 * (gradientEastEast - gradientNorthNorth);
            const double offDiagonalShear = 0.5 * (gradientEastNorth + gradientNorthEast);
            const double shearStrainRate = std::hypot(deviatoricDifference, offDiagonalShear);
            const double principalExtensionAngle = 0.5 * std::atan2(2.0 * offDiagonalShear, 2.0 * deviatoricDifference);
            const double secondStrainRateInvariant =
                std::sqrt(3.0 * meanStrainRate * meanStrainRate + shearStrainRate * shearStrainRate);

            const std::uint32_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
            const std::uint32_t mantleCell = world::columnCellIndex(columnIndex, upperMantleLayer, radialLayerCount);
            const double surfaceRadius = std::max(fields.surfaceRadiusMeters[columnIndex], 1.0);
            const double surfaceGravity = gravitationalConstant * totalPlanetMass / (surfaceRadius * surfaceRadius);

            const double columnSkinTemperature = columnIndex < columnRadiatingSurfaceTemperaturesKelvin.size()
                                                     ? columnRadiatingSurfaceTemperaturesKelvin[columnIndex]
                                                     : 0.0;
            auto strengthResult =
                evaluateLithosphericStrengthProfile(fields, states, laws, columnIndex, surfaceCell, mantleCell,
                                                    surfaceGravity, secondStrainRateInvariant, columnSkinTemperature);
            if (!strengthResult) {
                const std::lock_guard lock{strengthErrorMutex};
                if (columnIndex < firstFailedColumn.load(std::memory_order_relaxed)) {
                    firstFailedColumn.store(columnIndex, std::memory_order_relaxed);
                    strengthError = std::move(strengthResult.error());
                }
                return;
            }

            // Series basal-to-lithosphere traction coupling (England & McKenzie 1982) using the convective
            // half-wavelength L_half = 0.5 * D, single-sided thermal boundary-layer shear thickness delta_BL = D *
            // (Ra_crit / Ra)^(1/3) (Turcotte & Schubert 2014 Ch. 6), and depth-integrated conductive lid viscosity so a
            // chilled solid crust carries basal traction instead of short-circuiting through hot sub-crustal bulk cell
            // temperature.
            const double surfaceCellViscosity = std::max(cellCreepingViscositiesPascalSeconds[surfaceCell], 1.0);
            const double solidLidViscosity =
                std::max(surfaceCellViscosity, strengthResult->depthAveragedCreepViscosityPascalSeconds);
            const double solidCoherence = std::clamp(1.0 - strengthResult->fluidMobilityFactor, 0.0, 1.0);
            const double lithosphereViscosity = solidLidViscosity > surfaceCellViscosity
                                                    ? std::exp((1.0 - solidCoherence) * std::log(surfaceCellViscosity) +
                                                               solidCoherence * std::log(solidLidViscosity))
                                                    : surfaceCellViscosity;
            const double mantleViscosity = cellCreepingViscositiesPascalSeconds[mantleCell];
            // Resolve true per-column silicate mantle thickness excluding metallic core shells, and evaluate
            // EOS thermal expansion, diffusivity, and actual mantle-to-skin temperature contrast.
            double silicateMantleBaseRadiusMeters = fields.coreInnerRadiusMeters;
            for (std::uint32_t layer = 0U; layer < radialLayerCount; ++layer) {
                const std::uint32_t layerCell = world::columnCellIndex(columnIndex, layer, radialLayerCount);
                double layerVolume = 0.0;
                double metallicVolume = 0.0;
                for (const auto& phase : states[layerCell].components) {
                    const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
                    if (!(speciesVolume > 0.0)) {
                        continue;
                    }
                    layerVolume += speciesVolume;
                    const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                    if (equation != nullptr &&
                        equation->conservedChemicalFamily == thermodynamics::metallicChemicalFamily) {
                        metallicVolume += speciesVolume;
                    }
                }
                if (layerVolume > 0.0 && metallicVolume < 0.5 * layerVolume) {
                    silicateMantleBaseRadiusMeters = fields.innerRadiusMeters[layerCell];
                    break;
                }
            }
            const double mantleDepthMeters = std::max(surfaceRadius - silicateMantleBaseRadiusMeters, 1.0);
            double mantleVolumeSum = 0.0;
            double mantleMassSum = 0.0;
            double weightedThermalExpansion = 0.0;
            double weightedThermalConductivity = 0.0;
            double weightedSpecificHeat = 0.0;
            for (const auto& phase : states[mantleCell].components) {
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                if (equation == nullptr) {
                    continue;
                }
                const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
                const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
                if (speciesVolume > 0.0) {
                    mantleVolumeSum += speciesVolume;
                    weightedThermalExpansion += speciesVolume * equation->thermalExpansionCoefficientPerKelvin;
                    weightedThermalConductivity += speciesVolume * equation->thermalConductivityWattsPerMeterKelvin;
                }
                if (speciesMass > 0.0) {
                    mantleMassSum += speciesMass;
                    weightedSpecificHeat += speciesMass * equation->specificHeatCapacityJoulesPerKilogramKelvin;
                }
            }
            const double mantleThermalExpansion =
                mantleVolumeSum > 0.0 ? std::max(weightedThermalExpansion / mantleVolumeSum, 1.0e-7) : 3.0e-5;
            const double mantleThermalConductivity =
                mantleVolumeSum > 0.0 ? std::max(weightedThermalConductivity / mantleVolumeSum, 1.0e-3) : 4.0;
            const double mantleSpecificHeat =
                mantleMassSum > 0.0 ? std::max(weightedSpecificHeat / mantleMassSum, 100.0) : 1200.0;
            const double mantleThermalDiffusivity =
                std::max(mantleThermalConductivity /
                             std::max(states[mantleCell].densityKilogramsPerCubicMeter * mantleSpecificHeat, 1.0),
                         1.0e-9);
            const double mantleTemperatureContrastKelvin = std::max(
                states[mantleCell].temperatureKelvin - strengthResult->estimatedSurfaceSkinTemperatureKelvin, 1.0);
            const double brinkmanHalfWavelengthMeters =
                configuration.convectionConfiguration.enableHorizontalViscousShearCoupling
                    ? (2.75 * std::max(configuration.convectionConfiguration.viscousShearCouplingLengthFraction, 0.0) *
                       surfaceRadius)
                    : 0.0;
            // Integrate mantle basal shear traction across the coherent convective half-wavelength: classical
            // 0.5 * D cells without Brinkman coupling, widening to the Brinkman cutoff half-wavelength pi * L_visc
            // when horizontal viscous-shear coupling organizes flow into l = 1..3 cells (Zhong et al. 2000; Turcotte &
            // Schubert 2014).
            const double convectiveHalfWavelengthMeters =
                std::max(0.5 * mantleDepthMeters, brinkmanHalfWavelengthMeters);
            const double lithosphereThicknessMeters =
                std::max(fields.outerRadiusMeters[surfaceCell] - fields.innerRadiusMeters[surfaceCell], 1.0);
            const double mantleLayerThicknessMeters =
                std::max(fields.outerRadiusMeters[mantleCell] - fields.innerRadiusMeters[mantleCell], 1.0);
            constexpr double freeSlipCriticalRayleighNumber = 657.5113644795163; // 27 * pi^4 / 4 (Rayleigh 1916)
            const double asthenosphereRayleigh =
                (states[mantleCell].densityKilogramsPerCubicMeter * surfaceGravity * mantleThermalExpansion *
                 mantleTemperatureContrastKelvin * mantleDepthMeters * mantleDepthMeters * mantleDepthMeters) /
                std::max(mantleThermalDiffusivity * mantleViscosity, 1.0);
            const double basalShearThicknessMeters =
                asthenosphereRayleigh > freeSlipCriticalRayleighNumber
                    ? std::clamp(mantleDepthMeters * std::cbrt(freeSlipCriticalRayleighNumber / asthenosphereRayleigh),
                                 1.0e3, mantleLayerThicknessMeters)
                    : mantleLayerThicknessMeters;
            const double basalTransferViscosity =
                mantleViscosity * ((convectiveHalfWavelengthMeters * convectiveHalfWavelengthMeters) /
                                   (lithosphereThicknessMeters * basalShearThicknessMeters));
            const double effectiveTransferViscosity = (lithosphereViscosity > 0.0 && basalTransferViscosity > 0.0)
                                                          ? ((lithosphereViscosity * basalTransferViscosity) /
                                                             (lithosphereViscosity + basalTransferViscosity))
                                                          : 0.0;
            const double unconstrainedStress = 2.0 * effectiveTransferViscosity * secondStrainRateInvariant;

            // Accumulated brittle plastic strain weakens mature fault sutures up to ~40% (Lavier et al. 2000; Tackley
            // 2000).
            const double accumulatedStrain =
                (priorMorphologyMemory != nullptr && columnIndex < priorMorphologyMemory->columns.size())
                    ? (solidCoherence *
                       std::max(0.0, priorMorphologyMemory->columns[columnIndex].accumulatedPlasticStrain))
                    : 0.0;
            const double weakeningFraction =
                defaultMaximumPlasticWeakeningFraction *
                (1.0 - std::exp(-accumulatedStrain / defaultPlasticStrainWeakeningReference));
            const double yieldStress = strengthResult->intactYieldStressPascals * (1.0 - weakeningFraction);
            const double peakStrength = strengthResult->peakLithosphericStrengthPascals * (1.0 - weakeningFraction);

            const AndersonFaultClassification fault = classifyAndersonFault(
                divergence, shearStrainRate, principalExtensionAngle, east, north, strengthResult->frictionCoefficient,
                unconstrainedStress, yieldStress, strengthResult->isMolten,
                configuration.minimumTectonicStrainRatePerSecond, configuration.andersonDivergenceToShearRatio);

            result.unconstrainedViscousStressPascals[columnIndex] = unconstrainedStress;
            result.surfaceFluidMobilityFactors[columnIndex] = strengthResult->fluidMobilityFactor;
            result.surfaceCohesionPascals[columnIndex] = strengthResult->cohesionPascals;
            result.conductiveCrustThicknessesMeters[columnIndex] = strengthResult->conductiveCrustThicknessMeters;
            result.peakLithosphericStrengthsPascals[columnIndex] = peakStrength;
            result.surfaceSkinTemperaturesKelvin[columnIndex] = strengthResult->estimatedSurfaceSkinTemperatureKelvin;
            result.upperMantleViscositiesPascalSeconds[columnIndex] = mantleViscosity;
            result.intactYieldStressPascals[columnIndex] = strengthResult->intactYieldStressPascals;
            result.lithosphereCreepViscositiesPascalSeconds[columnIndex] = lithosphereViscosity;
            result.basalShearThicknessesMeters[columnIndex] = basalShearThicknessMeters;
            result.accumulatedPlasticStrains[columnIndex] = accumulatedStrain;
            result.columns[columnIndex] = TectonicColumnDiagnostics{
                .faultRegime = fault.faultRegime,
                .faultDipRadians = fault.faultDipRadians,
                .faultStrikeDirectionUnit = fault.faultStrikeDirectionUnit,
                .horizontalDivergencePerSecond = divergence,
                .shearStrainRatePerSecond = shearStrainRate,
                .deviatoricStressPascals = unconstrainedStress,
                .yieldStressPascals = yieldStress,
                .brittleDuctileTransitionDepthMeters = strengthResult->brittleDuctileTransitionDepthMeters,
                .volcanicEruptionRateMetersPerSecond = 0.0,
                .convectiveHeatFluxWattsPerSquareMeter = columnConvectiveHeatFluxWattsPerSquareMeter[columnIndex],
            };
        }
    };

    constexpr std::uint32_t stressChunkSize = 256U;
    if (workQueue != nullptr && columnCount >= 2U * stressChunkSize) {
        const std::size_t chunkCount = (static_cast<std::size_t>(columnCount) + stressChunkSize - 1U) / stressChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * stressChunkSize);
            const std::uint32_t endColumn =
                static_cast<std::uint32_t>(std::min<std::size_t>(beginColumn + stressChunkSize, columnCount));
            evaluateStressRange(beginColumn, endColumn);
        });
    } else {
        evaluateStressRange(0U, columnCount);
    }
    if (strengthError) {
        return std::unexpected(std::move(*strengthError));
    }
    for (const auto& column : result.columns) {
        if (column.faultRegime != FaultRegime::none) {
            ++result.activeFaultColumnCount;
            if (column.faultRegime == FaultRegime::thrust) {
                ++result.activeThrustFaultColumnCount;
            } else if (column.faultRegime == FaultRegime::normal) {
                ++result.activeNormalFaultColumnCount;
            } else if (column.faultRegime == FaultRegime::strikeSlip) {
                ++result.activeStrikeSlipFaultColumnCount;
            }
        }
    }

    result.basalVelocitiesMetersPerSecond = std::move(basalVelocities);
    return result;
}

} // namespace derivean::simulation::crustalTectonics
