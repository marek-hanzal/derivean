// Cohesive magma-ocean turbulent convective transport evaluator (~375 lines): assembles radial column interfaces,
// Solomatov (2000) / Priestley (1959) Ra^(1/3) heat-transfer coefficients, chemical-stratification damping,
// percolation rheology attenuation, and smooth Jacobian derivatives for the exact non-symmetric thermal solver.
#include "thermal-evolution/fn/EvaluateMagmaOceanTransport.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermal-evolution/constant/ThermalEvolutionConstants.hpp"
#include "thermodynamics/fn/AdiabaticPressureIntegral.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace derivean::simulation::thermalEvolution {
namespace {

constexpr std::size_t invalidCompressedEntryIndex = std::numeric_limits<std::size_t>::max();
constexpr std::uint32_t magmaOceanColumnChunkSize = 512U;

[[nodiscard]] std::size_t findCompressedNeighborEntryIndex(const ConductanceNetwork& network,
                                                           std::uint32_t sourceCellIndex,
                                                           std::uint32_t targetCellIndex) noexcept {
    if (sourceCellIndex >= network.cellCount) {
        return invalidCompressedEntryIndex;
    }
    const std::size_t rowBegin = network.rowOffsets[sourceCellIndex];
    const std::size_t rowEnd = network.rowOffsets[static_cast<std::size_t>(sourceCellIndex) + 1U];
    for (std::size_t entryIndex = rowBegin; entryIndex < rowEnd; ++entryIndex) {
        if (network.neighborCells[entryIndex] == targetCellIndex) {
            return entryIndex;
        }
    }
    return invalidCompressedEntryIndex;
}

[[nodiscard]] double evaluateCellIsothermalIsobaricDensity(const world::MaterialFields& fields,
                                                           std::span<const thermodynamics::ComponentLaw> laws,
                                                           std::uint32_t cellIndex, double pressurePascals,
                                                           double temperatureKelvin,
                                                           double& meanExpansionOut) noexcept {
    double totalMass = 0.0;
    double totalVolume = 0.0;
    double weightedExpansion = 0.0;
    for (const auto& entry : world::componentsAt(fields, cellIndex)) {
        if (!(entry.kilograms > 0.0)) {
            continue;
        }
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, entry.component);
        if (equation == nullptr) {
            continue;
        }
        const auto properties =
            thermodynamics::evaluateMaterialProperties(*equation, pressurePascals, temperatureKelvin);
        const double speciesVolume = entry.kilograms * (properties.solidVolumeCubicMetersPerKilogram +
                                                        properties.liquidVolumeCubicMetersPerKilogram);
        totalMass += entry.kilograms;
        totalVolume += speciesVolume;
        weightedExpansion += speciesVolume * equation->thermalExpansionCoefficientPerKelvin *
                             thermodynamics::thermalExpansionPressureFactor(*equation, pressurePascals);
    }
    if (!(totalMass > 0.0) || !(totalVolume > 0.0)) {
        meanExpansionOut = 0.0;
        return 0.0;
    }
    meanExpansionOut = weightedExpansion / totalVolume;
    return totalMass / totalVolume;
}

// Tackley (2000) chemical stratification damping factor S_chem = 1 / (1 + B^4) blocking turbulent magma-ocean mixing
// across immiscible density jumps such as the metallic-iron / silicate core-mantle boundary.
[[nodiscard]] double computeChemicalStratificationBarrierFactor(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, std::uint32_t lowerCellIndex,
    std::uint32_t upperCellIndex) noexcept {
    const auto lowerComponents = world::componentsAt(fields, lowerCellIndex);
    const auto upperComponents = world::componentsAt(fields, upperCellIndex);
    if (lowerComponents.size() == upperComponents.size() && !lowerComponents.empty()) {
        double lowerMass = 0.0;
        double upperMass = 0.0;
        for (const auto& entry : lowerComponents) {
            lowerMass += entry.kilograms;
        }
        for (const auto& entry : upperComponents) {
            upperMass += entry.kilograms;
        }
        if (lowerMass > 0.0 && upperMass > 0.0) {
            bool identicalComposition = true;
            for (std::size_t index = 0U; index < lowerComponents.size(); ++index) {
                if (lowerComponents[index].component != upperComponents[index].component ||
                    std::abs(lowerComponents[index].kilograms / lowerMass -
                             upperComponents[index].kilograms / upperMass) > 1.0e-3) {
                    identicalComposition = false;
                    break;
                }
            }
            if (identicalComposition) {
                return 1.0;
            }
        }
    }
    const double midpointPressure = 0.5 * (std::max(0.0, states[lowerCellIndex].pressurePascals) +
                                           std::max(0.0, states[upperCellIndex].pressurePascals));
    const double midpointTemperature = 0.5 * (std::max(1.0, states[lowerCellIndex].temperatureKelvin) +
                                              std::max(1.0, states[upperCellIndex].temperatureKelvin));
    double lowerExpansion = 0.0;
    double upperExpansion = 0.0;
    const double lowerDensity = evaluateCellIsothermalIsobaricDensity(fields, laws, lowerCellIndex, midpointPressure,
                                                                      midpointTemperature, lowerExpansion);
    const double upperDensity = evaluateCellIsothermalIsobaricDensity(fields, laws, upperCellIndex, midpointPressure,
                                                                      midpointTemperature, upperExpansion);
    const double densityJump = lowerDensity - upperDensity;
    if (!(densityJump > 0.0)) {
        return 1.0;
    }
    const double meanDensity = 0.5 * (lowerDensity + upperDensity);
    const double meanExpansion = 0.5 * (lowerExpansion + upperExpansion);
    const double thermalScale = std::max(
        meanDensity * meanExpansion * magmaOceanChemicalStratificationReferenceContrastKelvin, 1.0e-6 * meanDensity);
    const double stabilityRatio =
        densityJump / (thermalScale * std::max(magmaOceanCriticalChemicalBuoyancyRatio, 1.0e-6));
    const double squared = stabilityRatio * stabilityRatio;
    return 1.0 / (1.0 + squared * squared);
}

} // namespace

void populateMagmaOceanRadialInterfaces(const world::MaterialFields& fields,
                                        std::span<const thermodynamics::ThermodynamicState> states,
                                        std::span<const thermodynamics::ComponentLaw> laws,
                                        std::span<const CellThermalProperties> cellProperties,
                                        ConductanceNetwork& network, core::WorkQueue* workQueue) {
    network.magmaOceanRadialInterfaces.clear();
    if (!fields.grid || fields.radialLayerCount == 0U || states.size() != network.cellCount ||
        cellProperties.size() != network.cellCount) {
        return;
    }
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::size_t interfaceCount = static_cast<std::size_t>(columnCount) * radialLayerCount;
    network.magmaOceanRadialInterfaces.resize(interfaceCount);

    // Compute enclosed radial shell masses for exact spherical interface gravity g(r_face) = G M(<r_face) / r_face^2.
    std::vector<double> enclosedMassAtFace(radialLayerCount, 0.0);
    world::CompensatedSum runningEnclosedMass{};
    world::accumulate(runningEnclosedMass, world::cellMassKilograms(fields, 0U));
    enclosedMassAtFace[0] = world::combined(runningEnclosedMass);
    for (std::uint32_t layerIndex = 0U; layerIndex + 1U < radialLayerCount; ++layerIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            world::accumulate(runningEnclosedMass, world::cellMassKilograms(fields, cellIndex));
        }
        enclosedMassAtFace[static_cast<std::size_t>(layerIndex) + 1U] = world::combined(runningEnclosedMass);
    }

    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const auto buildColumnChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * magmaOceanColumnChunkSize);
        const std::uint32_t endColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginColumn) + magmaOceanColumnChunkSize, columnCount));
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
            for (std::uint32_t upperLayer = 0U; upperLayer < radialLayerCount; ++upperLayer) {
                const std::uint32_t lowerCell =
                    upperLayer == 0U ? 0U : world::columnCellIndex(columnIndex, upperLayer - 1U, radialLayerCount);
                const std::uint32_t upperCell = world::columnCellIndex(columnIndex, upperLayer, radialLayerCount);
                const std::size_t slot = static_cast<std::size_t>(columnIndex) * radialLayerCount + upperLayer;
                const std::uint32_t nextUpperNeighbor = (upperLayer + 1U < radialLayerCount)
                                                            ? (upperCell + 1U)
                                                            : static_cast<std::uint32_t>(network.cellCount);
                double radialDownConductance = 0.0;
                double horizontalConductanceSum = 0.0;
                const std::size_t upperRowBegin = network.rowOffsets[upperCell];
                const std::size_t upperRowEnd = network.rowOffsets[static_cast<std::size_t>(upperCell) + 1U];
                for (std::size_t entry = upperRowBegin; entry < upperRowEnd; ++entry) {
                    const std::uint32_t neighborCell = network.neighborCells[entry];
                    const double conductance = network.neighborConductancesWattsPerKelvin[entry];
                    if (neighborCell == lowerCell) {
                        radialDownConductance = conductance;
                    } else if (neighborCell != nextUpperNeighbor) {
                        horizontalConductanceSum += conductance;
                    }
                }
                auto& interfaceSlot = network.magmaOceanRadialInterfaces[slot];
                interfaceSlot.lowerCellIndex = lowerCell;
                interfaceSlot.upperCellIndex = upperCell;
                interfaceSlot.radialDownConductanceWattsPerKelvin = radialDownConductance;
                interfaceSlot.upperCellHorizontalConductanceSumWattsPerKelvin = horizontalConductanceSum;

                const std::size_t lowerToUpper = findCompressedNeighborEntryIndex(network, lowerCell, upperCell);
                const std::size_t upperToLower = findCompressedNeighborEntryIndex(network, upperCell, lowerCell);
                if (lowerToUpper == invalidCompressedEntryIndex || upperToLower == invalidCompressedEntryIndex) {
                    continue;
                }
                const double faceRadius =
                    upperLayer == 0U ? fields.coreInnerRadiusMeters : fields.outerRadiusMeters[lowerCell];
                if (!(faceRadius > 0.0) || !(solidAngle > 0.0)) {
                    continue;
                }
                const double faceArea = world::radialFaceAreaSquareMeters(solidAngle, faceRadius);
                const double faceGravity =
                    (gravitationalConstant * enclosedMassAtFace[upperLayer]) / (faceRadius * faceRadius);
                const double chemicalBarrier =
                    computeChemicalStratificationBarrierFactor(fields, states, laws, lowerCell, upperCell);
                if (!(faceArea > 0.0) || !(faceGravity > 0.0) || !(chemicalBarrier > 1.0e-5)) {
                    continue;
                }

                const auto& lowerState = states[lowerCell];
                const double lowerPressure = std::max(0.0, lowerState.pressurePascals);
                const double upperPressure = std::max(0.0, states[upperCell].pressurePascals);
                const double lowerTemperature = std::max(1.0, lowerState.temperatureKelvin);
                const double lowerDensity = lowerState.densityKilogramsPerCubicMeter;
                const auto& lowerProperty = cellProperties[lowerCell];
                const double lowerConductivity = lowerProperty.thermalConductivityWattsPerMeterKelvin;
                const double lowerSpecificHeat = lowerProperty.specificHeatCapacityJoulesPerKilogramKelvin;
                if (!(lowerDensity > 0.0) || !(lowerConductivity > 0.0) || !(lowerSpecificHeat > 0.0)) {
                    continue;
                }

                // Evaluate lower-cell EOS thermal expansivity alpha_EOS(P), liquid viscosity, and solid creep scale.
                double volumeSum = 0.0;
                double expansionSum = 0.0;
                double logLiquidViscositySum = 0.0;
                double logSolidViscositySum = 0.0;
                for (const auto& phase : lowerState.components) {
                    const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                    const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
                    const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
                    if (equation == nullptr || !(speciesVolume > 0.0)) {
                        continue;
                    }
                    volumeSum += speciesVolume;
                    if (speciesMass > 0.0) {
                        expansionSum += speciesMass *
                                        thermodynamics::specificVolumeTemperatureDerivativeCubicMetersPerKilogramKelvin(
                                            *equation, lowerPressure);
                    } else {
                        expansionSum += speciesVolume * equation->thermalExpansionCoefficientPerKelvin *
                                        thermodynamics::thermalExpansionPressureFactor(*equation, lowerPressure);
                    }
                    const double liquidViscosity = rheology::computeEffectiveShearViscosityFromEquationOfState(
                        *equation, lowerPressure, lowerTemperature, 1.0);
                    const double solidViscosity = rheology::computeSolidCreepViscosityFromEquationOfState(
                        *equation, lowerPressure, lowerTemperature);
                    if (liquidViscosity > 0.0 && std::isfinite(liquidViscosity)) {
                        logLiquidViscositySum += speciesVolume * std::log(liquidViscosity);
                    }
                    if (solidViscosity > 0.0 && std::isfinite(solidViscosity)) {
                        logSolidViscositySum += speciesVolume * std::log(std::max(solidViscosity, liquidViscosity));
                    }
                }
                if (!(volumeSum > 0.0) || !(expansionSum > 0.0)) {
                    continue;
                }
                const double lowerThermalExpansion = expansionSum / volumeSum;
                const double lowerLiquidViscosity = std::max(std::exp(logLiquidViscositySum / volumeSum), 1.0e-4);
                const double lowerSolidViscosity =
                    std::max(std::exp(logSolidViscositySum / volumeSum), lowerLiquidViscosity);
                const double logViscosityContrast = std::max(0.0, std::log(lowerSolidViscosity / lowerLiquidViscosity));
                const double lowerThermalDiffusivity = lowerConductivity / (lowerDensity * lowerSpecificHeat);
                if (!(lowerThermalDiffusivity > 0.0)) {
                    continue;
                }

                // Exact EOS adiabatic temperature ratio across the radial interface matching Isentrope.cpp.
                const double adiabaticIntegral = 0.5 * (thermodynamics::computeStateAdiabaticPressureIntegral(
                                                            lowerState, laws, lowerPressure, upperPressure) +
                                                        thermodynamics::computeStateAdiabaticPressureIntegral(
                                                            states[upperCell], laws, lowerPressure, upperPressure));
                const double adiabaticTemperatureRatio =
                    std::exp(-std::clamp(adiabaticIntegral / lowerSpecificHeat, 0.0, 2.0));

                // Solomatov (2000) Eq. 11 / Priestley (1959) soft-turbulence prefactor:
                //   C_MO = A * S_chem * 0.089 * k * (rho * g * alpha / (kappa * eta_liq))^(1/3) [W / K^(4/3)]
                const double rayleighPerKelvin = (lowerDensity * faceGravity * lowerThermalExpansion) /
                                                 (lowerThermalDiffusivity * lowerLiquidViscosity);
                if (!(rayleighPerKelvin > 0.0) || !std::isfinite(rayleighPerKelvin)) {
                    continue;
                }
                const double turbulentCoefficient = faceArea * chemicalBarrier *
                                                    magmaOceanTurbulentConvectionPrefactor * lowerConductivity *
                                                    std::cbrt(rayleighPerKelvin);
                if (!(turbulentCoefficient > 0.0) || !std::isfinite(turbulentCoefficient)) {
                    continue;
                }

                interfaceSlot.lowerToUpperEntryIndex = lowerToUpper;
                interfaceSlot.upperToLowerEntryIndex = upperToLower;
                interfaceSlot.adiabaticTemperatureRatio = adiabaticTemperatureRatio;
                interfaceSlot.turbulentConvectiveCoefficientWattsPerKelvinFourThirds = turbulentCoefficient;
                interfaceSlot.percolationThreshold = std::clamp(lowerProperty.meltPercolationThreshold, 0.05, 0.95);
                interfaceSlot.logSolidToLiquidViscosityContrast = logViscosityContrast;
                interfaceSlot.valid = true;
            }
        }
    };

    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(columnCount) + magmaOceanColumnChunkSize - 1U) / magmaOceanColumnChunkSize);
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, buildColumnChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            buildColumnChunk(chunkIndex);
        }
    }
}

MagmaOceanInterfaceFlux evaluateMagmaOceanInterfaceFlux(const MagmaOceanRadialInterface& interfaceData,
                                                        double lowerTemperatureKelvin, double lowerLiquidFraction,
                                                        double lowerLiquidFractionDerivativePerKelvin,
                                                        double upperTemperatureKelvin) noexcept {
    if (!interfaceData.valid || !(interfaceData.turbulentConvectiveCoefficientWattsPerKelvinFourThirds > 0.0)) {
        return {};
    }
    const double superAdiabaticExcessKelvin =
        interfaceData.adiabaticTemperatureRatio * lowerTemperatureKelvin - upperTemperatureKelvin;
    if (!(superAdiabaticExcessKelvin > 0.0)) {
        return {};
    }
    const double fluidMobility =
        rheology::computeSmoothFluidMobilityFactor(lowerLiquidFraction, interfaceData.percolationThreshold);
    if (!(fluidMobility > 1.0e-12)) {
        return {};
    }
    const double thirdLogViscosityContrast = interfaceData.logSolidToLiquidViscosityContrast / 3.0;
    const double viscosityScaleExponent = -thirdLogViscosityContrast * (1.0 - fluidMobility);
    if (viscosityScaleExponent < -28.0) {
        return {};
    }
    const double viscosityFactor = std::exp(viscosityScaleExponent);
    const double mobilityWeight = fluidMobility * viscosityFactor;
    if (!(mobilityWeight > 1.0e-12)) {
        return {};
    }

    // Smooth C^infinity regularization at delta = 0.5 K removes the unphysical f''(0^+) = +infinity singularity of
    // x^(4/3) on near-adiabatic liquid core/magma-ocean layers (restoring quadratic 2-3 iteration Newton convergence
    // while agreeing with exact Solomatov Eq. 11 to < 0.002% for Delta T >= 50 K and vanishing strictly at x <= 0).
    constexpr double adiabaticRegularizationKelvin = 0.5;
    constexpr double adiabaticRegularizationSquared = adiabaticRegularizationKelvin * adiabaticRegularizationKelvin;
    const double excessSquared = superAdiabaticExcessKelvin * superAdiabaticExcessKelvin;
    const double regularizedSum = excessSquared + adiabaticRegularizationSquared;
    const double regularizedCubeRoot = std::cbrt(std::sqrt(regularizedSum));
    const double excessToFourThirds = superAdiabaticExcessKelvin * regularizedCubeRoot;
    const double excessDerivative =
        regularizedCubeRoot * ((4.0 / 3.0) * excessSquared + adiabaticRegularizationSquared) / regularizedSum;
    const double coefficient = interfaceData.turbulentConvectiveCoefficientWattsPerKelvinFourThirds;
    const double upwardPowerWatts = coefficient * mobilityWeight * excessToFourThirds;
    const double upperSlopeWattsPerKelvin = coefficient * mobilityWeight * excessDerivative;
    double lowerSlopeWattsPerKelvin = interfaceData.adiabaticTemperatureRatio * upperSlopeWattsPerKelvin;
    if (lowerLiquidFractionDerivativePerKelvin > 0.0) {
        const double fluidMobilityDerivative =
            rheology::computeSmoothFluidMobilityDerivative(lowerLiquidFraction, interfaceData.percolationThreshold);
        const double mobilityWeightDerivative =
            fluidMobilityDerivative * (1.0 + thirdLogViscosityContrast * fluidMobility) * viscosityFactor;
        lowerSlopeWattsPerKelvin +=
            coefficient * excessToFourThirds * mobilityWeightDerivative * lowerLiquidFractionDerivativePerKelvin;
    }
    return MagmaOceanInterfaceFlux{
        .upwardPowerWatts = upwardPowerWatts,
        .lowerTemperatureSlopeWattsPerKelvin = std::max(lowerSlopeWattsPerKelvin, 0.0),
        .upperTemperatureSlopeWattsPerKelvin = std::max(upperSlopeWattsPerKelvin, 0.0),
    };
}

} // namespace derivean::simulation::thermalEvolution
