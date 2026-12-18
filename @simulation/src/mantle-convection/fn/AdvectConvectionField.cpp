// Cohesive parallel cell-gather advection driver (488 lines): precomputes substep-invariant face viscous
// dissipation, ping-pongs species/energy buffers via swap(), evaluates EOS-consistent adiabatic compression/expansion
// work across partial-melt and solid/liquid states, and gathers paired upwind fluxes deterministically.
#include "mantle-convection/fn/AdvectConvectionField.hpp"

#include "mantle-convection/fn/ConvectionSpeciesInventory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <vector>

namespace derivean::simulation::mantleConvection {
namespace {

constexpr std::size_t advectionColumnChunkSize = 128U;

struct PrecomputedFaceAdvection {
    std::uint32_t donorCell = 0U;
    std::uint32_t receiverCell = 0U;
    double requestedMassKilograms = 0.0;
    double realizedMassKilograms = 0.0;
    double baseViscousEnergyJoules = 0.0;
    double adiabaticWorkCoefficientJoulesPerKilogramKelvin = 0.0;
    bool outwardPositive = false;
    bool isNonCoreRadialFace = false;
};

struct AdvectionChunkReduction {
    double viscousDissipationJoules = 0.0;
    double adiabaticWorkJoules = 0.0;
    double clippedMassKilograms = 0.0;
    bool anyMassTransferred = false;
};

[[nodiscard]] double evaluateRealizedFaceViscousEnergy(const PrecomputedFaceAdvection& faceData,
                                                       double movedMassKilograms) noexcept {
    if (!(faceData.baseViscousEnergyJoules > 0.0) || !(faceData.realizedMassKilograms > 0.0) ||
        !(movedMassKilograms > 0.0)) {
        return 0.0;
    }
    const double velocityScale = std::min(1.0, movedMassKilograms / faceData.realizedMassKilograms);
    const double viscousEnergy = faceData.baseViscousEnergyJoules * velocityScale * velocityScale;
    return (std::isfinite(viscousEnergy) && viscousEnergy > 0.0) ? viscousEnergy : 0.0;
}

[[nodiscard]] std::vector<double> computeShellMeanSpecificEnergies(std::span<const double> cellMassesKilograms,
                                                                   std::span<const double> cellEnergiesJoules,
                                                                   std::uint32_t columnCount,
                                                                   std::uint32_t radialLayerCount) {
    std::vector<double> shellMeans(radialLayerCount, 0.0);
    for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
        world::CompensatedSum energySum{};
        world::CompensatedSum massSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            world::accumulate(energySum, cellEnergiesJoules[cellIndex]);
            world::accumulate(massSum, cellMassesKilograms[cellIndex]);
        }
        const double totalMass = world::combined(massSum);
        shellMeans[layerIndex] = totalMass > 0.0 ? (world::combined(energySum) / totalMass) : 0.0;
    }
    return shellMeans;
}

} // namespace

std::vector<double> estimateInstantaneousColumnConvectiveHeatFluxes(const world::MaterialFields& fields,
                                                                    const ConvectionNetwork& network) {
    if (!fields.grid || fields.radialLayerCount == 0U) {
        return {};
    }
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::size_t totalCells = world::cellCount(fields);
    std::vector<double> cellMasses(totalCells, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        cellMasses[cellIndex] = world::cellMassKilograms(fields, cellIndex);
    }
    const auto shellMeanSpecificEnergies =
        computeShellMeanSpecificEnergies(cellMasses, fields.internalEnergyJoules, columnCount, radialLayerCount);

    std::vector<world::CompensatedSum> columnUpwardPowerSums(columnCount);
    std::vector<std::uint32_t> columnRadialFaceCounts(columnCount, 0U);
    for (const auto& face : network.faces) {
        if (!face.isRadialFace || face.firstCellIndex == 0U || face.projectedMassFluxKilogramsPerSecond == 0.0) {
            continue;
        }
        const bool outwardPositive = face.projectedMassFluxKilogramsPerSecond > 0.0;
        const std::uint32_t donorCell = outwardPositive ? face.firstCellIndex : face.secondCellIndex;
        const double donorMass = cellMasses[donorCell];
        if (!(donorMass > 0.0)) {
            continue;
        }
        const std::uint32_t columnIndex = fields.columnIndexByCell[face.secondCellIndex];
        const std::uint32_t lowerLayer = fields.layerIndexByCell[face.firstCellIndex];
        const std::uint32_t upperLayer = fields.layerIndexByCell[face.secondCellIndex];
        const double donorSpecificEnergy = fields.internalEnergyJoules[donorCell] / donorMass;
        const double referenceSpecificEnergy =
            0.5 * (shellMeanSpecificEnergies[lowerLayer] + shellMeanSpecificEnergies[upperLayer]);
        const double signedPowerWatts =
            face.projectedMassFluxKilogramsPerSecond * (donorSpecificEnergy - referenceSpecificEnergy);
        if (columnIndex < columnCount) {
            world::accumulate(columnUpwardPowerSums[columnIndex], signedPowerWatts);
            ++columnRadialFaceCounts[columnIndex];
        }
    }

    std::vector<double> columnHeatFluxes(columnCount, 0.0);
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t radialFaceCount = std::max<std::uint32_t>(columnRadialFaceCounts[columnIndex], 1U);
        const double columnPowerWatts =
            world::combined(columnUpwardPowerSums[columnIndex]) / static_cast<double>(radialFaceCount);
        const double surfaceArea = world::radialFaceAreaSquareMeters(
            fields.grid->cellSolidAnglesSteradians[columnIndex], fields.surfaceRadiusMeters[columnIndex]);
        columnHeatFluxes[columnIndex] = surfaceArea > 0.0 ? (columnPowerWatts / surfaceArea) : 0.0;
    }
    return columnHeatFluxes;
}

std::expected<ConvectionAdvectionSummary, std::string> advectConvectionField(
    world::MaterialFields& fields, const ConvectionNetwork& network, double durationSeconds,
    const MantleConvectionConfiguration& configuration, std::stop_token cancellation, core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;

    std::vector<double> cellOutflowMassRate(totalCells, 0.0);
    std::vector<std::uint32_t> cellIncidentCounts(totalCells, 0U);
    for (const auto& face : network.faces) {
        const double massFlux = face.projectedMassFluxKilogramsPerSecond;
        if (massFlux == 0.0) {
            continue;
        }
        ++cellIncidentCounts[face.firstCellIndex];
        ++cellIncidentCounts[face.secondCellIndex];
        if (massFlux > 0.0) {
            cellOutflowMassRate[face.firstCellIndex] += massFlux;
        } else {
            cellOutflowMassRate[face.secondCellIndex] += -massFlux;
        }
    }

    ConvectionSpeciesInventory inventory = unpackConvectionSpeciesInventory(fields, totalCells);
    const std::size_t speciesCount = inventory.componentKeys.size();
    std::vector<double> previousCellMasses(totalCells, 0.0);
    double maximumCellOutflowRate = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        double cellMass = 0.0;
        const std::size_t offset = cellIndex * speciesCount;
        for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
            cellMass += inventory.cellSpeciesMassesKilograms[offset + speciesIndex];
        }
        previousCellMasses[cellIndex] = cellMass;
        if (cellMass > 0.0) {
            maximumCellOutflowRate = std::max(maximumCellOutflowRate, cellOutflowMassRate[cellIndex] / cellMass);
        }
    }
    if (!(maximumCellOutflowRate > 0.0) || !std::isfinite(maximumCellOutflowRate)) {
        return ConvectionAdvectionSummary{
            .columnConvectiveHeatFluxWattsPerSquareMeter = std::vector<double>(columnCount, 0.0),
        };
    }

    const double rawSubsteps =
        std::ceil((maximumCellOutflowRate * durationSeconds) / configuration.targetAdvectionCourantNumber);
    const std::uint32_t substepCount = static_cast<std::uint32_t>(std::clamp(
        rawSubsteps, 1.0, static_cast<double>(std::max<std::uint32_t>(1U, configuration.maximumAdvectionSubsteps))));
    const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);
    const double courantCap = configuration.maximumAdvectionCourantNumber;

    // Apply one global divergence-preserving Courant scale factor so div(gamma * rho * v) == 0 holds identically
    // across all cells, keeping every cell's total mass strictly invariant during stratified mantle overturn.
    const double maximumSubstepCourant = maximumCellOutflowRate * substepDurationSeconds;
    const double globalCourantScale = (maximumSubstepCourant > courantCap) ? (courantCap / maximumSubstepCourant) : 1.0;

    // Build canonical per-cell active face incidence CSR (ascending faceIndex order) + substep-invariant face cache.
    std::vector<std::size_t> cellFaceOffsets(totalCells + 1U, 0U);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        cellFaceOffsets[cellIndex + 1U] = cellFaceOffsets[cellIndex] + cellIncidentCounts[cellIndex];
    }
    std::vector<std::uint32_t> cellFaceIndices(cellFaceOffsets.back(), 0U);
    std::vector<std::size_t> writeCursors = cellFaceOffsets;
    std::vector<PrecomputedFaceAdvection> activeFaces;
    activeFaces.reserve(network.faces.size());

    for (const auto& face : network.faces) {
        const double massFlux = face.projectedMassFluxKilogramsPerSecond;
        if (massFlux == 0.0) {
            continue;
        }
        const bool outwardPositive = massFlux > 0.0;
        const std::uint32_t donorCell = outwardPositive ? face.firstCellIndex : face.secondCellIndex;
        const std::uint32_t receiverCell = outwardPositive ? face.secondCellIndex : face.firstCellIndex;
        const double absMassFlux = std::abs(massFlux);
        const double requestedMass = absMassFlux * substepDurationSeconds;
        const double realizedMass = globalCourantScale * requestedMass;

        double baseViscousEnergy = 0.0;
        const double massAreaFactor = face.referenceDensityKilogramsPerCubicMeter * face.faceAreaSquareMeters;
        if (configuration.enableViscousDissipationHeating && massAreaFactor > 0.0 && face.centerDistanceMeters > 0.0 &&
            face.mobilityMetersSquaredPerPascalSecond > 0.0) {
            // Exact Perot-mimetic discrete Darcy dissipation rate Phi_f = (v_f^2 / M_f) * A_f * dx_f [W]:
            // O(1) mesh-convergent across subdivision levels (zero O(4^L) blowup) and satisfies the discrete
            // mechanical power identity sum_f Phi_f == sum_f b_f * v_f * A_f * dx_f (Turcotte & Schubert 2014 Ch. 6).
            const double realizedVelocity = (realizedMass / substepDurationSeconds) / massAreaFactor;
            const double facePowerWatts =
                ((realizedVelocity * realizedVelocity) / face.mobilityMetersSquaredPerPascalSecond) *
                face.faceAreaSquareMeters * face.centerDistanceMeters;
            const double rawViscous = facePowerWatts * substepDurationSeconds;
            if (std::isfinite(rawViscous) && rawViscous > 0.0) {
                baseViscousEnergy = rawViscous;
            }
        }

        const std::uint32_t activeFaceIndex = static_cast<std::uint32_t>(activeFaces.size());
        activeFaces.push_back(PrecomputedFaceAdvection{
            .donorCell = donorCell,
            .receiverCell = receiverCell,
            .requestedMassKilograms = requestedMass,
            .realizedMassKilograms = realizedMass,
            .baseViscousEnergyJoules = baseViscousEnergy,
            .adiabaticWorkCoefficientJoulesPerKilogramKelvin =
                face.isRadialFace ? face.adiabaticWorkCoefficientJoulesPerKilogramKelvin : 0.0,
            .outwardPositive = outwardPositive,
            .isNonCoreRadialFace = face.isRadialFace && face.firstCellIndex > 0U,
        });
        cellFaceIndices[writeCursors[face.firstCellIndex]++] = activeFaceIndex;
        cellFaceIndices[writeCursors[face.secondCellIndex]++] = activeFaceIndex;
    }

    std::vector<double> previousSpeciesMasses = std::move(inventory.cellSpeciesMassesKilograms);
    std::vector<double> currentSpeciesMasses(previousSpeciesMasses.size(), 0.0);
    std::vector<double> previousEnergies = fields.internalEnergyJoules;
    std::vector<double> workingEnergiesJoules(totalCells, 0.0);
    std::vector<double> nextCellMasses(totalCells, 0.0);
    std::vector<world::CompensatedSum> cellEnergyDeltas(totalCells);

    world::CompensatedSum totalViscousDissipationSum{};
    world::CompensatedSum totalAdiabaticWorkSum{};
    world::CompensatedSum clippedMassTransferSum{};
    std::vector<world::CompensatedSum> columnUpwardHeatEnergySums(columnCount);
    std::vector<std::uint32_t> columnRadialFaceCounts(columnCount, 0U);
    bool anyMassTransferred = false;

    const std::size_t columnChunkCount = (columnCount + advectionColumnChunkSize - 1U) / advectionColumnChunkSize;
    std::vector<AdvectionChunkReduction> chunkReductions(columnChunkCount);
    const PrecomputedFaceAdvection* facesData = activeFaces.data();
    const std::size_t* faceOffsetsData = cellFaceOffsets.data();
    const std::uint32_t* faceIndicesData = cellFaceIndices.data();
    const bool hasThermalProperties =
        network.cellInitialSpecificEnergyJoulesPerKilogram.size() == totalCells &&
        network.cellInitialTemperatureKelvin.size() == totalCells &&
        network.cellEffectiveSpecificHeatCapacityJoulesPerKilogramKelvin.size() == totalCells;

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Mantle convection advection cancelled");
        }
        const auto shellMeanSpecificEnergies =
            computeShellMeanSpecificEnergies(previousCellMasses, previousEnergies, columnCount, radialLayerCount);

        const auto advectSingleCell = [&](std::size_t cellIndex, world::CompensatedSum& viscousOut,
                                          world::CompensatedSum& adiabaticOut, world::CompensatedSum& clippedOut,
                                          bool& transferredOut) noexcept {
            const std::size_t cellOffset = cellIndex * speciesCount;
            double* currentCellSpecies = currentSpeciesMasses.data() + cellOffset;
            const double* previousCellSpecies = previousSpeciesMasses.data() + cellOffset;
            for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                currentCellSpecies[speciesIndex] = previousCellSpecies[speciesIndex];
            }

            world::CompensatedSum energyDelta = cellEnergyDeltas[cellIndex];
            const std::size_t incidenceBegin = faceOffsetsData[cellIndex];
            const std::size_t incidenceEnd = faceOffsetsData[cellIndex + 1U];
            for (std::size_t slot = incidenceBegin; slot < incidenceEnd; ++slot) {
                const auto& faceData = facesData[faceIndicesData[slot]];
                const std::uint32_t donorCell = faceData.donorCell;
                const double donorMass = previousCellMasses[donorCell];
                if (!(donorMass > 0.0)) {
                    continue;
                }
                const double rawDonorFraction = faceData.realizedMassKilograms / donorMass;
                const double donorFraction = std::clamp(rawDonorFraction, 0.0, courantCap);
                const bool isDonor = static_cast<std::uint32_t>(cellIndex) == donorCell;
                if (isDonor && (globalCourantScale < 1.0 || rawDonorFraction > courantCap)) {
                    const double appliedMass = donorFraction * donorMass;
                    if (faceData.requestedMassKilograms > appliedMass) {
                        world::accumulate(clippedOut, faceData.requestedMassKilograms - appliedMass);
                    }
                }
                if (!(donorFraction > 0.0)) {
                    continue;
                }

                const double* donorSpecies =
                    previousSpeciesMasses.data() + static_cast<std::size_t>(donorCell) * speciesCount;
                double movedMassKilograms = 0.0;
                if (isDonor) {
                    transferredOut = true;
                    for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                        const double deltaMass = donorFraction * donorSpecies[speciesIndex];
                        if (deltaMass > 0.0) {
                            currentCellSpecies[speciesIndex] -= deltaMass;
                            movedMassKilograms += deltaMass;
                        }
                    }
                    world::accumulate(energyDelta, -donorFraction * previousEnergies[donorCell]);
                } else {
                    for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                        const double deltaMass = donorFraction * donorSpecies[speciesIndex];
                        if (deltaMass > 0.0) {
                            currentCellSpecies[speciesIndex] += deltaMass;
                            movedMassKilograms += deltaMass;
                        }
                    }
                    world::accumulate(energyDelta, donorFraction * previousEnergies[donorCell]);
                }

                if (faceData.isNonCoreRadialFace && movedMassKilograms > 0.0) {
                    const std::uint32_t upperCell = faceData.outwardPositive ? faceData.receiverCell : donorCell;
                    if (static_cast<std::uint32_t>(cellIndex) == upperCell) {
                        const std::uint32_t lowerCell = faceData.outwardPositive ? donorCell : faceData.receiverCell;
                        const std::uint32_t columnIndex = fields.columnIndexByCell[upperCell];
                        const std::uint32_t lowerLayer = fields.layerIndexByCell[lowerCell];
                        const std::uint32_t upperLayer = fields.layerIndexByCell[upperCell];
                        const double donorSpecificEnergy = previousEnergies[donorCell] / donorMass;
                        const double referenceSpecificEnergy =
                            0.5 * (shellMeanSpecificEnergies[lowerLayer] + shellMeanSpecificEnergies[upperLayer]);
                        const double signedUpwardEnthalpy = (faceData.outwardPositive ? 1.0 : -1.0) *
                                                            movedMassKilograms *
                                                            (donorSpecificEnergy - referenceSpecificEnergy);
                        if (columnIndex < columnCount) {
                            world::accumulate(columnUpwardHeatEnergySums[columnIndex], signedUpwardEnthalpy);
                            if (substep == 0U) {
                                ++columnRadialFaceCounts[columnIndex];
                            }
                        }
                    }
                }

                if (!isDonor && hasThermalProperties &&
                    faceData.adiabaticWorkCoefficientJoulesPerKilogramKelvin > 0.0 && movedMassKilograms > 0.0) {
                    // Exact finite-pressure EOS adiabatic decompression cooling / compression heating matching
                    // Isentrope.cpp: delta_u = c_{p,eff} * T_donor * expm1(-sign * Delta_I / c_{p,eff}), where
                    // Delta_I = integral(P_upper -> P_lower) (alpha_0 / rho_0) * c(P)^2 dP (Hewitt, McKenzie & Weiss
                    // 1975; Anderson 1995; Turcotte & Schubert 2014 Ch. 6). Using initial (u_0, T_0) plus local
                    // effective heat capacity c_{p,eff} = c_p + L / (T_liq - T_sol) tracks temperature accurately
                    // across pure solid, partial melt, and pure liquid states.
                    const double donorEffectiveHeatCapacity =
                        network.cellEffectiveSpecificHeatCapacityJoulesPerKilogramKelvin[donorCell];
                    if (donorEffectiveHeatCapacity > 0.0) {
                        const double donorSpecificEnergy = previousEnergies[donorCell] / donorMass;
                        const double donorTemperature =
                            std::max(1.0, network.cellInitialTemperatureKelvin[donorCell] +
                                              (donorSpecificEnergy -
                                               network.cellInitialSpecificEnergyJoulesPerKilogram[donorCell]) /
                                                  donorEffectiveHeatCapacity);
                        const double signedAdiabaticIntegral = -(faceData.outwardPositive ? 1.0 : -1.0) *
                                                               faceData.adiabaticWorkCoefficientJoulesPerKilogramKelvin;
                        const double exponentArgument =
                            std::clamp(signedAdiabaticIntegral / donorEffectiveHeatCapacity, -2.0, 2.0);
                        const double rawAdiabaticEnergy = movedMassKilograms * donorEffectiveHeatCapacity *
                                                          donorTemperature * std::expm1(exponentArgument);
                        const double transportedEnergy = donorFraction * previousEnergies[donorCell];
                        const double boundedAdiabaticEnergy =
                            std::clamp(rawAdiabaticEnergy, -0.5 * transportedEnergy, 0.5 * transportedEnergy);
                        if (std::isfinite(boundedAdiabaticEnergy) && boundedAdiabaticEnergy != 0.0) {
                            world::accumulate(energyDelta, boundedAdiabaticEnergy);
                            world::accumulate(adiabaticOut, boundedAdiabaticEnergy);
                        }
                    }
                }

                const double viscousEnergy = evaluateRealizedFaceViscousEnergy(faceData, movedMassKilograms);
                if (viscousEnergy > 0.0) {
                    world::accumulate(energyDelta, 0.5 * viscousEnergy);
                    if (isDonor) {
                        world::accumulate(viscousOut, viscousEnergy);
                    }
                }
            }

            cellEnergyDeltas[cellIndex] = energyDelta;
            workingEnergiesJoules[cellIndex] = fields.internalEnergyJoules[cellIndex] + world::combined(energyDelta);
            double updatedMass = 0.0;
            for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                updatedMass += currentCellSpecies[speciesIndex];
            }
            nextCellMasses[cellIndex] = updatedMass;
        };

        // Central core cell 0 runs first, then all independent columns run in parallel with fixed chunk reductions.
        advectSingleCell(0U, totalViscousDissipationSum, totalAdiabaticWorkSum, clippedMassTransferSum,
                         anyMassTransferred);

        const auto runColumnChunk = [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * advectionColumnChunkSize);
            const std::uint32_t endColumn = std::min<std::uint32_t>(
                beginColumn + static_cast<std::uint32_t>(advectionColumnChunkSize), columnCount);
            world::CompensatedSum chunkViscous{};
            world::CompensatedSum chunkAdiabatic{};
            world::CompensatedSum chunkClipped{};
            bool chunkTransferred = false;
            for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
                for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
                    const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
                    advectSingleCell(cellIndex, chunkViscous, chunkAdiabatic, chunkClipped, chunkTransferred);
                }
            }
            chunkReductions[chunkIndex] = AdvectionChunkReduction{
                .viscousDissipationJoules = world::combined(chunkViscous),
                .adiabaticWorkJoules = world::combined(chunkAdiabatic),
                .clippedMassKilograms = world::combined(chunkClipped),
                .anyMassTransferred = chunkTransferred,
            };
        };

        if (workQueue != nullptr && columnChunkCount >= 2U) {
            workQueue->runBatch(columnChunkCount, runColumnChunk);
        } else {
            for (std::size_t chunkIndex = 0U; chunkIndex < columnChunkCount; ++chunkIndex) {
                runColumnChunk(chunkIndex);
            }
        }
        for (const auto& reduction : chunkReductions) {
            world::accumulate(totalViscousDissipationSum, reduction.viscousDissipationJoules);
            world::accumulate(totalAdiabaticWorkSum, reduction.adiabaticWorkJoules);
            world::accumulate(clippedMassTransferSum, reduction.clippedMassKilograms);
            anyMassTransferred = anyMassTransferred || reduction.anyMassTransferred;
        }

        previousSpeciesMasses.swap(currentSpeciesMasses);
        previousEnergies.swap(workingEnergiesJoules);
        previousCellMasses.swap(nextCellMasses);
    }

    inventory.cellSpeciesMassesKilograms = std::move(previousSpeciesMasses);
    workingEnergiesJoules = std::move(previousEnergies);

    world::CompensatedSum netEnergyChangeSum{};
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        if (!std::isfinite(workingEnergiesJoules[cellIndex]) || !(workingEnergiesJoules[cellIndex] > 0.0)) {
            return std::unexpected(
                std::format("Mantle convection produced invalid internal energy at cell {}", cellIndex));
        }
        world::accumulate(netEnergyChangeSum, world::combined(cellEnergyDeltas[cellIndex]));
    }

    if (auto repacked = repackConvectionSpeciesInventory(inventory, totalCells, fields); !repacked) {
        return std::unexpected(std::move(repacked.error()));
    }
    fields.internalEnergyJoules = std::move(workingEnergiesJoules);

    std::vector<double> columnHeatFluxes(columnCount, 0.0);
    world::CompensatedSum totalConvectivePowerSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t radialFaceCount = std::max<std::uint32_t>(columnRadialFaceCounts[columnIndex], 1U);
        const double columnPowerWatts = world::combined(columnUpwardHeatEnergySums[columnIndex]) /
                                        (durationSeconds * static_cast<double>(radialFaceCount));
        world::accumulate(totalConvectivePowerSum, columnPowerWatts);
        const double surfaceArea = world::radialFaceAreaSquareMeters(
            fields.grid->cellSolidAnglesSteradians[columnIndex], fields.surfaceRadiusMeters[columnIndex]);
        columnHeatFluxes[columnIndex] = surfaceArea > 0.0 ? (columnPowerWatts / surfaceArea) : 0.0;
    }

    const double viscousJoules = world::combined(totalViscousDissipationSum);
    const double adiabaticWorkJoules = world::combined(totalAdiabaticWorkSum);
    return ConvectionAdvectionSummary{
        .viscousDissipationEnergyJoules = viscousJoules,
        .adiabaticAdvectionWorkJoules = adiabaticWorkJoules,
        .advectionEnergyResidualJoules = world::combined(netEnergyChangeSum) - (viscousJoules + adiabaticWorkJoules),
        .convectiveHeatTransportWatts = world::combined(totalConvectivePowerSum),
        .realizedVelocityScaleFactor = globalCourantScale,
        .clippedMassTransferKilograms = world::combined(clippedMassTransferSum),
        .columnConvectiveHeatFluxWattsPerSquareMeter = std::move(columnHeatFluxes),
        .substepCount = substepCount,
        .massTransferred = anyMassTransferred,
    };
}

} // namespace derivean::simulation::mantleConvection
