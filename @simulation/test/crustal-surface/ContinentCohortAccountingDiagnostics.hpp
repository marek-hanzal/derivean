// Cohesive Seed 42 continent cohort fate accounting harness (~360 lines): supports distinct whole-column vs
// buoyant-upper-crust-only cohort tagging in passive per-layer CrustalProvenanceState, verifies bitwise cohorts
// OFF == ON observer independence, and separates live per-layer stocks, true crustal exits, and cumulative in-crust
// petrologic conversions (zero double-counting; zero false conversion from foreign dense admixture).
#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <optional>
#include <queue>
#include <span>
#include <vector>

namespace derivean::simulation::test {

enum class CohortTaggingMode : std::uint8_t {
    WholeColumn = 0U,
    BuoyantUpperCrustOnly = 1U,
};

struct ContinentCohortFateRow {
    std::uint32_t cohortIdentifier = 0U;
    double initialMassKilograms = 0.0;
    // Live disjoint in-crust + mobile-fluid cohort stocks (sum + true exits == initialMassKilograms):
    double liveBuoyantCrustMassKilograms = 0.0;
    double liveOtherCrustMassKilograms = 0.0;
    double liveDenseNonBuoyantStockMassKilograms = 0.0;
    double liveMobileFluidMassKilograms = 0.0;
    // True crustal exit ledgers:
    double subductedMassKilograms = 0.0;
    double delaminatedMassKilograms = 0.0;
    double ablatedMassKilograms = 0.0;
    // Separate cumulative in-crust petrologic conversion diagnostic (strictly 0.0 at cohort birth; never added to
    // accountedMass because converted rock stays inside live crust until subducted, delaminated, or ablated).
    double cumulativePetrologyConvertedNonBuoyantMassKilograms = 0.0;
    double residualMassKilograms = 0.0;
    double largestConnectedMassKilograms = 0.0;
    std::uint32_t cellsExceedingFiveKilometers = 0U;
    double peakBuoyantThicknessMeters = 0.0;
};

struct ContinentCohortTrackingSession {
    std::uint32_t tagStepIndex = 21U;
    std::uint32_t maximumCohortCount = 6U;
    CohortTaggingMode taggingMode = CohortTaggingMode::BuoyantUpperCrustOnly;
    bool cohortsTagged = false;
    bool observerIndependenceChecked = false;
    bool cohortsOffMatchesCohortsOnBitwise = false;
    std::size_t totalBuoyantComponentsFoundAtTagStep = 0U;
    double peakBuoyantThicknessAtTagStepMeters = 0.0;
    double maximumResidualRelativeError = 0.0;
    std::vector<double> initialCohortMassesKilograms;
    std::optional<crustalSurface::CrustalSurfaceState> cohortsOffStateBeforeVerificationStep;
};

[[nodiscard]] inline bool compareCrustalSurfacePhysicalStateBitwise(const crustalSurface::CrustalSurfaceState& left,
                                                                    const crustalSurface::CrustalSurfaceState& right) {
    crustalSurface::CrustalSurfaceState leftStripped = left;
    crustalSurface::CrustalSurfaceState rightStripped = right;
    leftStripped.provenanceState = {};
    rightStripped.provenanceState = {};
    return leftStripped == rightStripped;
}

namespace detail {

struct LayerSpeciesClassFractions {
    double buoyantMassFraction = 0.0;
    double denseNonBuoyantMassFraction = 0.0;
    double otherCrustMassFraction = 1.0;
    double buoyantThicknessMeters = 0.0;
};

[[nodiscard]] inline LayerSpeciesClassFractions computeLayerSpeciesClassFractions(
    const crustalSurface::CrustalSurfaceState& state, const crustalSurface::SpeciesPropertyLookup& lookup,
    std::uint32_t stratigraphyLayerIndex, std::uint32_t cellIndex, double mantleDensity) noexcept {
    LayerSpeciesClassFractions fractions{};
    if (stratigraphyLayerIndex >= crustalSurface::crustalStratigraphyLayerCount ||
        cellIndex >= state.layerThicknessMeters[stratigraphyLayerIndex].size() ||
        !(state.layerThicknessMeters[stratigraphyLayerIndex][cellIndex] > 0.0F)) {
        return fractions;
    }
    std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey> entries{};
    const std::uint32_t entryCount =
        crustalSurface::readLayerSpeciesThicknesses(state, stratigraphyLayerIndex, cellIndex, entries);
    double buoyantMassPerArea = 0.0;
    double denseMassPerArea = 0.0;
    double otherMassPerArea = 0.0;
    for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
        const std::uint8_t key = entries[slot].speciesKey;
        const double thickness = entries[slot].thicknessMeters;
        if (key == 0U || !(thickness > 0.0)) {
            continue;
        }
        const double density = crustalSurface::speciesReferenceDensity(lookup, key);
        const double speciesMassPerArea = thickness * density;
        if (crustalSurface::isSpeciesBuoyantEndmember(lookup, key, mantleDensity)) {
            buoyantMassPerArea += speciesMassPerArea;
            fractions.buoyantThicknessMeters += thickness;
        } else if (density >= mantleDensity) {
            denseMassPerArea += speciesMassPerArea;
        } else {
            otherMassPerArea += speciesMassPerArea;
        }
    }
    const double totalMassPerArea = buoyantMassPerArea + denseMassPerArea + otherMassPerArea;
    if (totalMassPerArea > 0.0) {
        const double inverseTotal = 1.0 / totalMassPerArea;
        fractions.buoyantMassFraction = buoyantMassPerArea * inverseTotal;
        fractions.denseNonBuoyantMassFraction = denseMassPerArea * inverseTotal;
        fractions.otherCrustMassFraction = otherMassPerArea * inverseTotal;
    }
    return fractions;
}

} // namespace detail

inline void tagTopBuoyantContinentCohorts(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                          const crustalSurface::SpeciesPropertyLookup& lookup,
                                          crustalSurface::CrustalSurfaceState& stateInOut,
                                          ContinentCohortTrackingSession& sessionInOut) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || !crustalSurface::isCrustalProvenanceActive(stateInOut.provenanceState, cellCount)) {
        return;
    }

    constexpr double buoyantContinentThresholdMeters = 5000.0;
    const double mantleDensity = lookup.defaultMantleDensityKilogramsPerCubicMeter;
    std::vector<double> buoyantThicknessMeters(cellCount, 0.0);
    std::vector<double> upperCrustBuoyantMassKilograms(cellCount, 0.0);
    double peakBuoyantMeters = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double thickness = crustalSurface::computeCellBuoyantDifferentiatedThicknessMeters(
            stateInOut, lookup, cellIndex, mantleDensity);
        buoyantThicknessMeters[cellIndex] = thickness;
        peakBuoyantMeters = std::max(peakBuoyantMeters, thickness);
        const auto upperFractions = detail::computeLayerSpeciesClassFractions(
            stateInOut, lookup, crustalSurface::upperCrustLayerIndex, cellIndex, mantleDensity);
        const double upperProvenanceMass =
            std::max(stateInOut.provenanceState.reservoirs[crustalSurface::provenanceUpperCrustReservoirIndex]
                         .extractionMassKilograms[cellIndex],
                     0.0);
        upperCrustBuoyantMassKilograms[cellIndex] = upperProvenanceMass * upperFractions.buoyantMassFraction;
    }
    sessionInOut.peakBuoyantThicknessAtTagStepMeters = peakBuoyantMeters;

    struct ConnectedComponent {
        std::vector<std::uint32_t> cells;
        double totalMassKilograms = 0.0;
        std::uint32_t minimumCellIndex = 0U;
    };

    std::vector<std::uint8_t> visited(cellCount, 0U);
    std::vector<ConnectedComponent> components;
    std::queue<std::uint32_t> frontier;

    for (std::uint32_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
        if (visited[seedCell] != 0U || !(buoyantThicknessMeters[seedCell] > buoyantContinentThresholdMeters)) {
            continue;
        }
        ConnectedComponent component{};
        component.minimumCellIndex = seedCell;
        world::CompensatedSum componentMassSum{};
        visited[seedCell] = 1U;
        frontier.push(seedCell);
        while (!frontier.empty()) {
            const std::uint32_t currentCell = frontier.front();
            frontier.pop();
            component.cells.push_back(currentCell);
            component.minimumCellIndex = std::min(component.minimumCellIndex, currentCell);
            const double cellTagMass =
                (sessionInOut.taggingMode == CohortTaggingMode::BuoyantUpperCrustOnly)
                    ? upperCrustBuoyantMassKilograms[currentCell]
                    : std::max(stateInOut.provenanceState.extractionMassKilograms[currentCell], 0.0);
            world::accumulate(componentMassSum, cellTagMass);
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
                if (visited[neighbor] == 0U && buoyantThicknessMeters[neighbor] > buoyantContinentThresholdMeters) {
                    visited[neighbor] = 1U;
                    frontier.push(neighbor);
                }
            }
        }
        component.totalMassKilograms = world::combined(componentMassSum);
        if (component.totalMassKilograms > 0.0) {
            components.push_back(std::move(component));
        }
    }

    std::ranges::sort(components, [](const ConnectedComponent& left, const ConnectedComponent& right) noexcept {
        if (left.totalMassKilograms != right.totalMassKilograms) {
            return left.totalMassKilograms > right.totalMassKilograms;
        }
        return left.minimumCellIndex < right.minimumCellIndex;
    });

    sessionInOut.totalBuoyantComponentsFoundAtTagStep = components.size();
    sessionInOut.cohortsOffStateBeforeVerificationStep = stateInOut;
    sessionInOut.initialCohortMassesKilograms.clear();

    const std::size_t selectedCount = std::min<std::size_t>(components.size(), sessionInOut.maximumCohortCount);
    if (sessionInOut.taggingMode == CohortTaggingMode::BuoyantUpperCrustOnly) {
        std::vector<double> upperCellCohortMasses(cellCount, 0.0);
        for (std::size_t index = 0U; index < selectedCount; ++index) {
            std::ranges::fill(upperCellCohortMasses, 0.0);
            world::CompensatedSum initialSum{};
            for (std::uint32_t cellIndex : components[index].cells) {
                const double mass = std::max(upperCrustBuoyantMassKilograms[cellIndex], 0.0);
                upperCellCohortMasses[cellIndex] = mass;
                world::accumulate(initialSum, mass);
            }
            static_cast<void>(crustalSurface::registerProvenanceCohortForReservoir(
                stateInOut.provenanceState, crustalSurface::provenanceUpperCrustReservoirIndex, upperCellCohortMasses));
            sessionInOut.initialCohortMassesKilograms.push_back(world::combined(initialSum));
        }
    } else {
        std::array<std::vector<double>, crustalSurface::provenanceReservoirCount> perReservoirMasses{};
        for (auto& reservoirVector : perReservoirMasses) {
            reservoirVector.assign(cellCount, 0.0);
        }
        for (std::size_t index = 0U; index < selectedCount; ++index) {
            for (auto& reservoirVector : perReservoirMasses) {
                std::ranges::fill(reservoirVector, 0.0);
            }
            world::CompensatedSum initialSum{};
            for (std::uint32_t cellIndex : components[index].cells) {
                for (std::uint32_t reservoirIndex = 0U;
                     reservoirIndex < crustalSurface::provenanceSolidLayerReservoirCount; ++reservoirIndex) {
                    const double mass = std::max(
                        stateInOut.provenanceState.reservoirs[reservoirIndex].extractionMassKilograms[cellIndex], 0.0);
                    perReservoirMasses[reservoirIndex][cellIndex] = mass;
                    world::accumulate(initialSum, mass);
                }
            }
            const std::array<std::span<const double>, crustalSurface::provenanceReservoirCount> spans{
                perReservoirMasses[0], perReservoirMasses[1], perReservoirMasses[2], perReservoirMasses[3]};
            static_cast<void>(crustalSurface::registerProvenanceCohortByReservoirs(stateInOut.provenanceState, spans));
            sessionInOut.initialCohortMassesKilograms.push_back(world::combined(initialSum));
        }
    }
    sessionInOut.cohortsTagged = true;
}

[[nodiscard]] inline std::vector<ContinentCohortFateRow> evaluateContinentCohortFateRows(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const crustalSurface::SpeciesPropertyLookup& lookup,
    const crustalSurface::CrustalSurfaceState& state, ContinentCohortTrackingSession& sessionInOut) {
    std::vector<ContinentCohortFateRow> rows;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto& provenance = state.provenanceState;
    if (!sessionInOut.cohortsTagged || !crustalSurface::isCrustalProvenanceActive(provenance, cellCount)) {
        return rows;
    }

    const double mantleDensity = lookup.defaultMantleDensityKilogramsPerCubicMeter;
    // Compute species class fractions separately per solid crustal reservoir [0..2] so dense lower-crust rock never
    // contaminates upper-crust buoyant cohort stock diagnostics.
    std::array<std::vector<detail::LayerSpeciesClassFractions>, crustalSurface::provenanceSolidLayerReservoirCount>
        perReservoirFractions{};
    for (std::uint32_t reservoirIndex = 0U; reservoirIndex < crustalSurface::provenanceSolidLayerReservoirCount;
         ++reservoirIndex) {
        perReservoirFractions[reservoirIndex].resize(cellCount);
        const std::uint32_t stratigraphyLayer = reservoirIndex + 1U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            perReservoirFractions[reservoirIndex][cellIndex] =
                detail::computeLayerSpeciesClassFractions(state, lookup, stratigraphyLayer, cellIndex, mantleDensity);
        }
    }

    constexpr double buoyantContinentThresholdMeters = 5000.0;
    std::vector<std::uint8_t> qualifyingMask(cellCount, 0U);
    std::vector<std::uint8_t> visited(cellCount, 0U);
    std::queue<std::uint32_t> frontier;
    rows.reserve(provenance.cohortCount);

    for (std::uint32_t cohortIndex = 0U; cohortIndex < provenance.cohortCount; ++cohortIndex) {
        const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
        world::CompensatedSum liveBuoyantSum{};
        world::CompensatedSum liveOtherSum{};
        world::CompensatedSum liveDenseStockSum{};
        world::CompensatedSum liveMobileFluidSum{};
        std::uint32_t cellsExceedingFiveKilometers = 0U;
        double peakCohortThicknessMeters = 0.0;
        std::ranges::fill(qualifyingMask, 0U);

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            double cellCohortBuoyantThickness = 0.0;
            for (std::uint32_t reservoirIndex = 0U; reservoirIndex < crustalSurface::provenanceSolidLayerReservoirCount;
                 ++reservoirIndex) {
                const auto& reservoir = provenance.reservoirs[reservoirIndex];
                const double layerCohortMass = reservoir.cohortMassesKilograms[rowOffset + cellIndex];
                if (!(layerCohortMass > 0.0)) {
                    continue;
                }
                const auto& fractions = perReservoirFractions[reservoirIndex][cellIndex];
                world::accumulate(liveBuoyantSum, layerCohortMass * fractions.buoyantMassFraction);
                world::accumulate(liveOtherSum, layerCohortMass * fractions.otherCrustMassFraction);
                world::accumulate(liveDenseStockSum, layerCohortMass * fractions.denseNonBuoyantMassFraction);

                const double layerDenominator = std::max(reservoir.extractionMassKilograms[cellIndex], layerCohortMass);
                if (layerDenominator > 0.0) {
                    cellCohortBuoyantThickness +=
                        fractions.buoyantThicknessMeters * (layerCohortMass / layerDenominator);
                }
            }
            const double mobileCohortMass =
                provenance.reservoirs[crustalSurface::provenanceMobileSurfaceFluidReservoirIndex]
                    .cohortMassesKilograms[rowOffset + cellIndex];
            if (mobileCohortMass > 0.0) {
                world::accumulate(liveMobileFluidSum, mobileCohortMass);
            }

            peakCohortThicknessMeters = std::max(peakCohortThicknessMeters, cellCohortBuoyantThickness);
            if (cellCohortBuoyantThickness > buoyantContinentThresholdMeters) {
                qualifyingMask[cellIndex] = 1U;
                ++cellsExceedingFiveKilometers;
            }
        }

        double largestConnectedMass = 0.0;
        if (cellsExceedingFiveKilometers > 0U) {
            std::ranges::fill(visited, 0U);
            for (std::uint32_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
                if (qualifyingMask[seedCell] == 0U || visited[seedCell] != 0U) {
                    continue;
                }
                world::CompensatedSum componentMass{};
                visited[seedCell] = 1U;
                frontier.push(seedCell);
                while (!frontier.empty()) {
                    const std::uint32_t current = frontier.front();
                    frontier.pop();
                    for (std::uint32_t reservoirIndex = 0U;
                         reservoirIndex < crustalSurface::provenanceSolidLayerReservoirCount; ++reservoirIndex) {
                        const double layerCohortMass =
                            provenance.reservoirs[reservoirIndex].cohortMassesKilograms[rowOffset + current];
                        world::accumulate(componentMass,
                                          layerCohortMass *
                                              perReservoirFractions[reservoirIndex][current].buoyantMassFraction);
                    }
                    const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[current];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[current][slot];
                        if (qualifyingMask[neighbor] != 0U && visited[neighbor] == 0U) {
                            visited[neighbor] = 1U;
                            frontier.push(neighbor);
                        }
                    }
                }
                largestConnectedMass = std::max(largestConnectedMass, world::combined(componentMass));
            }
        }

        ContinentCohortFateRow row{};
        row.cohortIdentifier = cohortIndex;
        row.initialMassKilograms = (cohortIndex < sessionInOut.initialCohortMassesKilograms.size())
                                       ? sessionInOut.initialCohortMassesKilograms[cohortIndex]
                                       : 0.0;
        row.liveBuoyantCrustMassKilograms = world::combined(liveBuoyantSum);
        row.liveOtherCrustMassKilograms = world::combined(liveOtherSum);
        row.liveDenseNonBuoyantStockMassKilograms = world::combined(liveDenseStockSum);
        row.liveMobileFluidMassKilograms = world::combined(liveMobileFluidSum);
        row.subductedMassKilograms = provenance.subductedToMantleMassKilograms[cohortIndex];
        row.delaminatedMassKilograms = provenance.delaminatedToMantleMassKilograms[cohortIndex];
        row.ablatedMassKilograms = provenance.ablatedMassKilograms[cohortIndex];
        row.cumulativePetrologyConvertedNonBuoyantMassKilograms =
            provenance.petrologyConvertedNonBuoyantMassKilograms[cohortIndex];
        const double accountedMass = row.liveBuoyantCrustMassKilograms + row.liveOtherCrustMassKilograms +
                                     row.liveDenseNonBuoyantStockMassKilograms + row.liveMobileFluidMassKilograms +
                                     row.subductedMassKilograms + row.delaminatedMassKilograms +
                                     row.ablatedMassKilograms;
        row.residualMassKilograms = row.initialMassKilograms - accountedMass;
        row.largestConnectedMassKilograms = largestConnectedMass;
        row.cellsExceedingFiveKilometers = cellsExceedingFiveKilometers;
        row.peakBuoyantThicknessMeters = peakCohortThicknessMeters;

        if (row.initialMassKilograms > 0.0) {
            sessionInOut.maximumResidualRelativeError =
                std::max(sessionInOut.maximumResidualRelativeError,
                         std::abs(row.residualMassKilograms) / row.initialMassKilograms);
        }
        rows.push_back(row);
    }
    return rows;
}

inline void evaluateAndPrintContinentCohortFateTable(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                     const crustalSurface::SpeciesPropertyLookup& lookup,
                                                     const crustalSurface::CrustalSurfaceState& state,
                                                     ContinentCohortTrackingSession& sessionInOut,
                                                     double elapsedMillionYears, std::uint32_t stepIndex) {
    const auto rows = evaluateContinentCohortFateRows(surfaceGrid, lookup, state, sessionInOut);
    if (rows.empty()) {
        return;
    }

    const char* modeLabel =
        (sessionInOut.taggingMode == CohortTaggingMode::BuoyantUpperCrustOnly) ? "buoyantUpperCrust" : "wholeColumn";
    std::printf(
        "[Seed 42 L=5/L=7 Cohort Fate Accounting @ %.2f Myr (step %u) | mode=%s tagged=%u/%zu peakH@21=%.1f m]\n"
        "cohort_id | initial_kg | live_light_kg | live_other_kg  | live_dense_kg  | live_fluid_kg | subducted_kg | "
        "delaminated_kg | ablated_kg | petrology_conv_kg | residual_kg | largest_connected_kg | cells_gt_5km | "
        "peak_H_m\n",
        elapsedMillionYears, stepIndex, modeLabel, state.provenanceState.cohortCount,
        sessionInOut.totalBuoyantComponentsFoundAtTagStep, sessionInOut.peakBuoyantThicknessAtTagStepMeters);

    for (const auto& row : rows) {
        std::printf("%9u | %10.3e | %13.3e | %14.3e | %14.3e | %13.3e | %12.3e | %14.3e | %10.3e | %17.3e | %+11.2e | "
                    "%20.3e | %12u | %8.1f\n",
                    row.cohortIdentifier, row.initialMassKilograms, row.liveBuoyantCrustMassKilograms,
                    row.liveOtherCrustMassKilograms, row.liveDenseNonBuoyantStockMassKilograms,
                    row.liveMobileFluidMassKilograms, row.subductedMassKilograms, row.delaminatedMassKilograms,
                    row.ablatedMassKilograms, row.cumulativePetrologyConvertedNonBuoyantMassKilograms,
                    row.residualMassKilograms, row.largestConnectedMassKilograms, row.cellsExceedingFiveKilometers,
                    row.peakBuoyantThicknessMeters);
    }
    std::fflush(stdout);
}

} // namespace derivean::simulation::test
