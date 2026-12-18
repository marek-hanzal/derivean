// Cohesive Seed 42 continent cohort fate accounting harness (~305 lines): tags top connected buoyant differentiated
// crust components (H > 5 km) in passive CrustalProvenanceState, verifies bitwise cohorts OFF == ON observer
// independence, and prints the exact 12-column disjoint mass balance table across 21 -> 35 -> 50 Myr.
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
#include <vector>

namespace derivean::simulation::test {

struct ContinentCohortFateRow {
    std::uint32_t cohortIdentifier = 0U;
    double initialMassKilograms = 0.0;
    double lightCrustMassKilograms = 0.0;
    double otherCrustMassKilograms = 0.0;
    double subductedMassKilograms = 0.0;
    double delaminatedMassKilograms = 0.0;
    double ablatedMassKilograms = 0.0;
    double petrologyNonBuoyantMassKilograms = 0.0;
    double residualMassKilograms = 0.0;
    double largestConnectedMassKilograms = 0.0;
    std::uint32_t cellsExceedingFiveKilometers = 0U;
    double peakBuoyantThicknessMeters = 0.0;
};

struct ContinentCohortTrackingSession {
    std::uint32_t tagStepIndex = 21U;
    std::uint32_t maximumCohortCount = 6U;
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
    double peakBuoyantMeters = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double thickness = crustalSurface::computeCellBuoyantDifferentiatedThicknessMeters(
            stateInOut, lookup, cellIndex, mantleDensity);
        buoyantThicknessMeters[cellIndex] = thickness;
        peakBuoyantMeters = std::max(peakBuoyantMeters, thickness);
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
            world::accumulate(componentMassSum, stateInOut.provenanceState.extractionMassKilograms[currentCell]);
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
    std::vector<double> cellCohortMasses(cellCount, 0.0);
    for (std::size_t index = 0U; index < selectedCount; ++index) {
        std::ranges::fill(cellCohortMasses, 0.0);
        world::CompensatedSum initialSum{};
        for (std::uint32_t cellIndex : components[index].cells) {
            const double mass = std::max(stateInOut.provenanceState.extractionMassKilograms[cellIndex], 0.0);
            cellCohortMasses[cellIndex] = mass;
            world::accumulate(initialSum, mass);
        }
        static_cast<void>(crustalSurface::registerProvenanceCohort(stateInOut.provenanceState, cellCohortMasses));
        sessionInOut.initialCohortMassesKilograms.push_back(world::combined(initialSum));
    }
    sessionInOut.cohortsTagged = true;
}

inline void evaluateAndPrintContinentCohortFateTable(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                     const crustalSurface::SpeciesPropertyLookup& lookup,
                                                     const crustalSurface::CrustalSurfaceState& state,
                                                     ContinentCohortTrackingSession& sessionInOut,
                                                     double elapsedMillionYears, std::uint32_t stepIndex) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto& provenance = state.provenanceState;
    if (!sessionInOut.cohortsTagged || !crustalSurface::isCrustalProvenanceActive(provenance, cellCount)) {
        return;
    }

    const double radiusMeters = std::max(state.planetRadiusMeters, 1.0);
    const double radiusSquared = radiusMeters * radiusMeters;
    const double mantleDensity = lookup.defaultMantleDensityKilogramsPerCubicMeter;

    std::vector<double> cellBuoyantThicknessMeters(cellCount, 0.0);
    std::vector<double> cellBuoyantMassFraction(cellCount, 0.0);
    std::vector<double> cellNonBuoyantMassFraction(cellCount, 0.0);
    std::vector<double> cellOtherCrustMassFraction(cellCount, 1.0);
    std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey> entries{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        double buoyantMass = 0.0;
        double nonBuoyantMass = 0.0;
        double otherCrustMass = 0.0;
        double buoyantThickness = 0.0;
        for (std::uint32_t layerIndex = crustalSurface::lowerCrustLayerIndex;
             layerIndex < crustalSurface::crustalStratigraphyLayerCount; ++layerIndex) {
            if (!(state.layerThicknessMeters[layerIndex][cellIndex] > 0.0F)) {
                continue;
            }
            const std::uint32_t entryCount =
                crustalSurface::readLayerSpeciesThicknesses(state, layerIndex, cellIndex, entries);
            for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
                const std::uint8_t key = entries[slot].speciesKey;
                const double thickness = entries[slot].thicknessMeters;
                if (key == 0U || !(thickness > 0.0)) {
                    continue;
                }
                const double density = crustalSurface::speciesReferenceDensity(lookup, key);
                const double speciesMass = thickness * cellArea * density;
                if (crustalSurface::isSpeciesBuoyantEndmember(lookup, key, mantleDensity)) {
                    buoyantMass += speciesMass;
                    buoyantThickness += thickness;
                } else if (density >= mantleDensity) {
                    nonBuoyantMass += speciesMass;
                } else {
                    otherCrustMass += speciesMass;
                }
            }
        }
        cellBuoyantThicknessMeters[cellIndex] = buoyantThickness;
        const double totalMass = buoyantMass + nonBuoyantMass + otherCrustMass;
        if (totalMass > 0.0) {
            const double inverseTotalMass = 1.0 / totalMass;
            cellBuoyantMassFraction[cellIndex] = buoyantMass * inverseTotalMass;
            cellNonBuoyantMassFraction[cellIndex] = nonBuoyantMass * inverseTotalMass;
            cellOtherCrustMassFraction[cellIndex] = otherCrustMass * inverseTotalMass;
        }
    }

    std::printf("[Seed 42 L=5/L=7 Cohort Fate Accounting @ %.2f Myr (step %u) | tagged=%u/%zu peakH@21=%.1f m]\n"
                "cohort_id | initial_kg | light_kg   | other_crust_kg | subducted_kg | delaminated_kg | ablated_kg | "
                "petrology_nonbuoyant_kg | residual_kg | largest_connected_kg | cells_gt_5km | peak_H_m\n",
                elapsedMillionYears, stepIndex, provenance.cohortCount,
                sessionInOut.totalBuoyantComponentsFoundAtTagStep, sessionInOut.peakBuoyantThicknessAtTagStepMeters);

    constexpr double buoyantContinentThresholdMeters = 5000.0;
    std::vector<std::uint8_t> qualifyingMask(cellCount, 0U);
    std::vector<std::uint8_t> visited(cellCount, 0U);
    std::queue<std::uint32_t> frontier;

    for (std::uint32_t cohortIndex = 0U; cohortIndex < provenance.cohortCount; ++cohortIndex) {
        const std::size_t rowOffset = static_cast<std::size_t>(cohortIndex) * cellCount;
        world::CompensatedSum lightSum{};
        world::CompensatedSum otherSum{};
        world::CompensatedSum nonBuoyantSum{};
        std::uint32_t cellsExceedingFiveKilometers = 0U;
        double peakCohortThicknessMeters = 0.0;
        std::ranges::fill(qualifyingMask, 0U);

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double cohortMass = provenance.cohortMassesKilograms[rowOffset + cellIndex];
            if (!(cohortMass > 0.0)) {
                continue;
            }
            world::accumulate(lightSum, cohortMass * cellBuoyantMassFraction[cellIndex]);
            world::accumulate(otherSum, cohortMass * cellOtherCrustMassFraction[cellIndex]);
            world::accumulate(nonBuoyantSum, cohortMass * cellNonBuoyantMassFraction[cellIndex]);

            const double denominatorMass = std::max(provenance.extractionMassKilograms[cellIndex], cohortMass);
            const double cohortBuoyantThickness =
                (denominatorMass > 0.0) ? (cellBuoyantThicknessMeters[cellIndex] * (cohortMass / denominatorMass))
                                        : 0.0;
            peakCohortThicknessMeters = std::max(peakCohortThicknessMeters, cohortBuoyantThickness);
            if (cohortBuoyantThickness > buoyantContinentThresholdMeters) {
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
                    world::accumulate(componentMass, provenance.cohortMassesKilograms[rowOffset + current]);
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

        const double initialMass = (cohortIndex < sessionInOut.initialCohortMassesKilograms.size())
                                       ? sessionInOut.initialCohortMassesKilograms[cohortIndex]
                                       : 0.0;
        const double lightMass = world::combined(lightSum);
        const double otherMass = world::combined(otherSum);
        const double subductedMass = provenance.subductedToMantleMassKilograms[cohortIndex];
        const double delaminatedMass = provenance.delaminatedToMantleMassKilograms[cohortIndex];
        const double ablatedMass = provenance.ablatedMassKilograms[cohortIndex];
        const double nonBuoyantMass = world::combined(nonBuoyantSum);
        const double accountedMass =
            lightMass + otherMass + subductedMass + delaminatedMass + ablatedMass + nonBuoyantMass;
        const double residualMass = initialMass - accountedMass;
        if (initialMass > 0.0) {
            sessionInOut.maximumResidualRelativeError =
                std::max(sessionInOut.maximumResidualRelativeError, std::abs(residualMass) / initialMass);
        }

        std::printf("%9u | %10.3e | %10.3e | %14.3e | %12.3e | %14.3e | %10.3e | %23.3e | %+11.2e | %20.3e | %12u | "
                    "%8.1f\n",
                    cohortIndex, initialMass, lightMass, otherMass, subductedMass, delaminatedMass, ablatedMass,
                    nonBuoyantMass, residualMass, largestConnectedMass, cellsExceedingFiveKilometers,
                    peakCohortThicknessMeters);
    }
    std::fflush(stdout);
}

} // namespace derivean::simulation::test
