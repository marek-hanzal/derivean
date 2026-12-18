// Cohesive Zalesak (1979) Flux-Corrected Transport rigid-rotation round-trip contract suite (~560 lines): compares
// BEFORE (legacy 1st-order Euler Van Leer MUSCL) vs AFTER (4th-order SSP-RK3 + Zalesak FCT) on L=7 constant,
// multi-width Gaussian, and sharp multi-species circular block profiles, plus L=4 1T == 4T and provenance checks.
#pragma once

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/AdvectStratigraphyFluxCorrected.hpp"
#include "crustal-surface/fn/BuildAdvectionStencil.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::test {
namespace detail {

[[nodiscard]] inline std::vector<double> buildExactRigidRotationEdgeNormalSpeeds(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
    const core::Vector3Double& angularVelocityRadiansPerSecond, double& maximumRelativeDivergenceOut) {
    const std::size_t edgeCount = surfaceGrid.edges.size();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    std::vector<double> edgeNormalSpeeds(edgeCount, 0.0);
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = surfaceGrid.edges[edgeIndex];
        const auto& firstDirection = surfaceGrid.cellDirections[edge.firstCellIndex];
        const double orientationSign =
            (core::computeDotProduct(core::computeCrossProduct(edge.voronoiStartDirection, edge.voronoiEndDirection),
                                     firstDirection) >= 0.0)
                ? 1.0
                : -1.0;
        const core::Vector3Double chord = core::subtractVectors(edge.voronoiEndDirection, edge.voronoiStartDirection);
        const double volumeFluxRate =
            orientationSign * radiusSquared * core::computeDotProduct(angularVelocityRadiansPerSecond, chord);
        const double edgeLengthMeters = planetRadiusMeters * edge.edgeArcRadians;
        edgeNormalSpeeds[edgeIndex] = (edgeLengthMeters > 0.0) ? (volumeFluxRate / edgeLengthMeters) : 0.0;
    }

    maximumRelativeDivergenceOut = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
        double netFluxRate = 0.0;
        double absoluteFluxRate = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
            const double edgeSign = static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]);
            const double edgeFlux = edgeSign * edgeNormalSpeeds[edgeIndex] * planetRadiusMeters *
                                    surfaceGrid.edges[edgeIndex].edgeArcRadians;
            netFluxRate += edgeFlux;
            absoluteFluxRate += std::abs(edgeFlux);
        }
        if (absoluteFluxRate > 0.0) {
            maximumRelativeDivergenceOut =
                std::max(maximumRelativeDivergenceOut, std::abs(netFluxRate) / absoluteFluxRate);
        }
    }
    return edgeNormalSpeeds;
}

// Independent legacy 1st-order Euler Van Leer (1979) MUSCL gather reference matching the pre-Phase-4G-6k-a kernel
// for side-by-side BEFORE vs AFTER benchmarking on identical meshes and edge velocities.
inline void runLegacyVanLeerGatherSubstep(const crustalSurface::PrecomputedAdvectionStencil& stencil,
                                          std::uint32_t cellCount, std::size_t edgeCount,
                                          std::vector<double>& thicknessInOut, std::vector<double>& gradientEast,
                                          std::vector<double>& gradientNorth, std::vector<double>& requestedEdgeVolumes,
                                          std::vector<double>& donorScales, std::vector<double>& scaledOutflows,
                                          std::vector<double>& nextThickness, core::WorkQueue* workQueue) {
    crustalSurface::dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellThickness = std::max(thicknessInOut[cellIndex], 0.0);
                const std::uint8_t neighborCount = stencil.gradientNeighborCounts[cellIndex];
                const auto* terms = stencil.gradientNeighborTerms.data() +
                                    (cellIndex * crustalSurface::maximumAdvectionNeighborsPerCell);
                double eastSum = 0.0;
                double northSum = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const double difference =
                        std::max(thicknessInOut[terms[slot].neighborCellIndex], 0.0) - cellThickness;
                    eastSum += terms[slot].weightEastPerMeter * difference;
                    northSum += terms[slot].weightNorthPerMeter * difference;
                }
                gradientEast[cellIndex] = eastSum;
                gradientNorth[cellIndex] = northSum;
            }
        });
    crustalSurface::dispatchStratigraphyAdvectionChunks(
        edgeCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double flowArea = stencil.edgeFlowAreaSquareMeters[edgeIndex];
                if (!(flowArea > 0.0)) {
                    requestedEdgeVolumes[edgeIndex] = 0.0;
                    continue;
                }
                const std::uint32_t donor = stencil.edgeDonorCells[edgeIndex];
                const double donorThickness = std::max(thicknessInOut[donor], 0.0);
                if (!(donorThickness > 0.0)) {
                    requestedEdgeVolumes[edgeIndex] = 0.0;
                    continue;
                }
                const std::uint32_t receiver = stencil.edgeReceiverCells[edgeIndex];
                const double downwindJump = std::max(thicknessInOut[receiver], 0.0) - donorThickness;
                const double centeredJump = (gradientEast[donor] * stencil.edgeDonorToReceiverEastMeters[edgeIndex]) +
                                            (gradientNorth[donor] * stencil.edgeDonorToReceiverNorthMeters[edgeIndex]);
                const double upwindJump = (2.0 * centeredJump) - downwindJump;
                double limitedHalfSlope = 0.0;
                if (upwindJump * downwindJump > 0.0) {
                    limitedHalfSlope = (upwindJump * downwindJump) / (upwindJump + downwindJump);
                }
                const double reconstructed =
                    std::clamp(donorThickness + (stencil.edgeCharacteristicFactors[edgeIndex] * limitedHalfSlope), 0.0,
                               2.0 * donorThickness);
                requestedEdgeVolumes[edgeIndex] = flowArea * reconstructed;
            }
        });
    crustalSurface::dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const std::uint8_t outgoingCount = stencil.outgoingCounts[cellIndex];
                const double availableVolume =
                    std::max(thicknessInOut[cellIndex], 0.0) * stencil.cellAreaSquareMeters[cellIndex];
                if (outgoingCount == 0U || !(availableVolume > 0.0)) {
                    donorScales[cellIndex] = (outgoingCount == 0U) ? 1.0 : 0.0;
                    scaledOutflows[cellIndex] = 0.0;
                    continue;
                }
                const std::uint32_t* outgoing =
                    stencil.outgoingEdges.data() + (cellIndex * crustalSurface::maximumAdvectionNeighborsPerCell);
                double requested = 0.0;
                for (std::uint8_t slot = 0U; slot < outgoingCount; ++slot) {
                    requested += requestedEdgeVolumes[outgoing[slot]];
                }
                const double maximumSafe = 0.95 * availableVolume;
                const double scale = (requested > maximumSafe && requested > 0.0) ? (maximumSafe / requested) : 1.0;
                donorScales[cellIndex] = scale;
                scaledOutflows[cellIndex] = scale * requested;
            }
        });
    crustalSurface::dispatchStratigraphyAdvectionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double inverseArea = stencil.inverseCellAreaPerSquareMeter[cellIndex];
                double updated = std::max(0.0, thicknessInOut[cellIndex] - (scaledOutflows[cellIndex] * inverseArea));
                const std::uint8_t incomingCount = stencil.incomingCounts[cellIndex];
                const std::uint32_t* incoming =
                    stencil.incomingEdges.data() + (cellIndex * crustalSurface::maximumAdvectionNeighborsPerCell);
                for (std::uint8_t slot = 0U; slot < incomingCount; ++slot) {
                    const std::uint32_t edgeIndex = incoming[slot];
                    updated += (donorScales[stencil.edgeDonorCells[edgeIndex]] * requestedEdgeVolumes[edgeIndex]) *
                               inverseArea;
                }
                nextThickness[cellIndex] = updated;
            }
        });
    thicknessInOut.swap(nextThickness);
}

} // namespace detail

// Verifies Zalesak (1979) multidimensional Flux-Corrected Transport + Shu & Osher (1988) SSP-RK3 on L7 rigid-rotation
// round-trip (25 Myr forward + 25 Myr reverse at 2 cm/yr across poles and pentagons): exact constant field (< 1e-12),
// 50/100/200/400 km Gaussians + 35 km multi-species continental block BEFORE vs AFTER, zero overshoot, < 1e-13 flux
// conservation, provenance conservation + observer independence, and 1T == 4T bitwise determinism.
inline void checkZalesakFluxCorrectedAdvectionContracts(int& failures) {
    constexpr std::uint32_t surfaceLevel = 7U;
    constexpr double planetRadiusMeters = 6371000.0;
    constexpr double equatorSpeedMetersPerSecond = 0.02 / chronology::secondsPerJulianYear;
    constexpr double legDurationSeconds = 25.0e6 * chronology::secondsPerJulianYear;
    constexpr double constantFieldMeters = 10000.0;

    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
    requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                               "Zalesak FCT contract acquires L=7 Voronoi sphere grid");
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }

    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t edgeCount = surfaceGrid.edges.size();
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto mantleKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent);
    core::WorkQueue workQueue{4U};

    // Rigid rotation around +Y axis: great circle y=0 moves at 2 cm/yr across North/South Poles and pentagons.
    const core::Vector3Double angularVelocity{0.0, equatorSpeedMetersPerSecond / planetRadiusMeters, 0.0};
    double maximumRelativeDivergence = 0.0;
    const std::vector<double> forwardEdgeSpeeds = detail::buildExactRigidRotationEdgeNormalSpeeds(
        surfaceGrid, planetRadiusMeters, angularVelocity, maximumRelativeDivergence);
    std::vector<double> reverseEdgeSpeeds(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        reverseEdgeSpeeds[edgeIndex] = -forwardEdgeSpeeds[edgeIndex];
    }
    requireSimulationCondition(failures, maximumRelativeDivergence < 1.0e-14,
                               "Arc-integrated rigid-rotation edge velocities are divergence-free (< 1e-14)");

    double maximumLegCourant = 0.0;
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        double outflowRate = 0.0;
        const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
            const double outwardSpeed =
                static_cast<double>(surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot]) * forwardEdgeSpeeds[edgeIndex];
            if (outwardSpeed > 0.0) {
                outflowRate += outwardSpeed * planetRadiusMeters * surfaceGrid.edges[edgeIndex].edgeArcRadians;
            }
        }
        maximumLegCourant = std::max(maximumLegCourant, (outflowRate * legDurationSeconds) / cellArea);
    }
    const crustalSurface::CrustalSurfaceConfiguration configuration{};
    const std::uint32_t substepsPerLeg = static_cast<std::uint32_t>(
        std::max(1.0, std::ceil(maximumLegCourant / configuration.maximumAdvectionCourantNumber)));
    const double substepDurationSeconds = legDurationSeconds / static_cast<double>(substepsPerLeg);
    const auto forwardStencil = crustalSurface::buildPrecomputedAdvectionStencil(
        surfaceGrid, planetRadiusMeters, forwardEdgeSpeeds, substepDurationSeconds, &workQueue);
    const auto reverseStencil = crustalSurface::buildPrecomputedAdvectionStencil(
        surfaceGrid, planetRadiusMeters, reverseEdgeSpeeds, substepDurationSeconds, &workQueue);

    struct FeatureDescriptor {
        const char* label;
        core::Vector3Double center;
        double peakMeters;
        double widthMeters;
        bool isSharpBlock;
    };

    const auto directionOnPrimeMeridian = [](double degrees) noexcept {
        const double radians = degrees * (std::numbers::pi / 180.0);
        return core::Vector3Double{std::cos(radians), 0.0, std::sin(radians)};
    };
    const std::array<FeatureDescriptor, 5U> features{{
        {"gauss50km", directionOnPrimeMeridian(234.0), 12000.0, 50000.0, false},
        {"gauss100km", directionOnPrimeMeridian(162.0), 12000.0, 100000.0, false},
        {"gauss200km_pole", directionOnPrimeMeridian(90.0), 12000.0, 200000.0, false},
        {"gauss400km", directionOnPrimeMeridian(306.0), 12000.0, 400000.0, false},
        {"block35km_R400", directionOnPrimeMeridian(18.0), 35000.0, 400000.0, true},
    }};

    crustalSurface::CrustalSurfaceState state{};
    state.subdivisionLevel = surfaceLevel;
    state.mantleSubdivisionLevel = surfaceLevel - 2U;
    state.cellCount = cellCount;
    state.planetRadiusMeters = planetRadiusMeters;
    for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        state.layerThicknessMeters[layer].assign(cellCount, 0.0F);
        state.layerPrimarySpeciesKeys[layer].assign(cellCount, mantleKey);
        state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }
    state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(cellCount,
                                                                            static_cast<float>(constantFieldMeters));
    state.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex].assign(cellCount, basaltKey);
    state.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(cellCount, felsicKey);

    std::vector<double> initialFeatureField(cellCount, 0.0);
    std::array<double, 5U> initialFeaturePeaks{};
    std::vector<crustalSurface::StratigraphyCellSpeciesUpdate> mixedBlockUpdates;
    double initialFelsicVolume = 0.0;
    double initialBasaltVolume = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = surfaceGrid.cellDirections[cellIndex];
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        double totalThickness = 0.0;
        bool insideMixedBlock = false;
        for (std::size_t featureIndex = 0U; featureIndex < features.size(); ++featureIndex) {
            const auto& feature = features[featureIndex];
            const double arcMeters =
                planetRadiusMeters *
                std::acos(std::clamp(core::computeDotProduct(direction, feature.center), -1.0, 1.0));
            double contribution = 0.0;
            if (feature.isSharpBlock) {
                if (arcMeters <= feature.widthMeters) {
                    contribution = feature.peakMeters;
                    insideMixedBlock = true;
                }
            } else if (arcMeters < 6.0 * feature.widthMeters) {
                const double ratio = arcMeters / feature.widthMeters;
                contribution = feature.peakMeters * std::exp(-0.5 * ratio * ratio);
            }
            if (contribution > 0.0) {
                totalThickness += contribution;
                initialFeaturePeaks[featureIndex] = std::max(initialFeaturePeaks[featureIndex], contribution);
            }
        }
        initialFeatureField[cellIndex] = totalThickness;
        if (insideMixedBlock) {
            const std::array<crustalSurface::SpeciesThicknessContribution, 2U> mixture{{
                {.speciesKey = basaltKey, .thicknessMeters = 0.30 * totalThickness},
                {.speciesKey = felsicKey, .thicknessMeters = 0.70 * totalThickness},
            }};
            crustalSurface::commitLayerSpeciesComposition(state, crustalSurface::upperCrustLayerIndex, cellIndex,
                                                          mixture, mixedBlockUpdates, false);
            initialBasaltVolume += 0.30 * totalThickness * cellArea;
            initialFelsicVolume += 0.70 * totalThickness * cellArea;
        } else if (totalThickness > 0.0) {
            state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] =
                static_cast<float>(totalThickness);
            initialFelsicVolume += totalThickness * cellArea;
        }
    }
    crustalSurface::applyStratigraphyMultiSpeciesUpdates(
        state.layerMultiSpeciesInventories[crustalSurface::upperCrustLayerIndex], mixedBlockUpdates);

    // Run legacy BEFORE Van Leer baseline on the exact same initial field and stencils.
    std::vector<double> legacyField = initialFeatureField;
    std::vector<double> legacyGradientEast(cellCount, 0.0);
    std::vector<double> legacyGradientNorth(cellCount, 0.0);
    std::vector<double> legacyRequestedEdges(edgeCount, 0.0);
    std::vector<double> legacyDonorScales(cellCount, 1.0);
    std::vector<double> legacyScaledOutflows(cellCount, 0.0);
    std::vector<double> legacyNext(cellCount, 0.0);
    const auto legacyStart = std::chrono::steady_clock::now();
    for (std::uint32_t substep = 0U; substep < substepsPerLeg; ++substep) {
        detail::runLegacyVanLeerGatherSubstep(forwardStencil, cellCount, edgeCount, legacyField, legacyGradientEast,
                                              legacyGradientNorth, legacyRequestedEdges, legacyDonorScales,
                                              legacyScaledOutflows, legacyNext, &workQueue);
    }
    for (std::uint32_t substep = 0U; substep < substepsPerLeg; ++substep) {
        detail::runLegacyVanLeerGatherSubstep(reverseStencil, cellCount, edgeCount, legacyField, legacyGradientEast,
                                              legacyGradientNorth, legacyRequestedEdges, legacyDonorScales,
                                              legacyScaledOutflows, legacyNext, &workQueue);
    }
    const double legacyMillisecondsPerSubstep =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - legacyStart).count() /
        static_cast<double>(2U * substepsPerLeg);

    // Run AFTER Zalesak FCT + SSP-RK3 on constant lowerCrust + 5-feature multi-species upperCrust.
    crustalSurface::LayerAdvectionScratch scratch{};
    double maximumFluxRelativeError = 0.0;
    std::uint32_t totalSafetyActivations = 0U;
    const auto fluxCorrectedStart = std::chrono::steady_clock::now();
    for (std::uint32_t leg = 0U; leg < 2U; ++leg) {
        const auto& stencil = (leg == 0U) ? forwardStencil : reverseStencil;
        for (std::uint32_t substep = 0U; substep < substepsPerLeg; ++substep) {
            const auto constantMetrics = crustalSurface::advectLayerFluxCorrectedTransport(
                stencil, lookup, cellCount, edgeCount, crustalSurface::lowerCrustLayerIndex, state, scratch,
                &workQueue);
            const auto featureMetrics = crustalSurface::advectLayerFluxCorrectedTransport(
                stencil, lookup, cellCount, edgeCount, crustalSurface::upperCrustLayerIndex, state, scratch,
                &workQueue);
            maximumFluxRelativeError =
                std::max({maximumFluxRelativeError, constantMetrics.volumeConservationRelativeError,
                          featureMetrics.volumeConservationRelativeError});
            totalSafetyActivations +=
                constantMetrics.donorSafetyScaleActivationCount + featureMetrics.donorSafetyScaleActivationCount;
        }
    }
    const double fluxCorrectedMillisecondsPerSubstep =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - fluxCorrectedStart).count() /
        static_cast<double>(4U * substepsPerLeg);

    double maximumConstantRelativeError = 0.0;
    double minimumFeatureThickness = 1.0e30;
    double maximumFeatureThickness = -1.0e30;
    world::CompensatedSum finalFelsicVolumeSum{};
    world::CompensatedSum finalBasaltVolumeSum{};
    std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey> entries{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double constantValue =
            static_cast<double>(state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cellIndex]);
        maximumConstantRelativeError =
            std::max(maximumConstantRelativeError, std::abs(constantValue - constantFieldMeters) / constantFieldMeters);
        const double upperValue =
            static_cast<double>(state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex]);
        minimumFeatureThickness = std::min(minimumFeatureThickness, upperValue);
        maximumFeatureThickness = std::max(maximumFeatureThickness, upperValue);
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const std::uint32_t entryCount = crustalSurface::readLayerSpeciesThicknesses(
            state, crustalSurface::upperCrustLayerIndex, cellIndex, entries);
        for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
            if (entries[slot].speciesKey == felsicKey) {
                world::accumulate(finalFelsicVolumeSum, entries[slot].thicknessMeters * cellArea);
            } else if (entries[slot].speciesKey == basaltKey) {
                world::accumulate(finalBasaltVolumeSum, entries[slot].thicknessMeters * cellArea);
            }
        }
    }

    std::array<double, 5U> legacyPeaks{};
    std::array<double, 5U> fluxCorrectedPeaks{};
    std::array<double, 5U> legacyL1Errors{};
    std::array<double, 5U> fluxCorrectedL1Errors{};
    std::array<double, 5U> featureVolumes{};
    std::array<std::uint32_t, 5U> legacyShelfCells{};
    std::array<std::uint32_t, 5U> fluxCorrectedShelfCells{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = surfaceGrid.cellDirections[cellIndex];
        const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const double initialValue = initialFeatureField[cellIndex];
        const double legacyValue = legacyField[cellIndex];
        const double afterValue =
            static_cast<double>(state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex]);
        for (std::size_t featureIndex = 0U; featureIndex < features.size(); ++featureIndex) {
            const double arcMeters =
                planetRadiusMeters *
                std::acos(std::clamp(core::computeDotProduct(direction, features[featureIndex].center), -1.0, 1.0));
            if (arcMeters > 1.8e6) {
                continue;
            }
            legacyPeaks[featureIndex] = std::max(legacyPeaks[featureIndex], legacyValue);
            fluxCorrectedPeaks[featureIndex] = std::max(fluxCorrectedPeaks[featureIndex], afterValue);
            legacyL1Errors[featureIndex] += std::abs(legacyValue - initialValue) * cellArea;
            fluxCorrectedL1Errors[featureIndex] += std::abs(afterValue - initialValue) * cellArea;
            featureVolumes[featureIndex] += initialValue * cellArea;
            if (features[featureIndex].isSharpBlock) {
                const double lowThreshold = 0.10 * features[featureIndex].peakMeters;
                const double highThreshold = 0.90 * features[featureIndex].peakMeters;
                if (legacyValue > lowThreshold && legacyValue < highThreshold) {
                    ++legacyShelfCells[featureIndex];
                }
                if (afterValue > lowThreshold && afterValue < highThreshold) {
                    ++fluxCorrectedShelfCells[featureIndex];
                }
            }
        }
    }

    const double felsicDrift =
        std::abs(world::combined(finalFelsicVolumeSum) - initialFelsicVolume) / std::max(initialFelsicVolume, 1.0);
    const double basaltDrift =
        std::abs(world::combined(finalBasaltVolumeSum) - initialBasaltVolume) / std::max(initialBasaltVolume, 1.0);
    double maximumOvershootMeters = std::max(0.0, maximumFeatureThickness - 35000.0);
    for (std::size_t featureIndex = 0U; featureIndex < features.size(); ++featureIndex) {
        maximumOvershootMeters =
            std::max(maximumOvershootMeters, fluxCorrectedPeaks[featureIndex] - initialFeaturePeaks[featureIndex]);
    }

    if (currentTest.verbose) {
        std::printf("[Phase 4G-6k-a L=7 Rigid-Rotation Round-Trip (25+25 Myr @ 2 cm/yr, %u substeps/leg, div=%.2e)]\n",
                    substepsPerLeg, maximumRelativeDivergence);
        std::printf("  constant10kmRelErr=%.2e | fluxVolErr=%.2e | felsicDrift=%.2e basaltDrift=%.2e | "
                    "overshoot=%.3f m min=%.3f m | clippedCells=%u safetyAct=%u\n",
                    maximumConstantRelativeError, maximumFluxRelativeError, felsicDrift, basaltDrift,
                    maximumOvershootMeters, minimumFeatureThickness,
                    forwardStencil.donorOutflowClippedCellCount + reverseStencil.donorOutflowClippedCellCount,
                    totalSafetyActivations);
        std::printf("  runtime: BEFORE(VanLeer)=%.2f ms/substep | AFTER(Zalesak-FCT+RK3)=%.2f ms/substep\n",
                    legacyMillisecondsPerSubstep, fluxCorrectedMillisecondsPerSubstep);
        for (std::size_t featureIndex = 0U; featureIndex < features.size(); ++featureIndex) {
            const double legacyL1 = legacyL1Errors[featureIndex] / std::max(featureVolumes[featureIndex], 1.0);
            const double afterL1 = fluxCorrectedL1Errors[featureIndex] / std::max(featureVolumes[featureIndex], 1.0);
            std::printf("  %-15s | init=%.1f m | BEFORE=%.1f m (%.1f%%, L1=%.4f) | AFTER=%.1f m (%.1f%%, L1=%.4f)",
                        features[featureIndex].label, initialFeaturePeaks[featureIndex], legacyPeaks[featureIndex],
                        100.0 * legacyPeaks[featureIndex] / initialFeaturePeaks[featureIndex], legacyL1,
                        fluxCorrectedPeaks[featureIndex],
                        100.0 * fluxCorrectedPeaks[featureIndex] / initialFeaturePeaks[featureIndex], afterL1);
            if (features[featureIndex].isSharpBlock) {
                std::printf(" | shelfCells(10-90%%): %u -> %u", legacyShelfCells[featureIndex],
                            fluxCorrectedShelfCells[featureIndex]);
            }
            std::printf("\n");
        }
    }

    // Fast L4 1T == 4T bitwise parity + provenance conservation + observer independence check.
    bool singleMatchesFourBitwise = false;
    bool provenanceObserverIndependent = false;
    double provenanceCohortError = 1.0;
    if (const auto smallHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
        smallHierarchy && !smallHierarchy->gridsByLevel.empty()) {
        const auto& smallGrid = *smallHierarchy->gridsByLevel.back();
        const std::uint32_t smallCellCount = smallGrid.totalCellCount;
        const std::size_t smallEdgeCount = smallGrid.edges.size();
        double smallDivergence = 0.0;
        const auto smallSpeeds = detail::buildExactRigidRotationEdgeNormalSpeeds(smallGrid, planetRadiusMeters,
                                                                                 angularVelocity, smallDivergence);
        const auto smallStencil = crustalSurface::buildPrecomputedAdvectionStencil(
            smallGrid, planetRadiusMeters, smallSpeeds, 1.0e6 * chronology::secondsPerJulianYear, &workQueue);

        crustalSurface::CrustalSurfaceState smallSingle{};
        smallSingle.subdivisionLevel = 4U;
        smallSingle.mantleSubdivisionLevel = 2U;
        smallSingle.cellCount = smallCellCount;
        smallSingle.planetRadiusMeters = planetRadiusMeters;
        for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            smallSingle.layerThicknessMeters[layer].assign(smallCellCount, 0.0F);
            smallSingle.layerPrimarySpeciesKeys[layer].assign(smallCellCount, mantleKey);
            smallSingle.layerSecondarySpeciesKeys[layer].assign(smallCellCount, 0U);
            smallSingle.layerSecondaryFractionBytes[layer].assign(smallCellCount, 0U);
        }
        smallSingle.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex].assign(smallCellCount, felsicKey);
        for (std::uint32_t cell = 0U; cell < smallCellCount; ++cell) {
            if (smallGrid.cellDirections[cell].coordinateZ > 0.7) {
                smallSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 20000.0F;
            }
        }
        crustalSurface::CrustalSurfaceState smallFour = smallSingle;
        crustalSurface::CrustalSurfaceState smallWithProvenance = smallSingle;
        smallWithProvenance.provenanceState =
            crustalSurface::initializeCrustalProvenanceState(smallGrid, lookup, smallWithProvenance, 0.0);
        std::vector<double> initialCohortMasses = smallWithProvenance.provenanceState.extractionMassKilograms;
        const std::uint32_t cohortIdentifier =
            crustalSurface::registerProvenanceCohort(smallWithProvenance.provenanceState, initialCohortMasses);
        world::CompensatedSum expectedCohortSum{};
        for (double cellMass : initialCohortMasses) {
            world::accumulate(expectedCohortSum, cellMass);
        }

        crustalSurface::LayerAdvectionScratch smallScratch{};
        for (int substep = 0; substep < 4; ++substep) {
            (void)crustalSurface::advectLayerFluxCorrectedTransport(
                smallStencil, lookup, smallCellCount, smallEdgeCount, crustalSurface::upperCrustLayerIndex, smallSingle,
                smallScratch, nullptr);
            (void)crustalSurface::advectLayerFluxCorrectedTransport(
                smallStencil, lookup, smallCellCount, smallEdgeCount, crustalSurface::upperCrustLayerIndex, smallFour,
                smallScratch, &workQueue);
            (void)crustalSurface::advectLayerFluxCorrectedTransport(
                smallStencil, lookup, smallCellCount, smallEdgeCount, crustalSurface::upperCrustLayerIndex,
                smallWithProvenance, smallScratch, &workQueue);
        }
        singleMatchesFourBitwise = (smallSingle == smallFour);
        auto provenanceStripped = smallWithProvenance;
        provenanceStripped.provenanceState = {};
        provenanceObserverIndependent = (provenanceStripped == smallFour);
        const double expectedCohortMass = world::combined(expectedCohortSum);
        const double accountedCohortMass = crustalSurface::computeCohortTotalAccountedMassKilograms(
            smallWithProvenance.provenanceState, cohortIdentifier);
        provenanceCohortError = std::abs(accountedCohortMass - expectedCohortMass) / std::max(expectedCohortMass, 1.0);
    }

    // F02: Joint multi-species Zalesak FCT on constant-total-thickness layer (35 km felsic disc embedded in 35 km
    // basalt ocean, rigid-rotation round-trip on L=5): verifies sharp compositional interface preservation, zero
    // overshoot/negativity, constant total thickness, < 1e-12 flux & < 1e-5 post-float per-species volume
    // conservation, and 1T == 4T bitwise determinism.
    {
        const auto multiHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(5U);
        requireSimulationCondition(failures, multiHierarchy && !multiHierarchy->gridsByLevel.empty(),
                                   "F02 multi-species FCT acquires L=5 grid");
        if (multiHierarchy && !multiHierarchy->gridsByLevel.empty()) {
            const auto& multiGrid = *multiHierarchy->gridsByLevel.back();
            const std::uint32_t multiCellCount = multiGrid.totalCellCount;
            const std::size_t multiEdgeCount = multiGrid.edges.size();
            const double multiPlanetRadiusMeters = 6.371e6;
            const double multiRadiusSquared = multiPlanetRadiusMeters * multiPlanetRadiusMeters;
            constexpr double totalLayerThicknessMeters = 35000.0;
            constexpr double discRadiusMeters = 650000.0;
            const double discCosineThreshold = std::cos(discRadiusMeters / multiPlanetRadiusMeters);
            const core::Vector3Double discCenter{1.0, 0.0, 0.0};
            const core::Vector3Double multiAxis{0.0, 1.0, 0.0};
            constexpr int halfSubsteps = 64;
            const double totalAngleRadians = 0.25 * std::numbers::pi;
            const double substepDurationSeconds = 1.0e6 * chronology::secondsPerJulianYear;
            const double angularSpeed =
                totalAngleRadians / (static_cast<double>(halfSubsteps) * substepDurationSeconds);
            const core::Vector3Double forwardAngularVelocity = core::scaleVector(multiAxis, angularSpeed);
            const core::Vector3Double reverseAngularVelocity = core::scaleVector(multiAxis, -angularSpeed);

            double forwardDivergence = 0.0;
            double reverseDivergence = 0.0;
            const auto multiForwardSpeeds = detail::buildExactRigidRotationEdgeNormalSpeeds(
                multiGrid, multiPlanetRadiusMeters, forwardAngularVelocity, forwardDivergence);
            const auto multiReverseSpeeds = detail::buildExactRigidRotationEdgeNormalSpeeds(
                multiGrid, multiPlanetRadiusMeters, reverseAngularVelocity, reverseDivergence);
            const auto multiForwardStencil = crustalSurface::buildPrecomputedAdvectionStencil(
                multiGrid, multiPlanetRadiusMeters, multiForwardSpeeds, substepDurationSeconds, &workQueue);
            const auto multiReverseStencil = crustalSurface::buildPrecomputedAdvectionStencil(
                multiGrid, multiPlanetRadiusMeters, multiReverseSpeeds, substepDurationSeconds, &workQueue);

            crustalSurface::CrustalSurfaceState multiSingle{};
            multiSingle.subdivisionLevel = 5U;
            multiSingle.mantleSubdivisionLevel = 3U;
            multiSingle.cellCount = multiCellCount;
            multiSingle.planetRadiusMeters = multiPlanetRadiusMeters;
            for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
                multiSingle.layerThicknessMeters[layer].assign(multiCellCount, 0.0F);
                multiSingle.layerPrimarySpeciesKeys[layer].assign(multiCellCount, mantleKey);
                multiSingle.layerSecondarySpeciesKeys[layer].assign(multiCellCount, 0U);
                multiSingle.layerSecondaryFractionBytes[layer].assign(multiCellCount, 0U);
            }
            multiSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex].assign(
                multiCellCount, static_cast<float>(totalLayerThicknessMeters));
            std::vector<std::uint8_t> insideDiscMask(multiCellCount, 0U);
            world::CompensatedSum initialFelsicVolume{};
            world::CompensatedSum initialBasaltVolume{};
            for (std::uint32_t cell = 0U; cell < multiCellCount; ++cell) {
                const double cellArea = multiRadiusSquared * multiGrid.cellSolidAnglesSteradians[cell];
                const bool inside =
                    core::computeDotProduct(multiGrid.cellDirections[cell], discCenter) >= discCosineThreshold;
                insideDiscMask[cell] = inside ? 1U : 0U;
                multiSingle.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] =
                    inside ? felsicKey : basaltKey;
                if (inside) {
                    world::accumulate(initialFelsicVolume, totalLayerThicknessMeters * cellArea);
                } else {
                    world::accumulate(initialBasaltVolume, totalLayerThicknessMeters * cellArea);
                }
            }
            crustalSurface::CrustalSurfaceState multiFour = multiSingle;
            crustalSurface::LayerAdvectionScratch multiScratchSingle{};
            crustalSurface::LayerAdvectionScratch multiScratchFour{};
            double worstFluxRelativeError = 0.0;
            for (int step = 0; step < halfSubsteps; ++step) {
                const auto singleSummary = crustalSurface::advectLayerFluxCorrectedTransport(
                    multiForwardStencil, lookup, multiCellCount, multiEdgeCount, crustalSurface::lowerCrustLayerIndex,
                    multiSingle, multiScratchSingle, nullptr);
                const auto fourSummary = crustalSurface::advectLayerFluxCorrectedTransport(
                    multiForwardStencil, lookup, multiCellCount, multiEdgeCount, crustalSurface::lowerCrustLayerIndex,
                    multiFour, multiScratchFour, &workQueue);
                worstFluxRelativeError =
                    std::max({worstFluxRelativeError, singleSummary.volumeConservationRelativeError,
                              fourSummary.volumeConservationRelativeError});
            }
            for (int step = 0; step < halfSubsteps; ++step) {
                const auto singleSummary = crustalSurface::advectLayerFluxCorrectedTransport(
                    multiReverseStencil, lookup, multiCellCount, multiEdgeCount, crustalSurface::lowerCrustLayerIndex,
                    multiSingle, multiScratchSingle, nullptr);
                const auto fourSummary = crustalSurface::advectLayerFluxCorrectedTransport(
                    multiReverseStencil, lookup, multiCellCount, multiEdgeCount, crustalSurface::lowerCrustLayerIndex,
                    multiFour, multiScratchFour, &workQueue);
                worstFluxRelativeError =
                    std::max({worstFluxRelativeError, singleSummary.volumeConservationRelativeError,
                              fourSummary.volumeConservationRelativeError});
            }

            world::CompensatedSum finalFelsicVolume{};
            world::CompensatedSum finalBasaltVolume{};
            world::CompensatedSum retainedInteriorFelsicVolume{};
            double maximumTotalThicknessError = 0.0;
            double maximumSpeciesOvershootMeters = 0.0;
            double minimumSpeciesThicknessMeters = totalLayerThicknessMeters;
            double peakFelsicThicknessMeters = 0.0;
            std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey>
                entries{};
            for (std::uint32_t cell = 0U; cell < multiCellCount; ++cell) {
                const double cellArea = multiRadiusSquared * multiGrid.cellSolidAnglesSteradians[cell];
                const double totalThickness =
                    static_cast<double>(multiSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell]);
                maximumTotalThicknessError =
                    std::max(maximumTotalThicknessError,
                             std::abs(totalThickness - totalLayerThicknessMeters) / totalLayerThicknessMeters);
                const std::uint32_t entryCount = crustalSurface::readLayerSpeciesThicknesses(
                    multiSingle, crustalSurface::lowerCrustLayerIndex, cell, entries);
                double cellFelsic = 0.0;
                double cellBasalt = 0.0;
                for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
                    const double thickness = entries[slot].thicknessMeters;
                    minimumSpeciesThicknessMeters = std::min(minimumSpeciesThicknessMeters, thickness);
                    maximumSpeciesOvershootMeters =
                        std::max(maximumSpeciesOvershootMeters, thickness - totalLayerThicknessMeters);
                    if (entries[slot].speciesKey == felsicKey) {
                        cellFelsic += thickness;
                    } else if (entries[slot].speciesKey == basaltKey) {
                        cellBasalt += thickness;
                    }
                }
                peakFelsicThicknessMeters = std::max(peakFelsicThicknessMeters, cellFelsic);
                world::accumulate(finalFelsicVolume, cellFelsic * cellArea);
                world::accumulate(finalBasaltVolume, cellBasalt * cellArea);
                if (insideDiscMask[cell] != 0U) {
                    world::accumulate(retainedInteriorFelsicVolume, cellFelsic * cellArea);
                }
            }
            const double initialFelsicTotal = world::combined(initialFelsicVolume);
            const double initialBasaltTotal = world::combined(initialBasaltVolume);
            const double felsicVolumeRelativeError =
                std::abs(world::combined(finalFelsicVolume) - initialFelsicTotal) / std::max(initialFelsicTotal, 1.0);
            const double basaltVolumeRelativeError =
                std::abs(world::combined(finalBasaltVolume) - initialBasaltTotal) / std::max(initialBasaltTotal, 1.0);
            const double interiorRetentionFraction =
                world::combined(retainedInteriorFelsicVolume) / std::max(initialFelsicTotal, 1.0);
            if (currentTest.verbose) {
                std::printf("[F02 Joint Multi-Species FCT L=5] peakFelsic=%.1f m interiorRetention=%.2f%% "
                            "maxTotalErr=%.2e fluxErr=%.2e felsicErr=%.2e basaltErr=%.2e 1T==4T:%d\n",
                            peakFelsicThicknessMeters, interiorRetentionFraction * 100.0, maximumTotalThicknessError,
                            worstFluxRelativeError, felsicVolumeRelativeError, basaltVolumeRelativeError,
                            multiSingle == multiFour ? 1 : 0);
            }
            requireSimulationCondition(
                failures,
                multiForwardStencil.donorOutflowClippedCellCount == 0U &&
                    multiReverseStencil.donorOutflowClippedCellCount == 0U && worstFluxRelativeError < 1.0e-12 &&
                    maximumTotalThicknessError < 1.0e-5 && minimumSpeciesThicknessMeters >= 0.0 &&
                    maximumSpeciesOvershootMeters <= 1.0e-2 && felsicVolumeRelativeError < 1.0e-5 &&
                    basaltVolumeRelativeError < 1.0e-5 &&
                    peakFelsicThicknessMeters > 0.85 * totalLayerThicknessMeters && interiorRetentionFraction > 0.65 &&
                    multiSingle == multiFour,
                "F02 joint multi-species Zalesak FCT preserves sharp embedded felsic disc (>85% peak, >65% interior "
                "retention), constant total thickness, zero overshoot, <1e-12 flux & <1e-5 species volume "
                "conservation, and 1T == 4T bitwise parity");
        }
    }

    requireSimulationCondition(
        failures,
        maximumConstantRelativeError < 1.0e-12 && maximumFluxRelativeError < 1.0e-13 &&
            minimumFeatureThickness >= 0.0 && maximumOvershootMeters <= 1.0e-2 && felsicDrift < 1.0e-4 &&
            basaltDrift < 1.0e-4 && forwardStencil.donorOutflowClippedCellCount == 0U &&
            reverseStencil.donorOutflowClippedCellCount == 0U &&
            fluxCorrectedPeaks[2] > 0.90 * initialFeaturePeaks[2] && fluxCorrectedPeaks[1] > legacyPeaks[1] &&
            fluxCorrectedPeaks[2] > legacyPeaks[2] && fluxCorrectedPeaks[3] > legacyPeaks[3] &&
            fluxCorrectedPeaks[4] >= 0.99 * initialFeaturePeaks[4] && fluxCorrectedL1Errors[4] < legacyL1Errors[4] &&
            fluxCorrectedShelfCells[4] < legacyShelfCells[4] && singleMatchesFourBitwise &&
            provenanceObserverIndependent && provenanceCohortError < 1.0e-13,
        "Zalesak FCT + SSP-RK3 preserves constant field (< 1e-12), zero overshoot/negativity, < 1e-13 flux & "
        "provenance conservation, > 90% 200 km Gaussian pole-crossing peak retention strictly beating Van Leer, "
        "observer independence, and 1T == 4T bitwise determinism");
}

} // namespace derivean::simulation::test
