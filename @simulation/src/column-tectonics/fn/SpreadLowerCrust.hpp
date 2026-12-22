// Cohesive parallel Bird (1991) lower-crustal Poiseuille gravitational spreading & Culling (1960) / Flemings & Jordan
// (1989) atmosphere-gated base-level continental denudation owner (478 lines): evaluates per-cell exact 1D Dirichlet
// Arrhenian Moho diffusivity, Molnar & Lyon-Caen brittle support, separate denudation vs. lower-crustal excess
// channels (C^infinity continuous as P -> 0+), and smooth continuous continental pocket enclosure once per column,
// emitting strictly mass- and keel-conserving, bitwise-deterministic signed edge felsic transfers via compact geometry
// and zero-scatter gather.
#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CompactTectonicsGeometry.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct ColumnLowerCrustSpreadingProperties {
    double denudationExcessMeters = 0.0;
    double denudationDiffusivitySquareMetersPerSecond = 0.0;
    double lowerCrustExcessMeters = 0.0;
    double lowerCrustDiffusivitySquareMetersPerSecond = 0.0;
    double effectiveExcessOrogenMeters = 0.0;
    double totalDiffusivitySquareMetersPerSecond = 0.0;
};

struct LowerCrustalSpreadingWorkspace {
    std::vector<double> cellDenudationExcessMeters;
    std::vector<double> cellDenudationDiffusivitySquareMetersPerSecond;
    std::vector<double> cellLowerCrustExcessMeters;
    std::vector<double> cellLowerCrustDiffusivitySquareMetersPerSecond;
    std::vector<double> cellEffectiveExcessOrogenMeters;
    std::vector<double> cellTrappedBasinEnclosureWeight;
    std::vector<double> cellDonorLimiter;
    std::vector<double> cellReceiverLimiter;
    std::vector<double> edgeSignedRawSpreadMassKilograms;
    std::vector<double> edgeSignedSpreadMassKilograms;
    std::vector<std::uint8_t> chunkHasActiveOrogen;

    void resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount) {
        if (cellDenudationExcessMeters.size() != cellCount) {
            cellDenudationExcessMeters.resize(cellCount);
            cellDenudationDiffusivitySquareMetersPerSecond.resize(cellCount);
            cellLowerCrustExcessMeters.resize(cellCount);
            cellLowerCrustDiffusivitySquareMetersPerSecond.resize(cellCount);
            cellEffectiveExcessOrogenMeters.resize(cellCount);
            cellTrappedBasinEnclosureWeight.resize(cellCount);
            cellDonorLimiter.resize(cellCount);
            cellReceiverLimiter.resize(cellCount);
        }
        if (edgeSignedRawSpreadMassKilograms.size() != edgeCount) {
            edgeSignedRawSpreadMassKilograms.resize(edgeCount);
            edgeSignedSpreadMassKilograms.resize(edgeCount);
        }
        if (chunkHasActiveOrogen.size() != cellChunkCount) {
            chunkHasActiveOrogen.resize(cellChunkCount);
        }
    }
};

namespace detail {

[[nodiscard]] inline double evaluateSpreadingSmoothStep(double normalizedCoordinate) noexcept {
    const double clamped = std::clamp(normalizedCoordinate, 0.0, 1.0);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

// Smooth C^1 shelf-onset ramp over [500 m, 1500 m] replaces the hard > 500 m receiver cutoff while keeping thin
// <= 500 m pelagic ocean veneers at exact 0.0 leakage.
[[nodiscard]] inline double computeReceiverContinentalConfinement(double receiverFelsicMeters,
                                                                  double enclosureWeight) noexcept {
    const double shelfOnsetRamp = evaluateSpreadingSmoothStep((receiverFelsicMeters - 500.0) / 1000.0);
    const double confinementRatio =
        receiverFelsicMeters / (receiverFelsicMeters + lowerCrustContinentalConfinementScaleMeters);
    const double openShelfConfinement = shelfOnsetRamp * confinementRatio * confinementRatio;
    return std::max(openShelfConfinement, trappedBasinConfinementFloor * enclosureWeight);
}

} // namespace detail

// Evaluates Moho temperature (exact 1D Dirichlet radiogenic boundary condition), brittle support, and separate
// atmosphere-gated subaerial denudation vs. Bird (1991) Arrhenian Poiseuille lower-crustal collapse properties for one
// continental column. Separating the two channels guarantees exact 0.0 denudation in vacuum and C^infinity continuity
// as surface pressure P -> 0+.
[[nodiscard]] inline ColumnLowerCrustSpreadingProperties computeColumnLowerCrustSpreadingProperties(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double gravity,
    double felsicBuoyancyDensity, double felsicFactor) noexcept {
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    if (!(felsicThickness > 1000.0)) {
        return {};
    }

    // 1. Subaerial base-level diffusive denudation above the ~34 km cratonic platform freeboard (Culling 1960;
    //    Ahnert 1970; Flemings & Jordan 1989; Montgomery & Brandon 2002): gated strictly on atmospheric presence
    //    (exact 0.0 in vacuum, scaling smoothly with P / (P + 1e4 Pa) and gravity g / 9.81) with a smooth C^1 onset
    //    over [0, 200 m] excess thickness.
    double denudationAtmosphereWeight = 0.0;
    if (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0) {
        const double surfacePressure = columns.atmosphere.surfacePressurePascals;
        const double pressureScale = surfacePressure / (surfacePressure + 1.0e4);
        const double gravityScale = std::max(gravity, 0.0) / 9.81;
        denudationAtmosphereWeight = pressureScale * gravityScale;
    }
    const double rawDenudationExcess = std::max(0.0, felsicThickness - continentalPlatformBaseThicknessMeters);
    const double denudationOnsetWeight = detail::evaluateSpreadingSmoothStep(rawDenudationExcess / 200.0);
    const double denudationDiffusivity =
        denudationAtmosphereWeight * continentalDenudationDiffusivitySquareMetersPerSecond * denudationOnsetWeight;
    const double denudationExcess = denudationDiffusivity > 0.0 ? rawDenudationExcess : 0.0;

    // 2. Bird (1991) ductile lower-crustal Poiseuille gravitational collapse when crustal potential exceeds Molnar &
    //    Lyon-Caen brittle support (rapidly caps hot overthickened 50+ km Himalayan plateaus), with smooth C^1 ramps
    //    replacing hard 100 m cutoffs and exact 1D Dirichlet radiogenic Moho boundary condition.
    double lowerCrustExcess = 0.0;
    double lowerCrustDiffusivity = 0.0;
    const auto support = planetColumns::computeContinentalBrittleSupport(columns, columnIndex);
    const double felsicPotential = felsicFactor * felsicThickness * felsicThickness;
    if (felsicPotential > support.integratedSupportForceNewtonsPerMeter) {
        const double supportedThickness =
            felsicFactor > 0.0 ? std::sqrt(support.integratedSupportForceNewtonsPerMeter / felsicFactor) : 0.0;
        const double candidateLowerCrustExcess = std::max(0.0, felsicThickness - supportedThickness);
        const double ductileChannel = std::max(0.0, felsicThickness - support.brittleCrustThicknessMeters);
        if (candidateLowerCrustExcess > 0.0 && ductileChannel > 0.0) {
            const double thermalLid = std::max(columns.lithosphereThicknessMeters[columnIndex] +
                                                   columns.cratonicKeelThicknessMeters[columnIndex],
                                               1000.0);
            const double mohoFraction = std::clamp(felsicThickness / thermalLid, 0.0, 1.0);
            const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
            const double conductiveMoho =
                surfaceTemperature +
                mohoFraction * std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - surfaceTemperature);
            const double radiogenicSelfHeating =
                ((bulkContinentalRadiogenicHeatProductionWattsPerCubicMeter * felsicThickness * felsicThickness) /
                 (2.0 * continentalCrustThermalConductivityWattsPerMeterKelvin)) *
                (1.0 - mohoFraction);
            const double mohoTemperature =
                std::min(columns.mantleTemperatureKelvin[columnIndex], conductiveMoho + radiogenicSelfHeating);
            const double lowerCrustViscosity = computeLowerCrustFelsicViscosityPascalSeconds(mohoTemperature);

            const double thermalGradient =
                std::max((mohoTemperature - surfaceTemperature) / std::max(felsicThickness, 1000.0), 1.0e-3);
            const double rawEFolding =
                (material::universalGasConstantJoulesPerMoleKelvin * mohoTemperature * mohoTemperature) /
                (lowerCrustActivationEnergyJoulesPerMole * thermalGradient);
            const double eFoldingThickness = std::clamp(rawEFolding, 500.0, 0.5 * ductileChannel);
            const double exponentialChannelCubed = 2.0 * eFoldingThickness * eFoldingThickness * eFoldingThickness;
            const double uniformChannelCubed = (ductileChannel * ductileChannel * ductileChannel) / 12.0;

            const double lowerCrustOnsetWeight =
                detail::evaluateSpreadingSmoothStep(candidateLowerCrustExcess / 200.0) *
                detail::evaluateSpreadingSmoothStep(ductileChannel / 200.0);
            lowerCrustDiffusivity =
                lowerCrustOnsetWeight *
                ((felsicBuoyancyDensity * gravity * std::min(exponentialChannelCubed, uniformChannelCubed)) /
                 lowerCrustViscosity);
            if (lowerCrustDiffusivity > 0.0) {
                lowerCrustExcess = candidateLowerCrustExcess;
            }
        }
    }

    const double totalDiffusivity = denudationDiffusivity + lowerCrustDiffusivity;
    if (!(totalDiffusivity > 0.0)) {
        return {};
    }
    // C^infinity diffusivity-weighted convex mean of the two physical excess bounds: equals lowerCrustExcess in vacuum
    // and approaches it smoothly with zero discontinuity as P -> 0+.
    const double effectiveExcessOrogenMeters =
        (denudationExcess * denudationDiffusivity + lowerCrustExcess * lowerCrustDiffusivity) / totalDiffusivity;
    if (!(effectiveExcessOrogenMeters > 0.0)) {
        return {};
    }
    return ColumnLowerCrustSpreadingProperties{
        .denudationExcessMeters = denudationExcess,
        .denudationDiffusivitySquareMetersPerSecond = denudationDiffusivity,
        .lowerCrustExcessMeters = lowerCrustExcess,
        .lowerCrustDiffusivitySquareMetersPerSecond = lowerCrustDiffusivity,
        .effectiveExcessOrogenMeters = effectiveExcessOrogenMeters,
        .totalDiffusivitySquareMetersPerSecond = totalDiffusivity,
    };
}

// Compatibility scalar summary delegating to computeColumnLowerCrustSpreadingProperties with smooth P -> 0+ continuity.
[[nodiscard]] inline bool evaluateColumnLowerCrustSpreadingMetrics(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double gravity,
    double felsicBuoyancyDensity, double felsicFactor, double& outExcessOrogenMeters,
    double& outBaseDiffusivitySquareMetersPerSecond) noexcept {
    const auto properties =
        computeColumnLowerCrustSpreadingProperties(columns, columnIndex, gravity, felsicBuoyancyDensity, felsicFactor);
    outExcessOrogenMeters = properties.effectiveExcessOrogenMeters;
    outBaseDiffusivitySquareMetersPerSecond = properties.totalDiffusivitySquareMetersPerSecond;
    return properties.effectiveExcessOrogenMeters > 0.0 && properties.totalDiffusivitySquareMetersPerSecond > 0.0;
}

// Evaluates a C^1-continuous continental enclosure weight in [0, 1] for intermontane/foreland pockets: smoothly 1.0
// when <= 1 neighbor is non-continental (enclosed suture pocket) and smoothly 0.0 when >= 1.8 neighbors are open
// (open passive margins and 2-open-side coastal fjords), with smooth neighbor continental ramping across [6, 12] km.
[[nodiscard]] inline double computeColumnContinentalEnclosureWeight(const planetColumns::PlanetColumns& columns,
                                                                    const CompactTectonicsGeometry& compactGeometry,
                                                                    std::uint32_t columnIndex) noexcept {
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double shelfOnsetRamp = detail::evaluateSpreadingSmoothStep((felsicThickness - 500.0) / 1000.0);
    const double confinementRatio = felsicThickness / (felsicThickness + lowerCrustContinentalConfinementScaleMeters);
    if (shelfOnsetRamp * confinementRatio * confinementRatio >= trappedBasinConfinementFloor) {
        return 0.0;
    }
    const std::uint8_t neighborCount = columns.grid->cellPolygonVertexCounts[columnIndex];
    if (neighborCount <= trappedBasinMaximumOpenNeighbors) {
        return 0.0;
    }
    const std::size_t baseSlot = static_cast<std::size_t>(columnIndex) * 6U;
    double continentalNeighborSum = 0.0;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = compactGeometry.cellIncidentNeighbors[baseSlot + slot];
        const double neighborFelsic = columns.felsicThicknessMeters[neighborIndex];
        continentalNeighborSum +=
            detail::evaluateSpreadingSmoothStep((neighborFelsic - 0.5 * trappedBasinNeighborFelsicThresholdMeters) /
                                                std::max(0.5 * trappedBasinNeighborFelsicThresholdMeters, 1.0));
    }
    const double continuousOpenNeighbors = std::max(0.0, static_cast<double>(neighborCount) - continentalNeighborSum);
    const double maximumOpenThreshold = static_cast<double>(trappedBasinMaximumOpenNeighbors);
    return 1.0 - detail::evaluateSpreadingSmoothStep((continuousOpenNeighbors - maximumOpenThreshold) / 0.8);
}

// Evaluates raw signed spreading mass transfer (+ = first -> second) across one edge, driving subaerial denudation
// and Bird (1991) ductile lower-crustal collapse strictly with their own physical excess thicknesses for C^infinity
// continuity as surface pressure P -> 0+.
[[nodiscard]] inline double evaluateEdgeRawLowerCrustSpreadingMassKilograms(
    const planetColumns::PlanetColumns& columns, const CompactEdgeMetrics& edgeMetrics,
    std::span<const double> cellDenudationExcessMeters,
    std::span<const double> cellDenudationDiffusivitySquareMetersPerSecond,
    std::span<const double> cellLowerCrustExcessMeters,
    std::span<const double> cellLowerCrustDiffusivitySquareMetersPerSecond, double substepDuration,
    std::span<const double> cellTrappedBasinEnclosureWeight = {}) noexcept {
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const std::uint32_t first = edgeMetrics.firstCellIndex;
    const std::uint32_t second = edgeMetrics.secondCellIndex;
    const double felsicDifference = columns.felsicThicknessMeters[first] - columns.felsicThicknessMeters[second];
    const double absoluteDifference = std::abs(felsicDifference);
    if (!(absoluteDifference > 1.0)) {
        return 0.0;
    }
    const bool firstIsDonor = felsicDifference > 0.0;
    const std::uint32_t donor = firstIsDonor ? first : second;
    const std::uint32_t receiver = firstIsDonor ? second : first;
    const double denudationDiffusivity = cellDenudationDiffusivitySquareMetersPerSecond[donor];
    const double lowerCrustDiffusivity = cellLowerCrustDiffusivitySquareMetersPerSecond[donor];
    if (!(denudationDiffusivity > 0.0) && !(lowerCrustDiffusivity > 0.0)) {
        return 0.0;
    }
    const double enclosureWeight =
        receiver < cellTrappedBasinEnclosureWeight.size() ? cellTrappedBasinEnclosureWeight[receiver] : 0.0;
    const double continentalConfinement =
        detail::computeReceiverContinentalConfinement(columns.felsicThicknessMeters[receiver], enclosureWeight);
    if (!(continentalConfinement > 0.0)) {
        return 0.0;
    }
    const double denudationFluxRate =
        denudationDiffusivity * std::min(absoluteDifference, cellDenudationExcessMeters[donor]);
    const double lowerCrustFluxRate =
        lowerCrustDiffusivity * std::min(absoluteDifference, cellLowerCrustExcessMeters[donor]);
    const double rawMass = continentalConfinement * (denudationFluxRate + lowerCrustFluxRate) *
                           edgeMetrics.edgeLengthOverCenterDistance * substepDuration * felsicDensity;
    return firstIsDonor ? rawMass : -rawMass;
}

// Compatibility overload evaluating raw signed spreading mass transfer from combined effective excess and diffusivity.
[[nodiscard]] inline double evaluateEdgeRawLowerCrustSpreadingMassKilograms(
    const planetColumns::PlanetColumns& columns, const CompactEdgeMetrics& edgeMetrics,
    std::span<const double> cellExcessOrogenThicknessMeters,
    std::span<const double> cellBaseDiffusivitySquareMetersPerSecond, double substepDuration,
    std::span<const double> cellTrappedBasinEnclosureWeight = {}) noexcept {
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const std::uint32_t first = edgeMetrics.firstCellIndex;
    const std::uint32_t second = edgeMetrics.secondCellIndex;
    const double felsicDifference = columns.felsicThicknessMeters[first] - columns.felsicThicknessMeters[second];
    const double absoluteDifference = std::abs(felsicDifference);
    if (!(absoluteDifference > 1.0)) {
        return 0.0;
    }
    const bool firstIsDonor = felsicDifference > 0.0;
    const std::uint32_t donor = firstIsDonor ? first : second;
    const std::uint32_t receiver = firstIsDonor ? second : first;
    const double donorExcess = cellExcessOrogenThicknessMeters[donor];
    if (!(donorExcess > 0.0)) {
        return 0.0;
    }
    const double enclosureWeight =
        receiver < cellTrappedBasinEnclosureWeight.size() ? cellTrappedBasinEnclosureWeight[receiver] : 0.0;
    const double continentalConfinement =
        detail::computeReceiverContinentalConfinement(columns.felsicThicknessMeters[receiver], enclosureWeight);
    if (!(continentalConfinement > 0.0)) {
        return 0.0;
    }
    const double diffusivity = continentalConfinement * cellBaseDiffusivitySquareMetersPerSecond[donor];
    const double drivingDrop = std::min(absoluteDifference, donorExcess);
    const double rawMass =
        diffusivity * drivingDrop * edgeMetrics.edgeLengthOverCenterDistance * substepDuration * felsicDensity;
    return firstIsDonor ? rawMass : -rawMass;
}

// Standalone parallel bitwise-deterministic (1T == NT) Bird (1991) lower-crustal Poiseuille spreading solver.
inline void computeLowerCrustalSpreadingEdgeTransfers(const planetColumns::PlanetColumns& columns,
                                                      double substepDuration, LowerCrustalSpreadingWorkspace& workspace,
                                                      core::WorkQueue* workQueue = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    workspace.resize(cellCount, edgeCount, cellChunkCount);
    const auto compactGeometry = acquireCompactTectonicsGeometry(grid);

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);
    const double felsicFactor = 0.5 * gravity * felsicBuoyancyDensity;

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localActiveOrogen = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                workspace.cellTrappedBasinEnclosureWeight[columnIndex] =
                    computeColumnContinentalEnclosureWeight(columns, *compactGeometry, columnIndex);
                const auto properties = computeColumnLowerCrustSpreadingProperties(columns, columnIndex, gravity,
                                                                                   felsicBuoyancyDensity, felsicFactor);
                workspace.cellDenudationExcessMeters[columnIndex] = properties.denudationExcessMeters;
                workspace.cellDenudationDiffusivitySquareMetersPerSecond[columnIndex] =
                    properties.denudationDiffusivitySquareMetersPerSecond;
                workspace.cellLowerCrustExcessMeters[columnIndex] = properties.lowerCrustExcessMeters;
                workspace.cellLowerCrustDiffusivitySquareMetersPerSecond[columnIndex] =
                    properties.lowerCrustDiffusivitySquareMetersPerSecond;
                workspace.cellEffectiveExcessOrogenMeters[columnIndex] = properties.effectiveExcessOrogenMeters;
                if (properties.totalDiffusivitySquareMetersPerSecond > 0.0) {
                    localActiveOrogen = 1U;
                }
            }
            workspace.chunkHasActiveOrogen[chunkIndex] = localActiveOrogen;
        });

    bool hasAnyActiveOrogen = false;
    for (const std::uint8_t flag : workspace.chunkHasActiveOrogen) {
        if (flag != 0U) {
            hasAnyActiveOrogen = true;
            break;
        }
    }
    if (!hasAnyActiveOrogen) {
        std::fill(workspace.edgeSignedSpreadMassKilograms.begin(), workspace.edgeSignedSpreadMassKilograms.end(), 0.0);
        return;
    }

    const auto* edgeMetricsPointer = compactGeometry->edgeMetrics.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                workspace.edgeSignedRawSpreadMassKilograms[edgeIndex] = evaluateEdgeRawLowerCrustSpreadingMassKilograms(
                    columns, edgeMetricsPointer[edgeIndex], workspace.cellDenudationExcessMeters,
                    workspace.cellDenudationDiffusivitySquareMetersPerSecond, workspace.cellLowerCrustExcessMeters,
                    workspace.cellLowerCrustDiffusivitySquareMetersPerSecond, substepDuration,
                    workspace.cellTrappedBasinEnclosureWeight);
            }
        });

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                double outgoingMass = 0.0;
                double incomingMass = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double signedMass = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                              workspace.edgeSignedRawSpreadMassKilograms[edgeIndex];
                    if (signedMass > 0.0) {
                        outgoingMass += signedMass;
                    } else if (signedMass < 0.0) {
                        incomingMass += -signedMass;
                    }
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double effectiveExcessDonorMass =
                    workspace.cellEffectiveExcessOrogenMeters[cellIndex] * felsicDensity * cellArea;
                const double maximumDonorFelsic =
                    std::min(0.25 * columns.felsicMassKilograms[cellIndex], 0.50 * effectiveExcessDonorMass);
                workspace.cellDonorLimiter[cellIndex] =
                    outgoingMass > maximumDonorFelsic ? (maximumDonorFelsic / outgoingMass) : 1.0;
                const double maximumReceiverMantle = 0.15 * columns.mantleMassKilograms[cellIndex];
                workspace.cellReceiverLimiter[cellIndex] =
                    incomingMass > maximumReceiverMantle ? (maximumReceiverMantle / incomingMass) : 1.0;
            }
        });

    const auto* endpointsPointer = compactGeometry->edgeEndpoints.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double rawSignedMass = workspace.edgeSignedRawSpreadMassKilograms[edgeIndex];
                if (rawSignedMass == 0.0) {
                    workspace.edgeSignedSpreadMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const auto endpoints = endpointsPointer[edgeIndex];
                const std::uint32_t donor = rawSignedMass > 0.0 ? endpoints.firstCellIndex : endpoints.secondCellIndex;
                const std::uint32_t receiver =
                    rawSignedMass > 0.0 ? endpoints.secondCellIndex : endpoints.firstCellIndex;
                const double limiter =
                    std::min(workspace.cellDonorLimiter[donor], workspace.cellReceiverLimiter[receiver]);
                workspace.edgeSignedSpreadMassKilograms[edgeIndex] = rawSignedMass * limiter;
            }
        });
}

// Compatibility helper for unit tests verifying isolated lower-crustal spreading fluxes, keel transport, and
// conservation.
inline void accumulateLowerCrustalSpreadingFluxes(
    const planetColumns::PlanetColumns& columns, double substepDuration, std::vector<double>& edgeRawSpreadMass,
    std::vector<double>& cellOutgoingSpreadMass, std::vector<double>& cellIncomingSpreadMass,
    std::span<double> felsicDelta, std::span<double> mantleDelta, std::span<double> crustEnergyDelta,
    std::span<double> mantleEnergyDelta, std::span<double> cratonicKeelVolumeDelta = {}) {
    LowerCrustalSpreadingWorkspace workspace{};
    computeLowerCrustalSpreadingEdgeTransfers(columns, substepDuration, workspace, nullptr);
    edgeRawSpreadMass = workspace.edgeSignedRawSpreadMassKilograms;
    cellOutgoingSpreadMass.assign(columns.columnCount(), 0.0);
    cellIncomingSpreadMass.assign(columns.columnCount(), 0.0);

    const auto& grid = *columns.grid;
    for (std::size_t edgeIndex = 0U; edgeIndex < columns.edgeCount(); ++edgeIndex) {
        const double signedMass = workspace.edgeSignedSpreadMassKilograms[edgeIndex];
        if (signedMass == 0.0) {
            continue;
        }
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t donor = signedMass > 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
        const std::uint32_t receiver = signedMass > 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
        const double spreadMass = std::abs(signedMass);
        const double donorCrustMass = std::max(columns.basaltMassKilograms[donor] + columns.felsicMassKilograms[donor] +
                                                   columns.surfaceIronMassKilograms[donor],
                                               1.0);
        const double spreadCrustEnergy = spreadMass * (columns.crustInternalEnergyJoules[donor] / donorCrustMass);
        const double receiverMantleMass = std::max(columns.mantleMassKilograms[receiver], 1.0);
        const double spreadMantleEnergy =
            spreadMass * (columns.mantleInternalEnergyJoules[receiver] / receiverMantleMass);

        felsicDelta[donor] -= spreadMass;
        felsicDelta[receiver] += spreadMass;
        mantleDelta[receiver] -= spreadMass;
        mantleDelta[donor] += spreadMass;
        crustEnergyDelta[donor] -= spreadCrustEnergy;
        crustEnergyDelta[receiver] += spreadCrustEnergy;
        mantleEnergyDelta[receiver] -= spreadMantleEnergy;
        mantleEnergyDelta[donor] += spreadMantleEnergy;
        if (donor < cratonicKeelVolumeDelta.size() && receiver < cratonicKeelVolumeDelta.size() &&
            columns.felsicMassKilograms[donor] > 0.0) {
            const double donorArea = std::max(grid.cellAreasSquareMeters[donor], 1.0);
            const double spreadKeelVolume = spreadMass * ((columns.cratonicKeelThicknessMeters[donor] * donorArea) /
                                                          columns.felsicMassKilograms[donor]);
            cratonicKeelVolumeDelta[donor] -= spreadKeelVolume;
            cratonicKeelVolumeDelta[receiver] += spreadKeelVolume;
        }
    }
}

} // namespace derivean::simulation::columnTectonics
