// Cohesive Bird (1991) ductile lower-crustal Poiseuille diffusivity, continental confinement, and parabolic CFL rate
// evaluator using the shared Karato & Wu (1993) / Gleason & Tullis (1995) solid creep law (361 lines).
#include "column-tectonics/fn/SpreadLowerCrust.hpp"

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnTectonics {
namespace {

[[nodiscard]] double evaluateSpreadingSmoothStep(double normalizedCoordinate) noexcept {
    const double clamped = std::clamp(normalizedCoordinate, 0.0, 1.0);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

// Smooth C^1 continental-margin channel onset over [4.0 km, 8.0 km] stretched continental margin thickness (Bird 1991;
// Clark & Royden 2000; Christensen & Mooney 1995; Gleason & Tullis 1995): cold oceanic basalt and <= 4.0 km marine
// sediment veneers sit above the quartz brittle-ductile transition and receive exact 0.0 ductile lower-crustal ooze.
[[nodiscard]] double computeReceiverContinentalConfinement(double receiverFelsicMeters,
                                                           double enclosureWeight) noexcept {
    const double shelfOnsetRamp =
        evaluateSpreadingSmoothStep((receiverFelsicMeters - lowerCrustContinentalMarginOnsetThicknessMeters) /
                                    lowerCrustContinentalMarginTransitionWidthMeters);
    const double confinementRatio =
        receiverFelsicMeters / (receiverFelsicMeters + lowerCrustContinentalConfinementScaleMeters);
    const double openShelfConfinement = shelfOnsetRamp * confinementRatio;
    return std::max(openShelfConfinement, trappedBasinConfinementFloor * enclosureWeight);
}

} // namespace

ColumnLowerCrustSpreadingProperties computeColumnLowerCrustSpreadingProperties(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double gravity,
    double felsicBuoyancyDensity, double felsicFactor, double elapsedSeconds,
    double planetaryHydrationFraction) noexcept {
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    if (!(felsicThickness > 1000.0)) {
        return {};
    }

    const double resolvedHydrationFraction = planetaryHydrationFraction < 0.0
                                                 ? planetColumns::computePlanetarySurfaceHydrationFraction(
                                                       columns, columns.surfaceTemperatureKelvin[columnIndex])
                                                 : std::clamp(planetaryHydrationFraction, 0.0, 1.0);

    // 1. Subaerial base-level diffusive continental denudation above the extended/cratonic shield platform (Culling
    // 1960;
    //    Ahnert 1970; Flemings & Jordan 1989; Montgomery & Brandon 2002; Christensen & Mooney 1995): gated smoothly by
    //    both atmospheric pressure and liquid-water planetary hydration so vacuum, dry CO2, frozen, and supercritical
    //    worlds evaluate exact 0.0 fluvial denudation.
    double denudationAtmosphereWeight = 0.0;
    if (continentalDenudationDiffusivitySquareMetersPerSecond > 0.0 && columns.parameters.enableAtmosphere &&
        columns.atmosphere.surfacePressurePascals > 0.0 && resolvedHydrationFraction > 0.0) {
        const double surfacePressure = columns.atmosphere.surfacePressurePascals;
        const double pressureScale = surfacePressure / (surfacePressure + 1.0e4);
        const double gravityScale = std::max(gravity, 0.0) / 9.81;
        denudationAtmosphereWeight = pressureScale * gravityScale * resolvedHydrationFraction;
    }
    const auto denudationGeometry = planetColumns::computeColumnLithosphereGeometry(columns, columnIndex);
    const double cratonShieldPlatformWeight = evaluateSpreadingSmoothStep(
        denudationGeometry.effectiveSubMohoKeelThicknessMeters / cratonicKeelStiffeningScaleMeters);
    const double platformCrustBaseMeters =
        extendedPlatformTotalCrustBaseMeters +
        cratonShieldPlatformWeight * (continentalPlatformTotalCrustBaseMeters - extendedPlatformTotalCrustBaseMeters);
    const double totalCrustThicknessForDenudation =
        columnIndex < columns.crustalTotalThicknessMeters.size()
            ? std::max(columns.basaltThicknessMeters[columnIndex] + felsicThickness,
                       columns.crustalTotalThicknessMeters[columnIndex])
            : (columns.basaltThicknessMeters[columnIndex] + felsicThickness);
    const double rawDenudationExcess =
        std::min(felsicThickness, std::max(0.0, totalCrustThicknessForDenudation - platformCrustBaseMeters));
    const double denudationOnsetWeight = evaluateSpreadingSmoothStep(rawDenudationExcess / 200.0);
    const double denudationDiffusivity =
        denudationAtmosphereWeight * continentalDenudationDiffusivitySquareMetersPerSecond * denudationOnsetWeight;
    const double denudationExcess = denudationDiffusivity > 0.0 ? rawDenudationExcess : 0.0;

    // 2. Bird (1991) / Clark & Royden (2000) / Rey, Vanderhaeghe & Teyssier (2001) ductile lower-crustal Poiseuille
    //    gravitational collapse strictly where layered crustal potential energy exceeds FULL integrated continental
    //    lithospheric support (upper-crustal quartz brittle lid + sub-Moho olivine mantle lid via Molnar & Lyon-Caen
    //    1988; Burov & Diament 1995): normal 30-42 km continents and cold collisional mountain belts supported by a
    //    competent sub-Moho mantle lid experience exact 0.0 diffusive spreading, whereas hot, radiogenically heated or
    //    delaminated > 50 km orogenic plateaus (T_Moho > T_olivine_BDT) undergo ductile lower-crustal channel collapse.
    double lowerCrustExcess = 0.0;
    double lowerCrustDiffusivity = 0.0;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const auto support = planetColumns::computeContinentalBrittleSupport(columns, columnIndex, elapsedSeconds,
                                                                         resolvedHydrationFraction);
    const double totalLithosphereSupportForce = planetColumns::computeContinentalLithosphereSupportNewtonsPerMeter(
        columns, columnIndex, elapsedSeconds, resolvedHydrationFraction);
    const double effectiveSupportForce =
        std::max(support.integratedSupportForceNewtonsPerMeter, totalLithosphereSupportForce);
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double basaltThickness = std::max(0.0, columns.basaltThicknessMeters[columnIndex]);
    const double basaltSelfPotential = 0.5 * gravity *
                                       ((mantleDensity - basaltDensity) * (basaltDensity / mantleDensity)) *
                                       basaltThickness * basaltThickness;
    double crustalPotential = felsicFactor * felsicThickness * felsicThickness;
    if (columnIndex < columns.crustalHydrostaticMomentKilogramsPerMeter.size() &&
        columnIndex < columns.crustalTotalMassPerAreaKilogramsPerSquareMeter.size()) {
        const double totalMassPerArea =
            std::max(0.0, columns.crustalTotalMassPerAreaKilogramsPerSquareMeter[columnIndex]);
        const double hydrostaticMoment = std::max(0.0, columns.crustalHydrostaticMomentKilogramsPerMeter[columnIndex]);
        const double stratifiedExcessPotential =
            gravity * (hydrostaticMoment - (totalMassPerArea * totalMassPerArea) / (2.0 * mantleDensity)) -
            basaltSelfPotential;
        if (stratifiedExcessPotential > crustalPotential) {
            crustalPotential = stratifiedExcessPotential;
        }
    }
    if (crustalPotential > effectiveSupportForce) {
        const double supportRatio = std::clamp(effectiveSupportForce / crustalPotential, 0.0, 1.0);
        const double candidateLowerCrustExcess = std::max(0.0, felsicThickness * (1.0 - std::sqrt(supportRatio)));
        const double ductileChannel = std::max(0.0, felsicThickness - support.brittleCrustThicknessMeters);
        if (candidateLowerCrustExcess > 0.0 && ductileChannel > 0.0) {
            const auto lithosphereGeometry = planetColumns::computeColumnLithosphereGeometry(columns, columnIndex);
            const double thermalLidMeters = lithosphereGeometry.thermalLithosphereThicknessMeters;
            const double totalCrustThickness = lithosphereGeometry.totalCrustThicknessMeters;
            const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
            const double crustalThermalResistance =
                columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
                    ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
                    : 0.0;
            const double mohoTemperature = planetColumns::computeColumnMohoTemperatureKelvin(
                surfaceTemperature, columns.mantleTemperatureKelvin[columnIndex], felsicThickness, totalCrustThickness,
                thermalLidMeters, elapsedSeconds, crustalThermalResistance, columns.basaltThicknessMeters[columnIndex]);
            const double mohoPressurePascals = computeLithostaticPressurePascals(
                totalCrustThickness, columns.basaltThicknessMeters[columnIndex], felsicThickness, gravity);
            const double lowerCrustViscosity = computeLowerCrustCompositeViscosityPascalSeconds(
                mohoTemperature, mohoPressurePascals, felsicThickness, basaltThickness);

            const double thermalGradient =
                std::max((mohoTemperature - surfaceTemperature) / std::max(totalCrustThickness, 1000.0), 1.0e-3);
            const double rawEFolding =
                (material::universalGasConstantJoulesPerMoleKelvin * mohoTemperature * mohoTemperature) /
                (lowerCrustActivationEnergyJoulesPerMole * thermalGradient);
            const double maximumEFoldingThickness = 0.5 * ductileChannel;
            const double eFoldingThickness =
                std::clamp(rawEFolding, std::min(500.0, maximumEFoldingThickness), maximumEFoldingThickness);
            // Exact no-slip upper-crust + no-slip mantle-Moho Poiseuille flux integral for exponential viscosity
            // eta(z) = eta_Moho * exp((H - z) / h_e) yields integral_0^infty y * exp(-y) dy = 1.0 * h_e^3 (Bird 1991;
            // McKenzie et al. 2000, JGR 105:11029-11046).
            const double exponentialChannelCubed = eFoldingThickness * eFoldingThickness * eFoldingThickness;
            const double uniformChannelCubed = (ductileChannel * ductileChannel * ductileChannel) / 12.0;

            const double lowerCrustOnsetWeight = evaluateSpreadingSmoothStep(candidateLowerCrustExcess / 200.0) *
                                                 evaluateSpreadingSmoothStep(ductileChannel / 200.0);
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

double computeColumnContinentalEnclosureWeight(const planetColumns::PlanetColumns& columns,
                                               const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                               std::uint32_t columnIndex) noexcept {
    if (!(trappedBasinConfinementFloor > 0.0)) {
        return 0.0;
    }
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double shelfOnsetRamp =
        evaluateSpreadingSmoothStep((felsicThickness - lowerCrustContinentalMarginOnsetThicknessMeters) /
                                    lowerCrustContinentalMarginTransitionWidthMeters);
    const double confinementRatio = felsicThickness / (felsicThickness + lowerCrustContinentalConfinementScaleMeters);
    if (shelfOnsetRamp * confinementRatio >= trappedBasinConfinementFloor) {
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
            evaluateSpreadingSmoothStep((neighborFelsic - 0.5 * trappedBasinNeighborFelsicThresholdMeters) /
                                        std::max(0.5 * trappedBasinNeighborFelsicThresholdMeters, 1.0));
    }
    const double continuousOpenNeighbors = std::max(0.0, static_cast<double>(neighborCount) - continentalNeighborSum);
    const double maximumOpenThreshold = static_cast<double>(trappedBasinMaximumOpenNeighbors);
    return 1.0 - evaluateSpreadingSmoothStep((continuousOpenNeighbors - maximumOpenThreshold) / 0.8);
}

double evaluateEdgeRawLowerCrustSpreadingMassKilograms(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactEdgeMetrics& edgeMetrics,
    std::span<const double> cellDenudationExcessMeters,
    std::span<const double> cellDenudationDiffusivitySquareMetersPerSecond,
    std::span<const double> cellLowerCrustExcessMeters,
    std::span<const double> cellLowerCrustDiffusivitySquareMetersPerSecond, double substepDuration,
    std::span<const double> cellTrappedBasinEnclosureWeight,
    const planetColumns::CompactColumnGridGeometry* compactGeometryForLazyEnclosure) noexcept {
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
    const double receiverFelsic = columns.felsicThicknessMeters[receiver];
    const double receiverStratifiedNonMafic =
        receiver < columns.crustalTotalThicknessMeters.size()
            ? std::max(0.0, columns.crustalTotalThicknessMeters[receiver] - columns.basaltThicknessMeters[receiver])
            : receiverFelsic;
    const double receiverContinentalThickness = std::max(receiverFelsic, receiverStratifiedNonMafic);
    double enclosureWeight = 0.0;
    if (receiver < cellTrappedBasinEnclosureWeight.size()) {
        enclosureWeight = cellTrappedBasinEnclosureWeight[receiver];
    } else if (compactGeometryForLazyEnclosure != nullptr) {
        enclosureWeight = computeColumnContinentalEnclosureWeight(columns, *compactGeometryForLazyEnclosure, receiver);
    }
    const double continentalConfinement =
        computeReceiverContinentalConfinement(receiverContinentalThickness, enclosureWeight);
    if (!(continentalConfinement > 0.0)) {
        return 0.0;
    }
    const double denudationFluxRate =
        denudationDiffusivity * std::min(absoluteDifference, cellDenudationExcessMeters[donor]);
    const double lowerCrustFluxRate =
        lowerCrustDiffusivity * std::min(absoluteDifference, cellLowerCrustExcessMeters[donor]);
    const double donorArea = std::max(columns.grid->cellAreasSquareMeters[donor], 1.0);
    const double receiverArea = std::max(columns.grid->cellAreasSquareMeters[receiver], 1.0);
    // Discrete parabolic monotonicity cap: guarantees one edge transfer can never invert donor > receiver thickness.
    const double maximumNonInvertingMass =
        0.45 * absoluteDifference * felsicDensity * ((donorArea * receiverArea) / (donorArea + receiverArea));
    const double rawMass = std::min(continentalConfinement * (denudationFluxRate + lowerCrustFluxRate) *
                                        edgeMetrics.edgeLengthOverCenterDistance * substepDuration * felsicDensity,
                                    maximumNonInvertingMass);
    return firstIsDonor ? rawMass : -rawMass;
}

double computeMaximumLowerCrustDiffusionRatePerSecond(const planetColumns::PlanetColumns& columns,
                                                      const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                                      core::WorkQueue* workQueue, double elapsedSeconds) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return 0.0;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);
    const double felsicFactor = 0.5 * gravity * felsicBuoyancyDensity;
    const double planetaryHydrationFraction =
        planetColumns::computePlanetaryMeanSurfaceHydrationFraction(columns, workQueue);

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumRates(cellChunkCount, 0.0);
    double* chunkRatesPointer = chunkMaximumRates.data();
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumRate = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                if (!(columns.felsicThicknessMeters[columnIndex] > 1000.0)) {
                    continue;
                }
                const auto properties = computeColumnLowerCrustSpreadingProperties(
                    columns, columnIndex, gravity, felsicBuoyancyDensity, felsicFactor, elapsedSeconds,
                    planetaryHydrationFraction);
                if (!(properties.totalDiffusivitySquareMetersPerSecond > 0.0)) {
                    continue;
                }
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
                const auto& incidentEdges = grid.cellIncidentEdgeIndices[columnIndex];
                const std::size_t baseSlot = cellIndex * 6U;
                const double selfFelsic = columns.felsicThicknessMeters[columnIndex];
                double effectiveConductanceSum = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = compactGeometry.cellIncidentNeighbors[baseSlot + slot];
                    const double neighborFelsic = columns.felsicThicknessMeters[neighborIndex];
                    const double felsicDrop = selfFelsic - neighborFelsic;
                    if (!(felsicDrop > 1.0)) {
                        continue;
                    }
                    const double neighborStratifiedNonMafic =
                        neighborIndex < columns.crustalTotalThicknessMeters.size()
                            ? std::max(0.0, columns.crustalTotalThicknessMeters[neighborIndex] -
                                                columns.basaltThicknessMeters[neighborIndex])
                            : neighborFelsic;
                    const double neighborContinentalThickness = std::max(neighborFelsic, neighborStratifiedNonMafic);
                    const double enclosureWeight =
                        computeColumnContinentalEnclosureWeight(columns, compactGeometry, neighborIndex);
                    const double confinement =
                        computeReceiverContinentalConfinement(neighborContinentalThickness, enclosureWeight);
                    if (!(confinement > 0.0)) {
                        continue;
                    }
                    const double excessSlopeFactor = std::min(1.0, properties.effectiveExcessOrogenMeters / felsicDrop);
                    effectiveConductanceSum += edgeMetricsPointer[incidentEdges[slot]].edgeLengthOverCenterDistance *
                                               confinement * excessSlopeFactor;
                }
                if (!(effectiveConductanceSum > 0.0)) {
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double cellRatePerSecond =
                    (properties.totalDiffusivitySquareMetersPerSecond / cellArea) * effectiveConductanceSum;
                localMaximumRate = std::max(localMaximumRate, cellRatePerSecond);
            }
            chunkRatesPointer[chunkIndex] = localMaximumRate;
        });

    double globalMaximumRate = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        globalMaximumRate = std::max(globalMaximumRate, chunkRatesPointer[chunkIndex]);
    }
    return globalMaximumRate;
}

} // namespace derivean::simulation::columnTectonics
