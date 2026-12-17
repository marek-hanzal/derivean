// Cohesive thermo-viscous solidifying gravity current operator (311 lines): evaluates Huppert (1982) lubrication +
// Roscoe (1952) Einstein-Roscoe crystal-fraction viscosity lockup, advects fluid temperature conservatively, and
// solidifies thin Stefan-Boltzmann-cooled margins conservatively into intactElevationMeters as dark quenched levees.
#include "regional-crust-cascade/fn/StepConservativeGravityCurrent.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::regionalCrustCascade {
namespace {

[[nodiscard]] inline double smoothstepUnit(double value, double edgeStart, double edgeEnd) noexcept {
    if (!(edgeEnd > edgeStart)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double fraction = std::clamp((value - edgeStart) / (edgeEnd - edgeStart), 0.0, 1.0);
    return fraction * fraction * (3.0 - 2.0 * fraction);
}

[[nodiscard]] inline double computeCrystalFraction(double temperatureKelvin, double solidusKelvin,
                                                   double liquidusKelvin) noexcept {
    const double meltingSpan = std::max(liquidusKelvin - solidusKelvin, 20.0);
    return std::clamp((liquidusKelvin - temperatureKelvin) / meltingSpan, 0.0, 1.0);
}

[[nodiscard]] inline double computeEinsteinRoscoeViscosity(double baseViscosityPascalSeconds,
                                                           double crystalFraction) noexcept {
    // Roscoe (1952) suspension viscosity mu(phi) = mu_0 * (1 - phi / phi_m)^(-2.5), smoothly capped near phi_m = 0.60
    // so chilled margins stiffen sharply into self-confining levees while hot channel cores remain mobile.
    const double cappedCrystal = std::min(std::max(crystalFraction, 0.0), 0.96 * maximumCrystalPackingFraction);
    const double liquidClearance = std::max(1.0 - cappedCrystal / maximumCrystalPackingFraction, 0.04);
    return std::max(baseViscosityPascalSeconds, 1.0e-6) * std::pow(liquidClearance, -einsteinRoscoeViscosityExponent);
}

[[nodiscard]] inline double computeCoolingMarginLockedViscosity(double baseViscosityPascalSeconds,
                                                                double donorThicknessMeters) noexcept {
    // Grid-independent physical chilled-margin toe thickness (Griffiths & Fink 1992; Huppert 1982).
    constexpr double physicalChillThicknessMeters = 0.85;
    const double coolingRatio =
        physicalChillThicknessMeters / (donorThicknessMeters + 0.22 * physicalChillThicknessMeters);
    const double lockupExponent = std::min(4.5 * coolingRatio, 12.0);
    return std::max(baseViscosityPascalSeconds, 1.0e-6) * std::exp(lockupExponent);
}

[[nodiscard]] inline double computeGravityCurrentFaceDischarge(double fluidDensityKilogramsPerCubicMeter,
                                                               double lockedViscosityPascalSeconds,
                                                               double gravityMetersPerSecondSquared,
                                                               double donorThicknessMeters, double headDropMeters,
                                                               double faceSpacingMeters,
                                                               double faceLengthMeters) noexcept {
    const double viscousMobility = (fluidDensityKilogramsPerCubicMeter * gravityMetersPerSecondSquared *
                                    donorThicknessMeters * donorThicknessMeters * donorThicknessMeters) /
                                   (3.0 * std::max(lockedViscosityPascalSeconds, 1.0e-6));
    const double viscousDischarge = viscousMobility * (headDropMeters / faceSpacingMeters) * faceLengthMeters;
    const double inertialDischarge =
        donorThicknessMeters *
        std::sqrt(gravityMetersPerSecondSquared * std::max(donorThicknessMeters, headDropMeters)) * faceLengthMeters;
    return std::min(viscousDischarge, inertialDischarge);
}

} // namespace

void stepConservativeSurfaceFluidGravityCurrent(
    std::uint32_t sideCells, double gravityMetersPerSecondSquared, double stepDurationSeconds,
    std::span<const float> cellSpacingMetersU, std::span<const float> cellSpacingMetersV,
    std::span<const float> cellAreaSquareMeters, std::span<const float> fluidDensityKilogramsPerCubicMeter,
    std::span<const float> effectiveViscosityPascalSeconds, std::vector<float>& elevationMetersInOut,
    std::vector<float>& emplacedFluidThicknessMetersInOut, ConservativeHillslopeScratch& scratch,
    core::WorkQueue* workQueue, ThermoViscousSolidificationState* solidification) {
    const std::size_t totalCells = static_cast<std::size_t>(sideCells) * sideCells;
    if (sideCells < 3U || elevationMetersInOut.size() != totalCells ||
        emplacedFluidThicknessMetersInOut.size() != totalCells ||
        fluidDensityKilogramsPerCubicMeter.size() != totalCells ||
        effectiveViscosityPascalSeconds.size() != totalCells || !(gravityMetersPerSecondSquared > 0.0) ||
        !(stepDurationSeconds > 0.0)) {
        return;
    }

    const bool useSolidification = solidification != nullptr && solidification->intactElevationMetersInOut != nullptr &&
                                   solidification->fluidTemperatureKelvinInOut != nullptr &&
                                   solidification->quenchedCrustFractionInOut != nullptr &&
                                   solidification->intactElevationMetersInOut->size() == totalCells &&
                                   solidification->fluidTemperatureKelvinInOut->size() == totalCells &&
                                   solidification->quenchedCrustFractionInOut->size() == totalCells;

    scratch.faceFluxEastCubicMeters.assign(totalCells, 0.0f);
    scratch.faceFluxSouthCubicMeters.assign(totalCells, 0.0f);
    scratch.nextElevationMeters.resize(totalCells);
    scratch.nextFluidThicknessMeters.resize(totalCells);
    if (useSolidification) {
        scratch.nextFluidTemperatureKelvin.resize(totalCells);
    }

    const double solidusKelvin = useSolidification ? solidification->solidusTemperatureKelvin : 1'320.0;
    const double liquidusKelvin =
        useSolidification ? std::max(solidification->liquidusTemperatureKelvin, solidusKelvin + 20.0) : 1'520.0;
    const double ambientKelvin = useSolidification ? std::max(solidification->ambientTemperatureKelvin, 50.0) : 280.0;
    const double emissivity = useSolidification ? std::clamp(solidification->thermalEmissivity, 0.2, 1.0) : 0.92;
    const double coolingSeconds =
        useSolidification ? std::max(solidification->radiativeCoolingDurationSeconds, 0.0) : 0.0;

    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            const bool computeSouth = (row + 1U) < sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const double centerSurface = static_cast<double>(elevationMetersInOut[center]);
                const double centerFluid = static_cast<double>(emplacedFluidThicknessMetersInOut[center]);

                const auto computeFaceVolume = [&](std::size_t neighbor, double faceSpacing,
                                                   double faceLength) noexcept -> float {
                    const double neighborFluid = static_cast<double>(emplacedFluidThicknessMetersInOut[neighbor]);
                    if (!(centerFluid > 1.0e-3) && !(neighborFluid > 1.0e-3)) {
                        return 0.0f;
                    }
                    const double deltaSurface = static_cast<double>(elevationMetersInOut[neighbor]) - centerSurface;
                    if (deltaSurface == 0.0) {
                        return 0.0f;
                    }
                    const bool flowsFromCenter = deltaSurface < 0.0;
                    const std::size_t donor = flowsFromCenter ? center : neighbor;
                    const double donorThickness = flowsFromCenter ? centerFluid : neighborFluid;
                    if (!(donorThickness > 1.0e-3)) {
                        return 0.0f;
                    }
                    const double headDrop = std::abs(deltaSurface);
                    const double density =
                        std::max(static_cast<double>(fluidDensityKilogramsPerCubicMeter[donor]), 1.0);
                    const double baseViscosity =
                        std::max(static_cast<double>(effectiveViscosityPascalSeconds[donor]), 1.0e-6);
                    double lockedViscosity = computeCoolingMarginLockedViscosity(baseViscosity, donorThickness);
                    if (useSolidification) {
                        const double donorTemperature =
                            static_cast<double>((*solidification->fluidTemperatureKelvinInOut)[donor]);
                        const double crystalFraction =
                            computeCrystalFraction(donorTemperature, solidusKelvin, liquidusKelvin);
                        lockedViscosity = computeEinsteinRoscoeViscosity(lockedViscosity, crystalFraction);
                    }
                    const double dischargeRate =
                        computeGravityCurrentFaceDischarge(density, lockedViscosity, gravityMetersPerSecondSquared,
                                                           donorThickness, headDrop, faceSpacing, faceLength);
                    const double donorArea = static_cast<double>(cellAreaSquareMeters[donor]);
                    const double maximumPositiveVolume =
                        std::min(0.18 * donorArea * headDrop, 0.20 * donorArea * donorThickness);
                    const double volumeMagnitude = std::min(dischargeRate * stepDurationSeconds, maximumPositiveVolume);
                    return static_cast<float>(flowsFromCenter ? volumeMagnitude : -volumeMagnitude);
                };

                if (column + 1U < sideCells) {
                    const std::size_t east = center + 1U;
                    scratch.faceFluxEastCubicMeters[center] = computeFaceVolume(
                        east, 0.5 * (static_cast<double>(cellSpacingMetersU[center]) + cellSpacingMetersU[east]),
                        0.5 * (static_cast<double>(cellSpacingMetersV[center]) + cellSpacingMetersV[east]));
                }
                if (computeSouth) {
                    const std::size_t south = center + sideCells;
                    scratch.faceFluxSouthCubicMeters[center] = computeFaceVolume(
                        south, 0.5 * (static_cast<double>(cellSpacingMetersV[center]) + cellSpacingMetersV[south]),
                        0.5 * (static_cast<double>(cellSpacingMetersU[center]) + cellSpacingMetersU[south]));
                }
            }
        }
    });

    const double ambientFourthPower = ambientKelvin * ambientKelvin * ambientKelvin * ambientKelvin;
    const double specificHeat = referenceSilicateSpecificHeatJoulesPerKilogramKelvin;
    const double latentHeat = referenceSilicateLatentHeatOfFusionJoulesPerKilogram;
    const double meltingSpan = std::max(liquidusKelvin - solidusKelvin, 20.0);
    const auto temperatureToSpecificEnthalpy = [&](double temperatureKelvin) noexcept -> double {
        const double liquidFraction = 1.0 - computeCrystalFraction(temperatureKelvin, solidusKelvin, liquidusKelvin);
        return specificHeat * std::max(temperatureKelvin - ambientKelvin, 0.0) + latentHeat * liquidFraction;
    };
    const auto specificEnthalpyToTemperature = [&](double enthalpyJoulesPerKilogram) noexcept -> double {
        if (!(enthalpyJoulesPerKilogram > 0.0)) {
            return ambientKelvin;
        }
        const double solidusEnthalpy = specificHeat * std::max(solidusKelvin - ambientKelvin, 0.0);
        if (enthalpyJoulesPerKilogram <= solidusEnthalpy) {
            return ambientKelvin + enthalpyJoulesPerKilogram / specificHeat;
        }
        const double liquidusEnthalpy = solidusEnthalpy + specificHeat * meltingSpan + latentHeat;
        if (enthalpyJoulesPerKilogram <= liquidusEnthalpy) {
            const double fraction =
                (enthalpyJoulesPerKilogram - solidusEnthalpy) / std::max(specificHeat * meltingSpan + latentHeat, 1.0);
            return solidusKelvin + fraction * meltingSpan;
        }
        return liquidusKelvin + (enthalpyJoulesPerKilogram - liquidusEnthalpy) / specificHeat;
    };

    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                if (row == 0U || row + 1U == sideCells || column == 0U || column + 1U == sideCells) {
                    scratch.nextElevationMeters[center] = elevationMetersInOut[center];
                    scratch.nextFluidThicknessMeters[center] = emplacedFluidThicknessMetersInOut[center];
                    if (useSolidification) {
                        scratch.nextFluidTemperatureKelvin[center] =
                            (*solidification->fluidTemperatureKelvinInOut)[center];
                    }
                    continue;
                }
                const float fluxWest = scratch.faceFluxEastCubicMeters[center - 1U];
                const float fluxEast = scratch.faceFluxEastCubicMeters[center];
                const float fluxNorth = scratch.faceFluxSouthCubicMeters[center - sideCells];
                const float fluxSouth = scratch.faceFluxSouthCubicMeters[center];
                const float netVolume = (fluxWest - fluxEast) + (fluxNorth - fluxSouth);
                const float area = std::max(cellAreaSquareMeters[center], 1.0f);
                const float deltaMeters = netVolume / area;
                const float oldFluid = emplacedFluidThicknessMetersInOut[center];
                float updatedFluid = std::max(0.0f, oldFluid + deltaMeters);
                scratch.nextElevationMeters[center] = elevationMetersInOut[center] + deltaMeters;

                if (useSolidification) {
                    const auto& temperatures = *solidification->fluidTemperatureKelvinInOut;
                    double cellTemperature = static_cast<double>(temperatures[center]);
                    if (updatedFluid > 1.0e-4f) {
                        // Sweep-order-independent conservative upwind enthalpy advection (outgoing deducted once from
                        // oldVolume, incoming accumulated purely additively across all 4 faces).
                        const double oldVolume = static_cast<double>(oldFluid) * static_cast<double>(area);
                        const double outgoingVolume =
                            std::min(oldVolume, std::max(0.0, static_cast<double>(-fluxWest)) +
                                                    std::max(0.0, static_cast<double>(fluxEast)) +
                                                    std::max(0.0, static_cast<double>(-fluxNorth)) +
                                                    std::max(0.0, static_cast<double>(fluxSouth)));
                        const double remainingVolume = std::max(oldVolume - outgoingVolume, 0.0);
                        double volumeSum = remainingVolume;
                        double enthalpySum = remainingVolume * temperatureToSpecificEnthalpy(cellTemperature);
                        const auto addIncomingFace = [&](float signedFluxIntoCenter, std::size_t neighbor) noexcept {
                            if (signedFluxIntoCenter > 0.0f) {
                                const double incoming = static_cast<double>(signedFluxIntoCenter);
                                volumeSum += incoming;
                                enthalpySum += incoming * temperatureToSpecificEnthalpy(
                                                              static_cast<double>(temperatures[neighbor]));
                            }
                        };
                        addIncomingFace(fluxWest, center - 1U);
                        addIncomingFace(-fluxEast, center + 1U);
                        addIncomingFace(fluxNorth, center - sideCells);
                        addIncomingFace(-fluxSouth, center + sideCells);
                        if (volumeSum > 1.0e-6) {
                            cellTemperature = std::clamp(specificEnthalpyToTemperature(enthalpySum / volumeSum),
                                                         ambientKelvin, liquidusKelvin + 200.0);
                        }

                        // Single-budget Stefan-Boltzmann radiative enthalpy loss: piecewise exact c_p outside
                        // [T_sol, T_liq] and c_p + L/(T_liq - T_sol) inside; solidifies only the newly crystallized
                        // fraction without double-counting radiative flux.
                        if (coolingSeconds > 0.0 && cellTemperature > ambientKelvin) {
                            const double initialCrystalFraction =
                                computeCrystalFraction(cellTemperature, solidusKelvin, liquidusKelvin);
                            const double tempSquared = cellTemperature * cellTemperature;
                            const double radiantFlux = emissivity *
                                                       stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                                       std::max(tempSquared * tempSquared - ambientFourthPower, 0.0);
                            const double density =
                                std::max(static_cast<double>(fluidDensityKilogramsPerCubicMeter[center]), 500.0);
                            const double currentEnthalpy = temperatureToSpecificEnthalpy(cellTemperature);
                            const double enthalpyDrop = (radiantFlux * coolingSeconds) /
                                                        (density * std::max(static_cast<double>(updatedFluid), 0.25));
                            const double cooledEnthalpy =
                                currentEnthalpy / (1.0 + enthalpyDrop / std::max(currentEnthalpy, 1.0));
                            cellTemperature = specificEnthalpyToTemperature(cooledEnthalpy);

                            const double updatedCrystalFraction =
                                computeCrystalFraction(cellTemperature, solidusKelvin, liquidusKelvin);
                            const double deltaCrystalFraction =
                                std::max(0.0, updatedCrystalFraction - initialCrystalFraction);
                            const double lockupFraction = smoothstepUnit(updatedCrystalFraction, 0.55, 0.95);
                            const double solidifyFraction =
                                std::clamp(std::max(deltaCrystalFraction, lockupFraction), 0.0, 1.0);
                            const double solidifyMeters =
                                std::min<double>(static_cast<double>(updatedFluid),
                                                 solidifyFraction * static_cast<double>(updatedFluid));
                            if (solidifyMeters > 0.0) {
                                (*solidification->intactElevationMetersInOut)[center] +=
                                    static_cast<float>(solidifyMeters);
                                updatedFluid = std::max(0.0f, updatedFluid - static_cast<float>(solidifyMeters));
                                const float oldCrust = (*solidification->quenchedCrustFractionInOut)[center];
                                const float addedOpacity =
                                    static_cast<float>(1.0 - std::exp(-std::min(solidifyMeters / 0.45, 20.0)));
                                (*solidification->quenchedCrustFractionInOut)[center] =
                                    std::clamp(oldCrust + (1.0f - oldCrust) * addedOpacity, 0.0f, 1.0f);
                            }
                        }
                    } else {
                        cellTemperature = static_cast<double>(ambientKelvin);
                    }
                    scratch.nextFluidTemperatureKelvin[center] = static_cast<float>(cellTemperature);
                }
                scratch.nextFluidThicknessMeters[center] = updatedFluid;
            }
        }
    });

    elevationMetersInOut.swap(scratch.nextElevationMeters);
    emplacedFluidThicknessMetersInOut.swap(scratch.nextFluidThicknessMeters);
    if (useSolidification) {
        solidification->fluidTemperatureKelvinInOut->swap(scratch.nextFluidTemperatureKelvin);
    }
}

} // namespace derivean::engine::regionalCrustCascade
