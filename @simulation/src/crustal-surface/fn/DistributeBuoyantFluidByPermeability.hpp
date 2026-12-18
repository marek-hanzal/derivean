#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

struct SurfaceFluidPermeabilityDistribution {
    std::vector<std::uint32_t> sourceCells;
    std::vector<double> sourceWeights;
};

struct PendingVolatileCondensationDeposit {
    std::uint32_t cellIndex = 0U;
    std::uint8_t volatileSpeciesKey = 0U;
    std::uint32_t sourceColumnIndex = 0U;
    double volumeCubicMeters = 0.0;
};

[[nodiscard]] inline double computeFourthPowerValue(double value) noexcept {
    const double squared = value * value;
    return squared * squared;
}

// Continuous liquid fraction in [0, 1] supporting both broad melting intervals (silicates)
// and sharp phase transitions where solidus == liquidus (pure molecular fluids such as H2O).
[[nodiscard]] double computeFluidLiquidFraction(double temperatureKelvin, double solidusTemperatureKelvin,
                                                double liquidusTemperatureKelvin) noexcept;

// Semi-implicit Stefan-Boltzmann radiative cooling over one transport substep.
[[nodiscard]] inline double coolSurfaceFluidRadiatively(double initialTemperatureKelvin,
                                                        double ambientTemperatureKelvin, double thicknessMeters,
                                                        double densityKilogramsPerCubicMeter,
                                                        double specificHeatJoulesPerKilogramKelvin, double emissivity,
                                                        double exposedCrustFraction, double durationSeconds) noexcept {
    if (!(initialTemperatureKelvin > ambientTemperatureKelvin) || !(durationSeconds > 0.0)) {
        return std::max(initialTemperatureKelvin, ambientTemperatureKelvin);
    }
    // Match updateSurfaceFluidCellSubstepLimit heat capacity exactly (no artificial 1 mm thickness floor) so thin
    // mobile films (1e-6..1e-3 m) radiate at their actual heat capacity instead of trapping cooling substeps.
    const double heatCapacityPerSquareMeter = std::max(
        densityKilogramsPerCubicMeter * specificHeatJoulesPerKilogramKelvin * std::max(thicknessMeters, 0.0), 1.0);
    const double radiationCoefficient = std::max(emissivity * exposedCrustFraction, 1.0e-3) *
                                        material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    double temperature = initialTemperatureKelvin;
    const double ambientFourth = computeFourthPowerValue(ambientTemperatureKelvin);
    const double substepSeconds = durationSeconds * 0.25;
    for (int step = 0; step < 4; ++step) {
        const double excessFourth = std::max(0.0, computeFourthPowerValue(temperature) - ambientFourth);
        if (!(excessFourth > 0.0)) {
            return ambientTemperatureKelvin;
        }
        const double coolingRate = (radiationCoefficient * excessFourth) / heatCapacityPerSquareMeter;
        const double temperatureGap = temperature - ambientTemperatureKelvin;
        const double decayRatio = (coolingRate * substepSeconds) / std::max(temperatureGap, 1.0);
        temperature = ambientTemperatureKelvin + temperatureGap / (1.0 + decayRatio);
    }
    return std::max(temperature, ambientTemperatureKelvin);
}

// Distributes ascending buoyant fluid across a parent mantle column's smooth C0 barycentric hat support (or child cells
// when barycentricHatWeights is empty) strictly proportional to hatWeight * hydraulicPermeability(damage, strainRate)
// * solidAngle, conserving exact total volume without coarse L_mantle hexagonal seams.
[[nodiscard]] SurfaceFluidPermeabilityDistribution distributeBuoyantFluidByPermeability(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const std::uint32_t> supportCells,
    const CrustalSurfaceState& state, std::span<const double> barycentricHatWeights = {});

// Read-only evaluation of exsolved volatile condensation against the shared pre-commit L_surface snapshot,
// appending per-cell volume deposits for joint order-independent commit.
void accumulateExsolvedVolatileCondensation(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                            double radiusSquaredSquareMeters,
                                            const SurfaceFluidPermeabilityDistribution& distribution,
                                            const SurfaceFluidSourceRecord& record,
                                            const CrustalSurfaceState& preCommitState,
                                            std::vector<PendingVolatileCondensationDeposit>& pendingDepositsOut);

// Canonically sorts and jointly commits all accumulated volatile condensation deposits into Surface Cap,
// guaranteeing bitwise order independence (A->B == B->A) and returning exact total condensed volume [m^3].
[[nodiscard]] double commitAccumulatedVolatileCondensation(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double radiusSquaredSquareMeters,
    std::vector<PendingVolatileCondensationDeposit>& pendingDepositsInOut, CrustalSurfaceState& stateInOut,
    const SpeciesPropertyLookup* lookup = nullptr);

} // namespace derivean::simulation::crustalSurface
