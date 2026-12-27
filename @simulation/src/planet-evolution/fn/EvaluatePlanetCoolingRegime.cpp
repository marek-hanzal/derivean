#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"

#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planetEvolution::detail {

// Estimates the physical radiative cooling timescales [s] from current planetary surface/mantle state:
// 1. crustAndMantleLockUpSeconds: time across the next Delta-phi ~ 0.15 solidification step including coupled
//    upper-mantle enthalpy + latent heat while convecting above 3 GPa lock-up. Automatically tightens to < 1 yr during
//    fast vacuum crust quench (preventing P1-T9 overshoot past phi = 0.438) and widens to ~1..10 kyr under thick steam.
// 2. silicateRadiativeQuenchSeconds: time to cool the radiating basalt crust by Delta T = 20 K at current mean surface
//    temperature and atmospheric greenhouse blanketing, clamped to [60 s, 1000 yr].
CrustCoolingTimescales estimateCrustCoolingTimescales(const planetColumns::PlanetColumns& columns) noexcept {
    CrustCoolingTimescales timescales{};
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U || !columns.grid) {
        return timescales;
    }
    const auto& grid = *columns.grid;
    double weightedTemperature = 0.0;
    double weightedMantleTemperature = 0.0;
    double weightedSolidAngle = 0.0;
    double minimumCrustMassPerArea = 1.0e30;
    double minimumMantleMassPerArea = 1.0e30;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        weightedTemperature += solidAngle * columns.surfaceTemperatureKelvin[columnIndex];
        weightedMantleTemperature += solidAngle * columns.mantleTemperatureKelvin[columnIndex];
        weightedSolidAngle += solidAngle;
        const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
        const double crustMassPerArea =
            (columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex] +
             columns.surfaceIronMassKilograms[columnIndex]) /
            area;
        const double mantleMassPerArea = columns.mantleMassKilograms[columnIndex] / area;
        minimumCrustMassPerArea = std::min(minimumCrustMassPerArea, crustMassPerArea);
        minimumMantleMassPerArea = std::min(minimumMantleMassPerArea, mantleMassPerArea);
    }
    const double meanSurfaceTemperature =
        weightedSolidAngle > 0.0 ? std::max(weightedTemperature / weightedSolidAngle, 200.0) : 1400.0;
    const double meanMantleTemperature =
        weightedSolidAngle > 0.0 ? std::max(weightedMantleTemperature / weightedSolidAngle, 1400.0) : 1900.0;
    const double blanketing = (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0)
                                  ? std::max(columns.atmosphere.greenhouseBlanketingFactor, 1.0)
                                  : 1.0;
    constexpr double referenceEmissivity = 0.94;
    constexpr double stefanBoltzmann = 5.670374419e-8;
    const double temperatureFourth =
        meanSurfaceTemperature * meanSurfaceTemperature * meanSurfaceTemperature * meanSurfaceTemperature;
    const double radiativeFluxWattsPerSquareMeter =
        std::max((referenceEmissivity * stefanBoltzmann * temperatureFourth) / blanketing, 100.0);
    const double effectiveMinimumCrustMassPerArea = std::max(minimumCrustMassPerArea, 1.0e5);
    const double crustBandEnthalpyPerSquareMeter =
        effectiveMinimumCrustMassPerArea * (0.15 * planetColumns::basaltLatentHeatOfFusionJoulesPerKilogram +
                                            30.0 * planetColumns::basaltSpecificHeatCapacityJoulesPerKilogramKelvin);
    const auto& mantlePhase = planetColumns::upperMantlePhaseProperties();
    const double mantleLiquidFraction = planetColumns::mantleLiquidFractionFromTemperature(meanMantleTemperature);
    const double mantleMobility =
        0.5 * (1.0 + std::erf((mantleLiquidFraction - planetColumns::crustMeltPercolationThreshold) / 0.08));
    const double mantleBandEnthalpyPerSquareMeter =
        mantleMobility * std::max(minimumMantleMassPerArea, 1.0e6) *
        (0.05 * mantlePhase.latentHeatJoulesPerKilogram + 25.0 * mantlePhase.specificHeatJoulesPerKilogramKelvin);
    constexpr double silicateQuenchTemperatureDropKelvin = 20.0;
    const double rawSilicateQuenchSeconds =
        (effectiveMinimumCrustMassPerArea * planetColumns::basaltSpecificHeatCapacityJoulesPerKilogramKelvin *
         silicateQuenchTemperatureDropKelvin) /
        radiativeFluxWattsPerSquareMeter;
    timescales.crustAndMantleLockUpSeconds =
        (crustBandEnthalpyPerSquareMeter + mantleBandEnthalpyPerSquareMeter) / radiativeFluxWattsPerSquareMeter;
    timescales.silicateRadiativeQuenchSeconds =
        std::clamp(rawSilicateQuenchSeconds, 60.0, 1000.0 * chronology::secondsPerJulianYear);
    timescales.meanSurfaceTemperatureKelvin = meanSurfaceTemperature;
    return timescales;
}

// Evaluates whether every column lies safely above Costa percolation solid-crust competence onset (competence == 0.0
// identically for all phi >= 0.44; safety margin phi >= 0.55 guarantees every bolide is a molten splash with zero
// crater or brittle fracture even across a batched magma-ocean cooling window). Scans all columns unconditionally so
// anyHotSilicateSurface is strictly invariant to column ordering.
ZeroCompetenceMoltenStatus inspectZeroCompetenceMagmaOcean(const planetColumns::PlanetColumns& columns) noexcept {
    ZeroCompetenceMoltenStatus status{};
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        return status;
    }
    status.allZeroCompetence = true;
    status.allDeepMolten = true;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const double liquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
            columns.surfaceTemperatureKelvin[columnIndex], columns.surfaceLiquidFraction[columnIndex],
            columns.lithosphereThicknessMeters[columnIndex]);
        if (liquidFraction < zeroCompetenceSafetyMeltThreshold) {
            status.allZeroCompetence = false;
            status.allDeepMolten = false;
        } else if (liquidFraction < zeroCompetenceHighMeltThreshold) {
            status.allDeepMolten = false;
        }
        if (columns.surfaceTemperatureKelvin[columnIndex] > hotSilicateRockRainTemperatureThresholdKelvin) {
            status.anyHotSilicateSurface = true;
        }
    }
    return status;
}

bool hasActiveFluidLidSolidification(const planetColumns::PlanetColumns& columns) noexcept {
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        return false;
    }
    const std::uint32_t thresholdCount = (cellCount + 99U) / 100U;
    std::uint32_t fluidLidCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (planetColumns::hasSurfaceAccessibleFluidLidMelt(columns.surfaceTemperatureKelvin[columnIndex],
                                                            columns.surfaceLiquidFraction[columnIndex],
                                                            columns.lithosphereThicknessMeters[columnIndex]) &&
            columnImpacts::computeColumnSolidCrustCompetence(columns, columnIndex) < 0.99) {
            ++fluidLidCount;
            if (fluidLidCount >= thresholdCount) {
                return true;
            }
        }
    }
    return false;
}

bool requiresThinLithosphereSubwindowing(const planetColumns::PlanetColumns& columns) noexcept {
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        return false;
    }
    const std::uint32_t thresholdCount = (cellCount + 99U) / 100U;
    std::uint32_t thinLidCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (columns.lithosphereThicknessMeters[columnIndex] < 2000.0 ||
            planetColumns::hasSurfaceAccessiblePercolatingMelt(columns.surfaceTemperatureKelvin[columnIndex],
                                                               columns.surfaceLiquidFraction[columnIndex],
                                                               columns.lithosphereThicknessMeters[columnIndex])) {
            ++thinLidCount;
            if (thinLidCount >= thresholdCount) {
                return true;
            }
        }
    }
    return false;
}

// Determines whether atmospheric phase equilibrium, weathering, or silicate-vapor coupling is physically active on
// this state so completely airless, volatile-free, sub-2000 K runs avoid unnecessary Strang thermal deferral.
bool hasActiveAtmospherePath(const planetColumns::PlanetColumns& columns) noexcept {
    if (!columns.parameters.enableAtmosphere) {
        return false;
    }
    if (columns.atmosphere.totalAtmosphericGasMassKilograms() > 0.0 ||
        columns.atmosphere.totalPlanetaryVolatileMassKilograms() > 0.0) {
        return true;
    }
    const std::uint32_t cellCount = columns.columnCount();
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (columns.waterMassKilograms[columnIndex] > 0.0 ||
            columns.surfaceTemperatureKelvin[columnIndex] > hotSilicateRockRainTemperatureThresholdKelvin ||
            columns.crustTemperatureKelvin[columnIndex] > hotSilicateRockRainTemperatureThresholdKelvin) {
            return true;
        }
    }
    return false;
}

time::ExactSeconds computeNextCoupledSubstepEnd(const planetColumns::PlanetColumns& columns,
                                                const time::ExactSeconds& substepCursor,
                                                const time::ExactSeconds& intervalEnd,
                                                bool atmospherePathActiveAtStart) noexcept {
    const time::ExactSeconds remainingInterval = intervalEnd - substepCursor;
    const double remainingSeconds = remainingInterval.toDouble();
    const bool needsRapidAtmosphereSubstep =
        atmospherePathActiveAtStart &&
        (hasActiveFluidLidSolidification(columns) || requiresThinLithosphereSubwindowing(columns) ||
         columns.atmosphere.carbonDioxidePartialPressurePascals > 2.0e5) &&
        remainingSeconds > maximumRapidAtmosphereCoupledStepSeconds;
    const double effectiveMaximumSubstepSeconds =
        needsRapidAtmosphereSubstep ? maximumRapidAtmosphereCoupledStepSeconds : maximumCoupledPhysicalStepSeconds;
    const std::uint32_t remainingSubsteps =
        static_cast<std::uint32_t>(std::max(1.0, std::ceil(remainingSeconds / effectiveMaximumSubstepSeconds)));
    return (remainingSubsteps <= 1U)
               ? intervalEnd
               : (substepCursor + time::scaleExactSecondsByFraction(remainingInterval, 1U, remainingSubsteps));
}

bool shouldUseSubwindowedThermalBolidePath(const planetColumns::PlanetColumns& columns,
                                           const time::PhysicalInterval& substepInterval,
                                           bool atmospherePathActiveAtStart) noexcept {
    const bool activeFluidLid = hasActiveFluidLidSolidification(columns);
    const bool thinLidLongStep = requiresThinLithosphereSubwindowing(columns) &&
                                 substepInterval.durationSeconds.toDouble() > thinLithosphereSubwindowThresholdSeconds;
    return (columns.parameters.enableBolideBombardment || atmospherePathActiveAtStart) &&
           ((activeFluidLid && substepInterval.durationSeconds > time::ExactSeconds{1}) || thinLidLongStep);
}

} // namespace derivean::simulation::planetEvolution::detail
