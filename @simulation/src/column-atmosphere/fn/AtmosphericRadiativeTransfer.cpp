#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"

#include "atmosphere-state/fn/AtmosphericRayleighOptics.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransferInternal.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere {
namespace {

void populateShortwaveAlbedoAndCondensates(const detail::AtmosphericRadiativeColumnState& columnState,
                                           double surfaceGravityMetersPerSecondSquared, double temperatureKelvin,
                                           double clampedBareAlbedo,
                                           AtmosphericRadiativeProperties& propertiesInOut) noexcept {
    // Authoritative subcritical condensate diagnostics: in a global-mean 1D column, adiabatic lifting condensation
    // (LCL) aloft begins forming clouds smoothly across 50%..98% global-mean surface relative saturation, tapers
    // smoothly to zero approaching water's 647.096 K critical point (zero discontinuous albedo/cloud cliff), and stays
    // strictly zero below 50% relative saturation or above 647.096 K (no liquid/vapor phase boundary).
    double steamSaturation = 0.0;
    if (std::isfinite(columnState.waterSaturationPressurePascals) && columnState.waterSaturationPressurePascals > 0.0 &&
        columnState.waterVaporPartialPressurePascals > 0.0) {
        const double columnFactor = computeWaterVaporColumnCompressionFactor(
            columnState.dryHydrostaticPressurePascals, columnState.waterSaturationPressurePascals);
        const double relativeHumidity = columnState.waterVaporPartialPressurePascals /
                                        std::max(columnFactor * columnState.waterSaturationPressurePascals, 1.0);
        const double criticalApproachTaper =
            1.0 - math::evaluateSmoothStep(waterCriticalPointTemperatureKelvin - 32.0,
                                           waterCriticalPointTemperatureKelvin, temperatureKelvin);
        steamSaturation = math::evaluateSmoothStep(0.50, 0.98, relativeHumidity) * criticalApproachTaper;
    }
    // No unmodeled particulate aerosol inventory exists in Slice A1; keep hazeOpticalFraction strictly zero so
    // rendering reflects only authoritative gas Rayleigh scattering and real H2O / silicate condensates.
    const double hazeFraction = 0.0;
    const double silicateBars = columnState.silicateVaporPartialPressurePascals / standardAtmospherePascals;
    const double silicateRelativeSaturation =
        (columnState.silicateSaturationPressurePascals > 0.0 && columnState.silicateVaporPartialPressurePascals > 0.0)
            ? (columnState.silicateVaporPartialPressurePascals / columnState.silicateSaturationPressurePascals)
            : 0.0;
    const double silicateCondensate = silicateBars > 0.0
                                          ? (math::evaluateSmoothStep(0.50, 0.98, silicateRelativeSaturation) *
                                             std::clamp(silicateBars / (silicateBars + 0.08), 0.0, 1.0))
                                          : 0.0;

    // Physical shortwave Bond albedo strictly from real atmospheric constituents (zero fabricated CO2 aerosol haze):
    // 1. Two-stream molecular Rayleigh backscattering weighted by exact Dalton mole fractions (Lacis & Hansen 1974;
    //    Sneep & Ubachs 2005), attenuated smoothly by near-IR H2O shortwave solar absorption in thick steam
    //    atmospheres (Goldblatt et al. 2013; Kopparapu et al. 2013) to enable true Venus-insolation runaway greenhouse.
    const double rayleighColumnOpticalDepth =
        earthReferenceRayleighOpticalDepthAtFiveHundredNanometers *
        atmosphereState::computeRayleighColumnMultiplier(
            columnState.effectiveTotalPressurePascals, surfaceGravityMetersPerSecondSquared,
            columnState.meanMolarMassKilogramsPerMole, columnState.nitrogenMoleFraction,
            columnState.carbonDioxideMoleFraction, columnState.waterVaporMoleFraction,
            columnState.silicateVaporMoleFraction);
    const double waterColumnMassPerSquareMeter =
        columnState.effectiveWaterVaporMassKilograms / columnState.effectiveSurfaceAreaSquareMeters;
    const double waterShortwaveRayleighTransmission =
        1.0 - 0.45 * std::sqrt(waterColumnMassPerSquareMeter / (waterColumnMassPerSquareMeter + 2500.0));
    const double rayleighAlbedo =
        0.48 * (rayleighColumnOpticalDepth / (rayleighColumnOpticalDepth + 2.2)) * waterShortwaveRayleighTransmission;
    // 2. Smooth zero-at-zero condensing water-cloud albedo (strictly zero in dry/frozen air; ~0.21 on 288 K Earth),
    //    smoothly attenuated by overlying near-IR H2O absorption above ~3 bar steam so no albedo cliff occurs near T_c.
    const double waterCloudShortwaveTransmission =
        1.0 / (1.0 + std::pow(columnState.waterVaporPartialPressurePascals / (3.0 * standardAtmospherePascals), 1.2));
    const double waterCloudAlbedo =
        0.21 * math::evaluateSmoothStep(0.0, 250.0, columnState.waterVaporPartialPressurePascals) *
        math::evaluateSmoothStep(0.0, 0.70, steamSaturation) *
        math::evaluateSmoothStep(0.0, 0.25 * standardAtmospherePascals, columnState.effectiveTotalPressurePascals) *
        waterCloudShortwaveTransmission;
    // 3. Silicate rock-condensate cloud albedo strictly when real silicate vapor mass is present (> 2000 K).
    const double silicateCloudAlbedo = 0.12 * silicateCondensate;
    const double atmosphericShortwaveAlbedo =
        std::clamp(rayleighAlbedo + waterCloudAlbedo + silicateCloudAlbedo, 0.0, 0.68);
    const double effectiveBondAlbedo = std::clamp(1.0 - (1.0 - clampedBareAlbedo) * (1.0 - atmosphericShortwaveAlbedo),
                                                  clampedBareAlbedo, std::max(clampedBareAlbedo, 0.72));

    // North (1975) meridional atmospheric heat-transport damping parameter: 0 in vacuum, ~0.43 at 1 bar Earth,
    // approaching ~0.97 on 90-bar super-rotating Venus while remaining strictly in [0, 1].
    const double totalPressureBars = columnState.effectiveTotalPressurePascals / standardAtmospherePascals;
    const double meridionalHeatTransport = 0.98 * (totalPressureBars / (totalPressureBars + 1.30));

    propertiesInOut.atmosphericShortwaveAlbedo = atmosphericShortwaveAlbedo;
    propertiesInOut.effectiveBondAlbedo = effectiveBondAlbedo;
    propertiesInOut.meridionalHeatTransportFactor = meridionalHeatTransport;
    propertiesInOut.steamSaturationFraction = steamSaturation;
    propertiesInOut.hazeOpticalFraction = hazeFraction;
    propertiesInOut.silicateCondensateFraction = silicateCondensate;
}

} // namespace

AtmosphericRadiativeProperties evaluateAtmosphericRadiativeProperties(const PlanetAtmosphereState& state,
                                                                      double surfaceGravityMetersPerSecondSquared,
                                                                      double meanSurfaceTemperatureKelvin,
                                                                      double bareSurfaceBondAlbedo) noexcept {
    AtmosphericRadiativeProperties properties{};
    const double clampedBareAlbedo = std::clamp(bareSurfaceBondAlbedo, 0.0, 0.95);
    properties.effectiveBondAlbedo = clampedBareAlbedo;

    const double totalMassBeforeSaturation = state.totalAtmosphericGasMassKilograms();
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double temperature = std::max(meanSurfaceTemperatureKelvin, 10.0);
    if (!(state.surfacePressurePascals > 0.0) || !(totalMassBeforeSaturation > 0.0)) {
        return properties;
    }

    // Reconstruct exact effective planetary area A = M_total * g / P_total from committed hydrostatic state so mass
    // column densities (M_i / A) and Dalton partial pressures (x_i * P_total) remain mutually consistent.
    const double effectiveSurfaceAreaSquareMeters =
        std::max((totalMassBeforeSaturation * gravity) / state.surfacePressurePascals, 1.0);
    const double pressurePerKilogram = gravity / effectiveSurfaceAreaSquareMeters;

    const double carbonDioxideMass = std::max(0.0, state.atmosphericCarbonDioxideMassKilograms);
    const double nitrogenMass = std::max(0.0, state.atmosphericNitrogenMassKilograms);
    const double waterSaturationPressure = computeWaterSaturationVaporPressurePascals(temperature);
    const double silicateSaturationPressure = computeSilicateSaturationVaporPressurePascals(temperature);

    // Coupled instantaneous Clausius-Clapeyron ceilings for both silicate rock vapor and H2O vapor using exact Dalton
    // mole-fraction closure (preventing coarse thermal-substep ghost rock-vapor or ghost steam blanketing even before
    // the first condensed ocean reserve forms).
    const CoupledRadiativeVaporCeilingResult vaporCeilings =
        equilibrateRadiativeAtmosphericVaporPhases(state, temperature, effectiveSurfaceAreaSquareMeters, gravity);
    const double effectiveWaterVaporMass = vaporCeilings.effectiveWaterVaporMassKilograms;
    const double silicateVaporMass = vaporCeilings.effectiveSilicateVaporMassKilograms;
    const GasColumnInventory dryGasInventory =
        computeDryGasColumnInventory(carbonDioxideMass, nitrogenMass, silicateVaporMass);
    const double dryMass = dryGasInventory.massKilograms;
    const double dryMoles = dryGasInventory.moles;
    const double dryHydrostaticPressure = dryMass * pressurePerKilogram;

    const double effectiveTotalMass = dryMass + effectiveWaterVaporMass;
    if (!(effectiveTotalMass > 0.0)) {
        return properties;
    }
    const double effectiveTotalPressure = effectiveTotalMass * pressurePerKilogram;
    const double totalMoles = dryMoles + (effectiveWaterVaporMass / waterMolarMassKilogramsPerMole);
    const double meanMolarMass = totalMoles > 0.0 ? std::clamp(effectiveTotalMass / totalMoles, 0.002, 0.10)
                                                  : earthReferenceAirMolarMassKilogramsPerMole;

    // Exact Dalton mole fractions x_i = n_i / n_total and partial pressures p_i = x_i * P_total.
    const double carbonDioxideMoleFraction =
        totalMoles > 0.0 ? ((carbonDioxideMass / carbonDioxideMolarMassKilogramsPerMole) / totalMoles) : 0.0;
    const double nitrogenMoleFraction =
        totalMoles > 0.0 ? ((nitrogenMass / nitrogenMolarMassKilogramsPerMole) / totalMoles) : 0.0;
    const double waterVaporMoleFraction =
        totalMoles > 0.0 ? ((effectiveWaterVaporMass / waterMolarMassKilogramsPerMole) / totalMoles) : 0.0;
    const double silicateVaporMoleFraction =
        totalMoles > 0.0 ? ((silicateVaporMass / silicateVaporMolarMassKilogramsPerMole) / totalMoles) : 0.0;

    const detail::AtmosphericRadiativeColumnState columnState{
        .effectiveSurfaceAreaSquareMeters = effectiveSurfaceAreaSquareMeters,
        .pressurePerKilogram = pressurePerKilogram,
        .carbonDioxideMassKilograms = carbonDioxideMass,
        .nitrogenMassKilograms = nitrogenMass,
        .effectiveWaterVaporMassKilograms = effectiveWaterVaporMass,
        .silicateVaporMassKilograms = silicateVaporMass,
        .dryHydrostaticPressurePascals = dryHydrostaticPressure,
        .effectiveTotalMassKilograms = effectiveTotalMass,
        .effectiveTotalPressurePascals = effectiveTotalPressure,
        .meanMolarMassKilogramsPerMole = meanMolarMass,
        .carbonDioxideMoleFraction = carbonDioxideMoleFraction,
        .nitrogenMoleFraction = nitrogenMoleFraction,
        .waterVaporMoleFraction = waterVaporMoleFraction,
        .silicateVaporMoleFraction = silicateVaporMoleFraction,
        .waterVaporPartialPressurePascals = waterVaporMoleFraction * effectiveTotalPressure,
        .silicateVaporPartialPressurePascals = silicateVaporMoleFraction * effectiveTotalPressure,
        .waterSaturationPressurePascals = waterSaturationPressure,
        .silicateSaturationPressurePascals = silicateSaturationPressure,
    };

    const detail::InfraredGreenhouseEvaluation infrared =
        detail::evaluateInfraredGreenhouseBlanketing(columnState, gravity, temperature);
    properties.infraredOpticalDepth = infrared.totalOpticalDepth;
    properties.greenhouseBlanketingFactor = infrared.greenhouseBlanketingFactor;
    populateShortwaveAlbedoAndCondensates(columnState, gravity, temperature, clampedBareAlbedo, properties);
    return properties;
}

} // namespace derivean::simulation::columnAtmosphere
