#include "column-atmosphere/fn/AtmosphericRadiativeTransferInternal.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere::detail {

InfraredGreenhouseEvaluation evaluateInfraredGreenhouseBlanketing(const AtmosphericRadiativeColumnState& columnState,
                                                                  double surfaceGravityMetersPerSecondSquared,
                                                                  double temperatureKelvin) noexcept {
    // Near-IR spectral windows open at magma-ocean temperatures > 1800 K (Goldblatt et al. 2013; Hamano et al. 2013).
    const double windowRatio = temperatureKelvin / nearInfraredWindowTransitionTemperatureKelvin;
    const double windowRatioCubed = windowRatio * windowRatio * windowRatio;
    const double nearInfraredWindowFactor = 1.0 / (1.0 + windowRatioCubed);
    const double totalPressureBars = columnState.effectiveTotalPressurePascals / standardAtmospherePascals;
    const double pressureBroadening = std::sqrt(std::max(totalPressureBars, 1.0e-6));

    // Hydrostatic species column pressures M_i * g / A ensure strictly nonnegative derivatives d(tau)/d(M_j) >= 0 for
    // every gas species (zero Dalton mole-fraction dilution reversal when adding light H2O to dense CO2), while exact
    // hydrostatic column-integrated binary CIA scales linearly with species pressure (Wordsworth et al. 2010) plus
    // CO2 vibrational hot-band thermal activation (Halevy et al. 2009).
    const double carbonDioxideColumnPressurePascals =
        columnState.carbonDioxideMassKilograms * columnState.pressurePerKilogram;
    const double carbonDioxideColumnPressureBars = carbonDioxideColumnPressurePascals / standardAtmospherePascals;
    const double nitrogenColumnPressureBars =
        (columnState.nitrogenMassKilograms * columnState.pressurePerKilogram) / standardAtmospherePascals;
    const double waterColumnPressurePascals =
        columnState.effectiveWaterVaporMassKilograms * columnState.pressurePerKilogram;
    const double waterColumnPressureBars = waterColumnPressurePascals / standardAtmospherePascals;
    const double carbonDioxideThermalFactor =
        std::clamp(std::pow(temperatureKelvin / 300.0, carbonDioxideHotBandThermalExponent), 0.25, 4.0);

    const double carbonDioxideLogarithmicOpticalDepth =
        carbonDioxideLogarithmicBandStrength *
        std::log1p(carbonDioxideColumnPressurePascals / carbonDioxideLogarithmicReferencePressurePascals);
    const double carbonDioxideCollisionPressureBars =
        carbonDioxideColumnPressureBars + 0.25 * std::max(0.0, totalPressureBars - carbonDioxideColumnPressureBars);
    const double carbonDioxideContinuumOpticalDepth =
        1.5 * carbonDioxideContinuumOpacitySquareMetersPerKilogram *
        (columnState.carbonDioxideMassKilograms / columnState.effectiveSurfaceAreaSquareMeters) *
        carbonDioxideCollisionPressureBars * carbonDioxideThermalFactor * nearInfraredWindowFactor;
    const double nitrogenCollisionPressureBars =
        nitrogenColumnPressureBars + 0.35 * std::max(0.0, totalPressureBars - nitrogenColumnPressureBars);
    const double nitrogenCollisionInducedOpticalDepth =
        1.5 * nitrogenCollisionInducedOpacitySquareMetersPerKilogram *
        (columnState.nitrogenMassKilograms / columnState.effectiveSurfaceAreaSquareMeters) *
        nitrogenCollisionPressureBars;
    const double silicateVaporOpticalDepth =
        1.5 * silicateVaporGrayInfraredOpacitySquareMetersPerKilogram *
        (columnState.silicateVaporMassKilograms / columnState.effectiveSurfaceAreaSquareMeters) * pressureBroadening;
    const double dryOpticalDepth = carbonDioxideLogarithmicOpticalDepth + carbonDioxideContinuumOpticalDepth +
                                   nitrogenCollisionInducedOpticalDepth + silicateVaporOpticalDepth;

    // Water vapor IR optical depth (Pierrehumbert 2010 Ch. 4; Shine, Ptashnik & Radel 2012; Goldblatt et al. 2013):
    // 1. Saturated rotational/vibrational band core grows logarithmically in hydrostatic H2O column pressure, giving
    //    positive Planck + water-vapor feedback across habitable 250..320 K climates with unique stable equilibrium.
    // 2. Self-broadened 8-12 um continuum includes smooth dimer-dissociation thermal roll-off above 600 K so moderate
    //    trace H2O never falsely clamps a 2400-4000 K magma ocean while thick steam closes the window cleanly.
    const double waterVaporBandOpticalDepth =
        waterVaporLogarithmicBandStrength *
        std::log1p(waterColumnPressurePascals / waterVaporLogarithmicReferencePressurePascals) *
        nearInfraredWindowFactor;
    const double dimerTemperatureRatio = temperatureKelvin / waterVaporDimerContinuumRollOffTemperatureKelvin;
    const double waterDimerThermalFactor = 1.0 / (1.0 + dimerTemperatureRatio * dimerTemperatureRatio);
    const double waterVaporContinuumOpticalDepth =
        1.5 * waterVaporSelfContinuumOpacitySquareMetersPerKilogram *
        (columnState.effectiveWaterVaporMassKilograms / columnState.effectiveSurfaceAreaSquareMeters) *
        (waterColumnPressureBars + 0.02 * pressureBroadening) * waterDimerThermalFactor * nearInfraredWindowFactor;
    const double waterOpticalDepth = waterVaporBandOpticalDepth + waterVaporContinuumOpticalDepth;
    const double totalOpticalDepth = dryOpticalDepth + waterOpticalDepth;

    // Composition-weighted convective adiabatic exponent eta = 2 * R / (mu * c_p) (Robinson & Catling 2012 Eq. 27).
    const double specificHeatMixture =
        (columnState.effectiveWaterVaporMassKilograms * waterVaporSpecificHeatJoulesPerKilogramKelvin +
         columnState.carbonDioxideMassKilograms * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin +
         columnState.nitrogenMassKilograms * nitrogenGasSpecificHeatJoulesPerKilogramKelvin +
         columnState.oxygenMassKilograms * oxygenGasSpecificHeatJoulesPerKilogramKelvin +
         columnState.silicateVaporMassKilograms * silicateVaporSpecificHeatJoulesPerKilogramKelvin) /
        columnState.effectiveTotalMassKilograms;
    const double adiabaticExponent =
        std::clamp((2.0 * material::universalGasConstantJoulesPerMoleKelvin) /
                       std::max(columnState.meanMolarMassKilogramsPerMole * specificHeatMixture, 1.0),
                   0.38, 0.58);

    // C-infinity Simpson-Nakajima steam photosphere composition (Nakajima, Hayashi & Abe 1992; Goldblatt et al. 2013):
    // hydrostatic column optical depth tau is strictly non-decreasing in every species mass (d(tau)/d(M_i) >= 0) and
    // power-mean attenuation OLR = (F_band^-p + w_c(tau_wc) * F_floor^-p)^(-1/p) eliminates inverse H2O greenhouse and
    // H2O erasure on dense CO2; note that adding a triatomic species on dense (>= 10 bar) diatomic N2 super-Earths
    // introduces a small physically real lapse-rate shift through composition-dependent adiabaticExponent =
    // 2 * R / (mu * c_p) (Robinson & Catling 2012 Eq. 27). Hits ~282 W/m^2 on thick steam, preserves exact dry
    // radiative transfer when tau_wc == 0, and opens near-IR windows smoothly at magma-ocean temperatures > 1800 K.
    const double surfaceBlackbodyFlux = atmosphericPhotosphereReferenceEmissivity *
                                        material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                        temperatureKelvin * temperatureKelvin * temperatureKelvin * temperatureKelvin;
    const double bandBlanketing =
        std::pow(1.0 + (0.75 / adiabaticExponent) * (dryOpticalDepth + waterVaporBandOpticalDepth), adiabaticExponent);
    const double bandOutgoingFlux = surfaceBlackbodyFlux / bandBlanketing;
    const double simpsonNakajimaLimitFlux =
        simpsonNakajimaReferenceOutgoingLongwaveRadiationWattsPerSquareMeter *
        std::pow(surfaceGravityMetersPerSecondSquared / earthReferenceSurfaceGravityMetersPerSecondSquared, 0.06);
    const double windowedSimpsonNakajimaFlux = simpsonNakajimaLimitFlux * (1.0 + windowRatioCubed * windowRatioCubed);
    const double stratosphericCarbonDioxideOpticalDepth =
        stratosphericCarbonDioxideBandStrength *
        std::log1p((carbonDioxideStratosphericColumnFraction * carbonDioxideColumnPressurePascals) /
                   carbonDioxideLogarithmicReferencePressurePascals);
    const double stratosphericDryBlanketing =
        std::pow(1.0 + (0.75 / stratosphericTriatomicAdiabaticExponent) * stratosphericCarbonDioxideOpticalDepth,
                 stratosphericTriatomicAdiabaticExponent);
    const double steamPhotosphereFloorFlux = windowedSimpsonNakajimaFlux / stratosphericDryBlanketing;

    const double highTemperatureFluxArgument = (surfaceBlackbodyFlux / (10.0 * simpsonNakajimaLimitFlux)) - 1.0;
    const double smoothHighTemperatureExcess =
        0.5 *
        (highTemperatureFluxArgument + std::sqrt(highTemperatureFluxArgument * highTemperatureFluxArgument + 0.04));
    const double continuumReferenceOpticalDepth =
        simpsonNakajimaContinuumReferenceOpticalDepth *
        (1.0 + 30.0 * smoothHighTemperatureExcess * std::sqrt(smoothHighTemperatureExcess));
    const double continuumWeight =
        waterVaporContinuumOpticalDepth > 0.0
            ? (waterVaporContinuumOpticalDepth / (waterVaporContinuumOpticalDepth + continuumReferenceOpticalDepth))
            : 0.0;

    double effectiveOutgoingFlux = bandOutgoingFlux;
    if (continuumWeight > 0.0) {
        const double fluxRatio = bandOutgoingFlux / std::max(steamPhotosphereFloorFlux, 1.0e-12);
        if (fluxRatio > 1.0) {
            const double inverseRatioPower = std::pow(1.0 / fluxRatio, simpsonNakajimaPowerMeanExponent);
            effectiveOutgoingFlux = steamPhotosphereFloorFlux / std::pow(continuumWeight + inverseRatioPower,
                                                                         1.0 / simpsonNakajimaPowerMeanExponent);
        } else {
            const double ratioPower = std::pow(fluxRatio, simpsonNakajimaPowerMeanExponent);
            effectiveOutgoingFlux =
                bandOutgoingFlux / std::pow(1.0 + continuumWeight * ratioPower, 1.0 / simpsonNakajimaPowerMeanExponent);
        }
    }
    const double greenhouseBlanketing = std::max(1.0, surfaceBlackbodyFlux / std::max(effectiveOutgoingFlux, 1.0e-6));

    return InfraredGreenhouseEvaluation{
        .totalOpticalDepth = totalOpticalDepth,
        .greenhouseBlanketingFactor = greenhouseBlanketing,
    };
}

} // namespace derivean::simulation::columnAtmosphere::detail
