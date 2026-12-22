#pragma once
// Cohesive composition-driven atmospheric optical-uniform builder (269 lines): maps PlanetAtmosphereState and
// mean surface temperature into partitioned Rayleigh/Mie/fog/absorption optical depths, magma underglow, and
// smooth-onset volumetric cumulus and cirrus parameters.

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

namespace detail {

[[nodiscard]] inline double smoothOpticalStep(double edgeZero, double edgeOne, double value) noexcept {
    if (edgeOne <= edgeZero) {
        return value >= edgeOne ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeZero) / (edgeOne - edgeZero), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

} // namespace detail

// Computes composition-driven atmospheric scattering, real condensate Mie optical depth, multiple-scattering tint,
// lower-boundary Planck magma-ocean underglow, height-stratified volumetric ground fog, and authoritative H2O /
// silicate volumetric cloud deck parameters strictly from PlanetAtmosphereState and mean surface temperature
// (strictly 0.0 in vacuum or particle-free dry air).
// References: Sneep & Ubachs (2005) Table 2; Harvey, Gallagher & Levelt Sengers (1998); Bruneton & Neyret (2008);
// Hillaire (2020); Chandrasekhar (1960); Eddington (1916); Schneider & Vos (2015) (docs/credits.md).
[[nodiscard]] inline AtmosphericOpticalUniforms computeAtmosphericOpticalUniformsFromPlanet(
    const simulation::columnAtmosphere::PlanetAtmosphereState& atmosphere, double surfaceGravityMetersPerSecondSquared,
    double meanSurfaceTemperatureKelvin = 0.0) noexcept {
    using namespace simulation::columnAtmosphere;
    AtmosphericOpticalUniforms uniforms{};
    const double totalPressure = atmosphere.surfacePressurePascals;
    if (!(totalPressure > 0.0)) {
        return uniforms;
    }

    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double pressureScale = totalPressure / standardAtmospherePascals;
    const double waterFraction = std::clamp(atmosphere.waterVaporPartialPressurePascals / totalPressure, 0.0, 1.0);
    const double carbonDioxideFraction =
        std::clamp(atmosphere.carbonDioxidePartialPressurePascals / totalPressure, 0.0, 1.0);
    const double nitrogenFraction = std::clamp(atmosphere.nitrogenPartialPressurePascals / totalPressure, 0.0, 1.0);
    const double silicateFraction =
        std::clamp(atmosphere.silicateVaporPartialPressurePascals / totalPressure, 0.0, 1.0);

    // Composition-weighted molecular Rayleigh scattering cross-section relative to N2 scaled by P / (mu * g).
    const double relativeCrossSection = nitrogenFraction * nitrogenRelativeRayleighCrossSection +
                                        carbonDioxideFraction * carbonDioxideRelativeRayleighCrossSection +
                                        waterFraction * waterVaporRelativeRayleighCrossSection +
                                        silicateFraction * silicateVaporRelativeRayleighCrossSection;
    const double columnNumberRatio =
        pressureScale * (earthReferenceSurfaceGravityMetersPerSecondSquared / gravity) *
        (earthReferenceAirMolarMassKilogramsPerMole / std::max(atmosphere.meanMolarMassKilogramsPerMole, 0.002));
    const double rayleighMultiplier = std::max(0.0, columnNumberRatio * relativeCrossSection);

    const glm::vec3 baseEarthRayleigh{0.04872f, 0.11340f, 0.27804f};
    const glm::vec3 rayleighOpticalDepth = baseEarthRayleigh * static_cast<float>(rayleighMultiplier);

    // Authoritative condensate Mie scattering ONLY when real condensable species are present (zero fabricated CO2/dry
    // particulate aerosols). Partition total condensate Mie optical depth cleanly between shallow boundary-layer
    // volumetric ground fog and the upper-atmosphere Mie column so lower-troposphere condensate is never
    // double-counted.
    const double scaleHeightMeters = std::clamp(atmosphere.scaleHeightMeters, 1000.0, 250'000.0);
    const double waterPartialPressure = std::max(0.0, atmosphere.waterVaporPartialPressurePascals);
    const double denseSteamBoost = std::clamp(std::log1p(waterPartialPressure / 2000.0) / 6.0, 0.0, 1.0);
    const double steamWeight = std::clamp(atmosphere.steamSaturationFraction, 0.0, 1.0);
    const double silicateCondensate = std::clamp(atmosphere.silicateCondensateFraction, 0.0, 1.0);
    const double totalWaterMieOpticalDepth =
        steamWeight * (0.045 + 0.50 * denseSteamBoost) * std::min(1.0, pressureScale * 0.65);
    const double totalSilicateMieOpticalDepth = 1.40 * silicateCondensate;

    const double groundFogScaleHeightDoubleMeters = std::clamp(0.14 * scaleHeightMeters, 350.0, 4500.0);
    const float groundFogScaleHeightMeters = static_cast<float>(groundFogScaleHeightDoubleMeters);
    const double waterVaporFogLoading = detail::smoothOpticalStep(0.0, 1500.0, waterPartialPressure);
    const double waterFogPartitionShare = waterVaporFogLoading * (0.28 + 0.14 * denseSteamBoost);
    const double silicateFogPartitionShare = 0.42;
    const double rawWaterFogOpticalDepth = totalWaterMieOpticalDepth * waterFogPartitionShare;
    const double rawSilicateFogOpticalDepth = totalSilicateMieOpticalDepth * silicateFogPartitionShare;
    const double rawTotalFogOpticalDepth = rawWaterFogOpticalDepth + rawSilicateFogOpticalDepth;
    const double maximumFogOpticalDepth = 4.0e-4 * groundFogScaleHeightDoubleMeters;
    const double fogClampScale = (rawTotalFogOpticalDepth > maximumFogOpticalDepth && rawTotalFogOpticalDepth > 0.0)
                                     ? (maximumFogOpticalDepth / rawTotalFogOpticalDepth)
                                     : 1.0;
    const double waterFogOpticalDepth = rawWaterFogOpticalDepth * fogClampScale;
    const double silicateFogOpticalDepth = rawSilicateFogOpticalDepth * fogClampScale;
    const double totalFogOpticalDepth = waterFogOpticalDepth + silicateFogOpticalDepth;
    const double groundFogExtinctionPerMeter =
        groundFogScaleHeightDoubleMeters > 0.0 ? (totalFogOpticalDepth / groundFogScaleHeightDoubleMeters) : 0.0;
    const float silicateFogShare =
        totalFogOpticalDepth > 0.0
            ? static_cast<float>(std::clamp(silicateFogOpticalDepth / totalFogOpticalDepth, 0.0, 1.0))
            : 0.0f;
    const glm::vec3 groundFogAlbedo =
        glm::mix(glm::vec3{0.97f, 0.98f, 0.99f}, glm::vec3{0.95f, 0.62f, 0.36f}, silicateFogShare);

    // Upper-atmosphere Mie column carries strictly the non-fog remainder (exact vertical optical-depth conservation).
    const double upperWaterMieOpticalDepth = std::max(0.0, totalWaterMieOpticalDepth - waterFogOpticalDepth);
    const double upperSilicateMieOpticalDepth = std::max(0.0, totalSilicateMieOpticalDepth - silicateFogOpticalDepth);
    const double totalUpperMieScalar = upperWaterMieOpticalDepth + upperSilicateMieOpticalDepth;

    const glm::vec3 neutralCloudSpectrum{0.96f, 1.00f, 1.04f};
    const glm::vec3 silicateCondensateSpectrum{0.78f, 1.00f, 1.55f};
    const float silicateSpectrumBlend =
        totalUpperMieScalar > 0.0
            ? static_cast<float>(std::clamp(upperSilicateMieOpticalDepth / totalUpperMieScalar, 0.0, 1.0))
            : 0.0f;
    const glm::vec3 mieOpticalDepth =
        glm::mix(neutralCloudSpectrum, silicateCondensateSpectrum, silicateSpectrumBlend) *
        static_cast<float>(totalUpperMieScalar);

    const float mieAsymmetry = static_cast<float>(std::clamp(0.78 - 0.14 * silicateSpectrumBlend, 0.60, 0.80));
    const glm::vec3 condensateAbsorption =
        glm::vec3{0.015f, 0.055f, 0.19f} * static_cast<float>(0.85 * silicateCondensate);

    const glm::vec3 fogVerticalOpticalDepth{static_cast<float>(totalFogOpticalDepth)};
    const glm::vec3 totalVerticalExtinction =
        rayleighOpticalDepth + mieOpticalDepth + fogVerticalOpticalDepth + condensateAbsorption;
    const double meanVerticalOpticalDepth =
        (static_cast<double>(totalVerticalExtinction.x) + static_cast<double>(totalVerticalExtinction.y) +
         static_cast<double>(totalVerticalExtinction.z)) /
        3.0;
    const double multiScatterWeight = std::clamp(1.0 - std::exp(-meanVerticalOpticalDepth / 1.6), 0.0, 1.0);

    const glm::vec3 thinRayleighBlueTint{0.46f, 0.68f, 1.00f};
    const glm::vec3 opticallyThickWhiteTint{0.96f, 0.96f, 0.95f};
    const glm::vec3 silicateCondensateTint{1.00f, 0.56f, 0.30f};
    const float conservativeWhitening =
        static_cast<float>(std::clamp(1.0 - std::exp(-static_cast<double>(rayleighOpticalDepth.x) / 1.2), 0.0, 1.0));
    const float whiteCloudBlend = static_cast<float>(
        std::clamp(std::max(static_cast<double>(conservativeWhitening), 0.70 * steamWeight), 0.0, 1.0));
    glm::vec3 multiScatterTint = glm::mix(thinRayleighBlueTint, opticallyThickWhiteTint, whiteCloudBlend);
    multiScatterTint = glm::mix(multiScatterTint, silicateCondensateTint,
                                static_cast<float>(std::clamp(0.90 * silicateCondensate, 0.0, 0.92)));

    const double skyIrradianceBoost =
        std::clamp(0.08 * std::min(pressureScale, 1.0) + 0.78 * multiScatterWeight, 0.0, 0.86);
    const double surfaceDirectSunTransmittance = std::clamp(std::exp(-meanVerticalOpticalDepth), 0.0, 1.0);

    // Lower-boundary Planck blackbody thermal emission matching terrain emission units (strictly 0 when T <= 550 K).
    // Modulates by the effective open-radiator fraction of a partially crusted magma ocean (Hon et al. 1994; Davies
    // 1996), rising smoothly to 1.0 above 3200 K where stable solid crust plates cannot persist.
    const float effectiveThermalRadiatorFraction =
        static_cast<float>(0.25 + 0.75 * detail::smoothOpticalStep(1800.0, 3200.0, meanSurfaceTemperatureKelvin));
    const glm::vec3 lowerBoundaryThermalRadiance =
        meanSurfaceTemperatureKelvin > 550.0 ? (computePhysicalBlackbodyLinearColor(meanSurfaceTemperatureKelvin) *
                                                (referenceSilicateThermalEmissivity * effectiveThermalRadiatorFraction))
                                             : glm::vec3{0.0f, 0.0f, 0.0f};

    // Authoritative 3D volumetric cloud deck (H2O clouds below T_c = 647 K; silicate mineral clouds > 2200 K).
    // Strictly 0.0 in vacuum or dry particle-free atmospheres (e.g., 55 bar dry CO2).
    const double waterCloudCoverage =
        steamWeight * detail::smoothOpticalStep(0.0, 0.25 * standardAtmospherePascals, totalPressure) *
        detail::smoothOpticalStep(0.0, 250.0, waterPartialPressure) * (0.38 + 0.54 * denseSteamBoost);
    const double silicateCloudCoverage = 0.82 * silicateCondensate;
    const double totalCloudCoverage = std::clamp(std::max(waterCloudCoverage, silicateCloudCoverage), 0.0, 0.96);

    float cloudBaseAltitudeMeters = 0.0f;
    float cloudThicknessMeters = 0.0f;
    float cloudPeakExtinctionPerMeter = 0.0f;
    glm::vec3 cloudAlbedo{0.96f, 0.98f, 1.00f};
    float cloudPhaseAsymmetry = 0.76f;
    if (totalCloudCoverage > 1.0e-4) {
        const double cloudSum = waterCloudCoverage + silicateCloudCoverage;
        const double silicateCloudShare = cloudSum > 0.0 ? std::clamp(silicateCloudCoverage / cloudSum, 0.0, 1.0) : 0.0;
        const double waterBaseAltitude = std::clamp(0.22 * scaleHeightMeters, 1500.0, 12'000.0);
        const double waterThickness = std::clamp((0.28 + 0.35 * denseSteamBoost) * scaleHeightMeters, 1600.0, 18'000.0);
        const double waterExtinction = (0.0042 + 0.0088 * denseSteamBoost) * (2500.0 / waterThickness);
        const double silicateBaseAltitude = std::clamp(0.65 * scaleHeightMeters, 8000.0, 60'000.0);
        const double silicateThickness = std::clamp(0.55 * scaleHeightMeters, 6000.0, 45'000.0);
        const double silicateExtinction = 0.0018 * (10'000.0 / silicateThickness);
        const double cloudCoverageFade = detail::smoothOpticalStep(0.0, 0.05, totalCloudCoverage);

        cloudBaseAltitudeMeters = static_cast<float>((1.0 - silicateCloudShare) * waterBaseAltitude +
                                                     silicateCloudShare * silicateBaseAltitude);
        cloudThicknessMeters =
            static_cast<float>((1.0 - silicateCloudShare) * waterThickness + silicateCloudShare * silicateThickness);
        cloudPeakExtinctionPerMeter = static_cast<float>(
            ((1.0 - silicateCloudShare) * waterExtinction + silicateCloudShare * silicateExtinction) *
            cloudCoverageFade);
        cloudAlbedo = glm::mix(glm::vec3{0.96f, 0.98f, 1.00f}, glm::vec3{1.00f, 0.62f, 0.34f},
                               static_cast<float>(silicateCloudShare));
        cloudPhaseAsymmetry = static_cast<float>(0.76 - 0.14 * silicateCloudShare);
    }

    // High-altitude freezing-tropopause ice-crystal cirrus sheets (~7-11 km on temperate humid planets): strictly
    // zero in vacuum, dry gas, hot Hadean steam (T > 345 K), silicate vapor, or optically thick overcast decks.
    const double coldTropopauseGate = detail::smoothOpticalStep(140.0, 170.0, meanSurfaceTemperatureKelvin) *
                                      (1.0 - detail::smoothOpticalStep(295.0, 345.0, meanSurfaceTemperatureKelvin));
    const double nonOvercastGate = 1.0 - detail::smoothOpticalStep(0.65, 0.92, multiScatterWeight);
    const double cirrusCoverage =
        std::clamp(0.62 * steamWeight * detail::smoothOpticalStep(0.0, 200.0, waterPartialPressure) *
                       detail::smoothOpticalStep(0.08 * standardAtmospherePascals, 0.45 * standardAtmospherePascals,
                                                 totalPressure) *
                       coldTropopauseGate * nonOvercastGate,
                   0.0, 0.68);
    const double lowCloudTopMeters =
        totalCloudCoverage > 1.0e-4 ? static_cast<double>(cloudBaseAltitudeMeters + cloudThicknessMeters) : 0.0;
    const double minimumCirrusAltitudeMeters = std::max(7000.0, lowCloudTopMeters + 1500.0);
    const double maximumCirrusAltitudeMeters = std::max(minimumCirrusAltitudeMeters, 0.85 * 12.0 * scaleHeightMeters);
    const float cirrusAltitudeMeters =
        cirrusCoverage > 1.0e-4
            ? static_cast<float>(std::clamp(std::max(0.95 * scaleHeightMeters, minimumCirrusAltitudeMeters),
                                            minimumCirrusAltitudeMeters, maximumCirrusAltitudeMeters))
            : 0.0f;
    const float cirrusOpticalDepthPeak =
        cirrusCoverage > 1.0e-4
            ? static_cast<float>((0.24 + 0.28 * steamWeight) * detail::smoothOpticalStep(0.0, 0.05, cirrusCoverage))
            : 0.0f;

    uniforms.rayleighOpticalDepthAndMieAsymmetry = glm::vec4{rayleighOpticalDepth, mieAsymmetry};
    uniforms.mieOpticalDepthAndMultiScatterWeight = glm::vec4{mieOpticalDepth, static_cast<float>(multiScatterWeight)};
    uniforms.absorptionOpticalDepthAndSkyIrradianceBoost =
        glm::vec4{condensateAbsorption, static_cast<float>(skyIrradianceBoost)};
    uniforms.multiScatterTintAndSurfaceSunTransmittance =
        glm::vec4{multiScatterTint, static_cast<float>(surfaceDirectSunTransmittance)};
    uniforms.lowerBoundaryThermalRadianceAndFogExtinction =
        glm::vec4{lowerBoundaryThermalRadiance, static_cast<float>(groundFogExtinctionPerMeter)};
    uniforms.groundFogAlbedoAndScaleHeightMeters = glm::vec4{groundFogAlbedo, groundFogScaleHeightMeters};
    uniforms.cloudDeckAltitudeCoverageAndExtinction =
        glm::vec4{cloudBaseAltitudeMeters, cloudThicknessMeters, static_cast<float>(totalCloudCoverage),
                  cloudPeakExtinctionPerMeter};
    uniforms.cloudAlbedoAndPhaseAsymmetry = glm::vec4{cloudAlbedo, cloudPhaseAsymmetry};
    uniforms.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry =
        glm::vec4{cirrusAltitudeMeters, cirrusOpticalDepthPeak, static_cast<float>(cirrusCoverage), 0.78f};
    return uniforms;
}

// Ensures any caller specifying surfaceAtmosphericPressureScale > 0 without explicit composition optics gets clean
// Earth-reference Rayleigh optical depths, while airless pressureScale <= 0 always resolves strictly to zero.
[[nodiscard]] inline AtmosphericOpticalUniforms resolveAtmosphericOpticalUniforms(
    float surfaceAtmosphericPressureScale, const AtmosphericOpticalUniforms& supplied) noexcept {
    if (!(surfaceAtmosphericPressureScale > 0.0f)) {
        return AtmosphericOpticalUniforms{};
    }
    const bool hasExplicitOptics =
        (supplied.rayleighOpticalDepthAndMieAsymmetry.x + supplied.rayleighOpticalDepthAndMieAsymmetry.y +
         supplied.rayleighOpticalDepthAndMieAsymmetry.z + supplied.mieOpticalDepthAndMultiScatterWeight.x +
         supplied.mieOpticalDepthAndMultiScatterWeight.y + supplied.mieOpticalDepthAndMultiScatterWeight.z) > 1.0e-7f;
    if (hasExplicitOptics) {
        return supplied;
    }
    const float pressure = surfaceAtmosphericPressureScale;
    const glm::vec3 rayleigh = glm::vec3{0.04872f, 0.11340f, 0.27804f} * pressure;
    const float meanOpticalDepth = (rayleigh.x + rayleigh.y + rayleigh.z) / 3.0f;
    const float multiScatter = std::clamp(1.0f - std::exp(-meanOpticalDepth / 1.6f), 0.0f, 1.0f);
    const float conservativeWhitening = std::clamp(1.0f - std::exp(-rayleigh.x / 1.2f), 0.0f, 1.0f);
    const glm::vec3 multiScatterTint =
        glm::mix(glm::vec3{0.46f, 0.68f, 1.00f}, glm::vec3{0.96f, 0.96f, 0.95f}, conservativeWhitening);
    return AtmosphericOpticalUniforms{
        .rayleighOpticalDepthAndMieAsymmetry = {rayleigh, 0.78f},
        .mieOpticalDepthAndMultiScatterWeight = {0.0f, 0.0f, 0.0f, multiScatter},
        .absorptionOpticalDepthAndSkyIrradianceBoost =
            {0.0f, 0.0f, 0.0f, std::clamp(0.08f * std::min(pressure, 1.0f) + 0.78f * multiScatter, 0.0f, 0.86f)},
        .multiScatterTintAndSurfaceSunTransmittance = {multiScatterTint,
                                                       std::clamp(std::exp(-meanOpticalDepth), 0.0f, 1.0f)},
    };
}

} // namespace derivean::render::world
