#pragma once

#include "eclipse-light/schema/PlanetaryUmbralRefraction.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"
#include "world/fn/SpectralRayleighOptics.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::render::world {

// Evaluates physical double-limb grazing Chapman airmass, double-limb horizontal refraction bending angle in SI
// radians, and 8-band [380, 740] nm CIE 1931 Beer-Lambert spectral transmission (Rayleigh + condensate Mie + stratospheric Chappuis
// ozone) for sunlight refracted through a planet's terminator atmosphere into its geometric umbra
// (Danjon 1921; Garcia Munoz & Palle 2011; docs/credits.md). Returns identically zero on airless worlds.
[[nodiscard]] inline PlanetaryUmbralRefraction computePlanetaryUmbralRefraction(
    double surfaceAtmosphericPressureScale, double atmosphericScaleHeightMeters, double planetRadiusMeters,
    const AtmosphericOpticalUniforms& suppliedOptics) noexcept {
    if (!std::isfinite(surfaceAtmosphericPressureScale) || !(surfaceAtmosphericPressureScale > 0.0) ||
        !std::isfinite(atmosphericScaleHeightMeters) || !(atmosphericScaleHeightMeters > 100.0) ||
        !std::isfinite(planetRadiusMeters) || !(planetRadiusMeters > 1000.0)) {
        return {};
    }

    const AtmosphericOpticalUniforms resolvedOptics =
        resolveAtmosphericOpticalUniforms(static_cast<float>(surfaceAtmosphericPressureScale), suppliedOptics);
    const double rayleighOpticalDepth550 =
        std::max(0.0, static_cast<double>(resolvedOptics.rayleighOpticalDepthAndMieAsymmetry.y));
    const glm::dvec3 physicalMie =
        glm::max(glm::dvec3(resolvedOptics.mieOpticalDepthAndMultiScatterWeight), glm::dvec3{0.0});
    const glm::dvec3 physicalAbsorption =
        glm::max(glm::dvec3(resolvedOptics.absorptionOpticalDepthAndSkyIrradianceBoost), glm::dvec3{0.0});
    const double multiScatterWeight =
        std::clamp(static_cast<double>(resolvedOptics.mieOpticalDepthAndMultiScatterWeight.w), 0.0, 1.0);
    const double mieScaleHeightRatio = std::clamp(0.18 + (0.55 - 0.18) * multiScatterWeight, 0.05, 1.0);

    // Double-limb horizontal Chapman tangent factor sqrt(2 * pi * R / H) at lower-stratosphere outer umbra
    // (1.75 H ~ 15 km on Earth) and upper-troposphere umbral core (1.05 H ~ 9 km on Earth).
    const double safeScaleHeightMeters = std::clamp(atmosphericScaleHeightMeters, 1000.0, 250'000.0);
    const double horizonDoubleLimbFactor =
        std::sqrt((2.0 * std::numbers::pi * planetRadiusMeters) / safeScaleHeightMeters);
    const double mieHorizonDoubleLimbFactor = horizonDoubleLimbFactor / std::sqrt(mieScaleHeightRatio);

    constexpr double outerTangentScaleHeights = 1.75;
    constexpr double coreTangentScaleHeights = 1.05;
    const double outerRayleighColumn = horizonDoubleLimbFactor * std::exp(-outerTangentScaleHeights);
    const double coreRayleighColumn = horizonDoubleLimbFactor * std::exp(-coreTangentScaleHeights);
    const double outerMieColumn =
        mieHorizonDoubleLimbFactor * std::exp(-outerTangentScaleHeights / mieScaleHeightRatio);
    const double coreMieColumn = mieHorizonDoubleLimbFactor * std::exp(-coreTangentScaleHeights / mieScaleHeightRatio);

    // Stratospheric ozone peaks near 2.5..3.2 H, giving ~18-22x tangential double-limb airmass across the umbra.
    const double earthReferenceDoubleLimbFactor = std::sqrt((2.0 * std::numbers::pi * 6'371'000.0) / 8'400.0);
    const double geometryScaleRelativeToEarth = horizonDoubleLimbFactor / earthReferenceDoubleLimbFactor;
    const double stratosphericOzoneScaleFactor = std::min(geometryScaleRelativeToEarth, 2.0);
    const double ozoneColumnScale =
        std::max(0.0, static_cast<double>(resolvedOptics.stratosphericOzoneAndUpperAtmosphere.x));
    const glm::dvec3 troposphericAbsorption =
        glm::max(physicalAbsorption - glm::dvec3{0.024, 0.022, 0.0014} * ozoneColumnScale, glm::dvec3{0.0});
    const glm::dvec3 outerOpticalExtinction =
        physicalMie * outerMieColumn + troposphericAbsorption * (20.0 * stratosphericOzoneScaleFactor);
    const glm::dvec3 coreOpticalExtinction =
        physicalMie * coreMieColumn + troposphericAbsorption * (18.0 * stratosphericOzoneScaleFactor);

    const glm::dvec3 outerLinearTransmittance = evaluateSpectralDirectSolarTransmittanceRgb(
        outerRayleighColumn, 1.0, 0.0, rayleighOpticalDepth550, outerOpticalExtinction,
        20.0 * stratosphericOzoneScaleFactor * ozoneColumnScale);
    const glm::dvec3 coreLinearTransmittance = evaluateSpectralDirectSolarTransmittanceRgb(
        coreRayleighColumn, 1.0, 0.0, rayleighOpticalDepth550, coreOpticalExtinction,
        18.0 * stratosphericOzoneScaleFactor * ozoneColumnScale);

    // Exact double-limb horizontal atmospheric refraction angle in SI radians:
    // 2 * alpha_horizon = 2 * (n_0 - 1) * sqrt(pi * R / (2 * H)) ~ 68 arcmin (0.01978 rad) at 1 bar on modern Earth.
    // LunarEclipseUmbra.slang compares this physical bending angle directly against the required umbral deflection
    // angle (planetAngularRadius - solarAngularRadius - centerSeparation) at the Moon's actual orbital distance.
    constexpr double earthOneBarDoubleLimbRefractionRadians = (68.0 / 60.0) * (std::numbers::pi / 180.0);
    const double maximumHorizontalDeflectionRadians =
        std::min(0.5 * std::numbers::pi, earthOneBarDoubleLimbRefractionRadians * surfaceAtmosphericPressureScale *
                                             geometryScaleRelativeToEarth);
    // Smoothly attenuate refracted flux when total double-limb bending falls below ~7 arcmin (0.002 rad) on tenuous
    // atmospheres so thin exospheres cannot emit spurious full-strength limb glow before geometric cutoff.
    constexpr double tenuousRefractionScaleRadians = 0.0020;
    const double tenuousFluxAttenuation =
        std::clamp(maximumHorizontalDeflectionRadians / tenuousRefractionScaleRadians, 0.0, 1.0);

    // Display-referred dark-adapted umbral irradiance gain calibrated against AgX Punchy (where Full Moon = 1.1),
    // yielding luminous copper-orange outer umbra transitioning to deep dark crimson core on 1-bar Earth.
    constexpr double displayUmbralIrradianceGain = 1.45;
    const glm::dvec3 outerUmbralIrradiance =
        outerLinearTransmittance * (displayUmbralIrradianceGain * tenuousFluxAttenuation);
    const glm::dvec3 coreUmbralIrradiance =
        coreLinearTransmittance * (displayUmbralIrradianceGain * tenuousFluxAttenuation);

    // Stratospheric Chappuis ozone absorbs red/yellow (550-650 nm) far more strongly than blue (~450 nm),
    // creating the real turquoise umbral rim fringe exclusively on ozone-bearing clear-stratosphere worlds.
    const double chappuisOzoneExcess =
        std::max(0.0, 0.5 * (physicalAbsorption.x + physicalAbsorption.y) - physicalAbsorption.z);
    const double stratosphericRayleighClarity =
        std::exp(-0.55 * rayleighOpticalDepth550 * (horizonDoubleLimbFactor * std::exp(-3.1)));
    const double stratosphericAerosolClarity =
        std::exp(-0.80 * (physicalMie.x + physicalMie.y + physicalMie.z) * (1.0 / 3.0) *
                 (mieHorizonDoubleLimbFactor * std::exp(-3.1 / mieScaleHeightRatio)));
    const double ozoneFringeStrength = std::clamp((chappuisOzoneExcess / 0.022) * stratosphericRayleighClarity *
                                                      stratosphericAerosolClarity * tenuousFluxAttenuation,
                                                  0.0, 1.0);

    return PlanetaryUmbralRefraction{
        .outerIrradianceAndMaximumDeflectionRadians =
            {
                static_cast<float>(outerUmbralIrradiance.x),
                static_cast<float>(outerUmbralIrradiance.y),
                static_cast<float>(outerUmbralIrradiance.z),
                static_cast<float>(maximumHorizontalDeflectionRadians),
            },
        .coreIrradianceAndOzoneFringe =
            {
                static_cast<float>(coreUmbralIrradiance.x),
                static_cast<float>(coreUmbralIrradiance.y),
                static_cast<float>(coreUmbralIrradiance.z),
                static_cast<float>(ozoneFringeStrength),
            },
    };
}

} // namespace derivean::render::world
