#include "surface-bolides/fn/InternalBallisticEjectaSpawning.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>

namespace derivean::engine::surfaceBolides::detail {

StratigraphicEjectaMaterial resolveStratigraphicEjectaMaterial(
    double normalizedLaunchRadius, double safeAmbientKelvin, double peakShockKelvin,
    const glm::vec3& targetMatteAlbedoRgb, const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    const BolideMeteoriteProfile& meteoriteProfile, std::uint64_t& hashState) noexcept {
    using namespace simulation::crustalImpacts;
    hashState = advanceDeterministicImpactHash(hashState);
    const double temperatureRoll = hashToUnitOpenClosedDouble(hashState);
    hashState = advanceDeterministicImpactHash(hashState);
    const double originRoll = hashToUnitOpenClosedDouble(hashState);
    hashState = advanceDeterministicImpactHash(hashState);
    const float lithologicTintScale = static_cast<float>(0.93 + 0.14 * hashToUnitOpenClosedDouble(hashState));
    hashState = advanceDeterministicImpactHash(hashState);
    const double secondaryRoll = hashToUnitOpenClosedDouble(hashState);

    const glm::vec3 darkGlassMeltAlbedo =
        glm::clamp(targetMatteAlbedoRgb * (0.44f * lithologicTintScale), glm::vec3{0.036f, 0.034f, 0.033f},
                   glm::vec3{0.088f, 0.082f, 0.078f});
    glm::vec3 baseMeteoriteAlbedo = meteoriteProfile.matteAlbedoRgb;
    if (meteoriteProfile.meteoriteClass == BolideMeteoriteClass::StonyIronPallasite) {
        const float ironMatrixWeight = static_cast<float>(secondaryRoll) * 0.45f;
        baseMeteoriteAlbedo =
            glm::mix(meteoriteProfile.matteAlbedoRgb, glm::vec3{0.19f, 0.21f, 0.24f}, ironMatrixWeight);
    }
    const glm::vec3 tintedMeteoriteAlbedo =
        glm::clamp(baseMeteoriteAlbedo * lithologicTintScale, glm::vec3{0.028f}, glm::vec3{0.48f});

    double projectileOriginProbability = 0.14;
    double initialTemperatureKelvin = safeAmbientKelvin;
    glm::vec3 targetZoneAlbedo = targetMatteAlbedoRgb;
    glm::vec3 secondaryAlbedo = darkGlassMeltAlbedo;
    double secondaryTemperatureKelvin = safeAmbientKelvin;

    if (normalizedLaunchRadius < 0.40) {
        // Deep shocked core: dark glassy incandescent impact melt + meteorite projectile chunks.
        const double coreDepthProgress = std::clamp(1.0 - normalizedLaunchRadius / 0.40, 0.0, 1.0);
        const double coreFloorKelvin = std::max(1'500.0, safeAmbientKelvin);
        const double coreMinimumCeilingKelvin = coreFloorKelvin + 100.0;
        const double coreUpperBoundKelvin =
            std::max(coreMinimumCeilingKelvin, std::max(2'350.0, safeAmbientKelvin + 450.0));
        const double coreCeilingKelvin =
            std::clamp(std::max(peakShockKelvin, 1'850.0), coreMinimumCeilingKelvin, coreUpperBoundKelvin);
        const double rawCoreKelvin =
            (coreFloorKelvin + (coreCeilingKelvin - coreFloorKelvin) * std::pow(coreDepthProgress, 0.65)) *
            (0.94 + 0.12 * temperatureRoll);
        initialTemperatureKelvin = std::clamp(rawCoreKelvin, coreFloorKelvin, coreUpperBoundKelvin);
        projectileOriginProbability = 0.48;
        targetZoneAlbedo = darkGlassMeltAlbedo;
        secondaryAlbedo = tintedMeteoriteAlbedo;
        secondaryTemperatureKelvin =
            std::clamp(initialTemperatureKelvin * 0.88, safeAmbientKelvin, coreUpperBoundKelvin);
    } else if (normalizedLaunchRadius <= 0.72) {
        // Mid-excavation: darker freshly fractured basement rock (warm 550-1,250 K).
        const double midProgress = std::clamp((normalizedLaunchRadius - 0.40) / 0.32, 0.0, 1.0);
        const double midFloorKelvin = std::max(550.0, safeAmbientKelvin);
        const double midCeilingKelvin =
            std::max(midFloorKelvin + 80.0, std::min(1'250.0, std::max(950.0, peakShockKelvin * 0.68)));
        const double rawMidKelvin =
            (midCeilingKelvin - (midCeilingKelvin - midFloorKelvin) * midProgress) * (0.92 + 0.16 * temperatureRoll);
        initialTemperatureKelvin = std::clamp(rawMidKelvin, midFloorKelvin, std::max(1'250.0, midCeilingKelvin));
        projectileOriginProbability = 0.26;
        const float basementShade = static_cast<float>(0.58 + 0.27 * midProgress) * lithologicTintScale;
        targetZoneAlbedo = glm::clamp(targetMatteAlbedoRgb * basementShade, glm::vec3{0.045f}, glm::vec3{0.30f});
        if (secondaryRoll < 0.60) {
            secondaryAlbedo = darkGlassMeltAlbedo;
            const double midMeltFloorKelvin = std::max(1'100.0, safeAmbientKelvin);
            const double midMeltCeilingKelvin =
                std::max(midMeltFloorKelvin, std::max(1'850.0, safeAmbientKelvin + 480.0));
            secondaryTemperatureKelvin =
                std::clamp(initialTemperatureKelvin + 480.0, midMeltFloorKelvin, midMeltCeilingKelvin);
        } else {
            secondaryAlbedo = tintedMeteoriteAlbedo;
            const double midMeteoriteCeilingKelvin =
                std::max(safeAmbientKelvin, std::max(1'600.0, safeAmbientKelvin + 160.0));
            secondaryTemperatureKelvin =
                std::clamp(initialTemperatureKelvin * 1.08, safeAmbientKelvin, midMeteoriteCeilingKelvin);
        }
    } else {
        // Shallow outer rim: lighter surface regolith/crust (cooler).
        const double outerProgress = std::clamp((normalizedLaunchRadius - 0.72) / 0.22, 0.0, 1.0);
        const double rimWarmthKelvin =
            (1.0 - 0.80 * outerProgress) * std::min(240.0, std::max(0.0, peakShockKelvin - safeAmbientKelvin) * 0.15);
        initialTemperatureKelvin = std::clamp(safeAmbientKelvin + rimWarmthKelvin * (0.85 + 0.30 * temperatureRoll),
                                              safeAmbientKelvin, std::max(safeAmbientKelvin + 250.0, 540.0));
        projectileOriginProbability = 0.14;
        const float regolithShade = static_cast<float>(0.92 + 0.14 * outerProgress) * lithologicTintScale;
        targetZoneAlbedo = glm::clamp(targetMatteAlbedoRgb * regolithShade, glm::vec3{0.055f}, glm::vec3{0.42f});
        if (secondaryRoll < 0.35) {
            secondaryAlbedo = tintedMeteoriteAlbedo;
            secondaryTemperatureKelvin = std::min(initialTemperatureKelvin + 150.0, std::max(780.0, safeAmbientKelvin));
        } else {
            secondaryAlbedo =
                glm::clamp(targetMatteAlbedoRgb * (0.64f * lithologicTintScale), glm::vec3{0.045f}, glm::vec3{0.34f});
            secondaryTemperatureKelvin = std::min(initialTemperatureKelvin + 110.0, std::max(720.0, safeAmbientKelvin));
        }
    }

    const bool isProjectileFragment = originRoll < projectileOriginProbability;
    double fragmentDensityDouble = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter;
    double fragmentSpecificHeatDouble = speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin;
    double fragmentEmissivityDouble = bolideSilicateRadiativeEmissivity;
    glm::vec3 fragmentAlbedo = targetZoneAlbedo;

    if (isProjectileFragment) {
        fragmentEmissivityDouble = static_cast<double>(meteoriteProfile.radiativeEmissivity);
        if (meteoriteProfile.meteoriteClass == BolideMeteoriteClass::IronNickel) {
            fragmentDensityDouble = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter;
            fragmentSpecificHeatDouble = speciesCatalog.metallicIronSpecificHeatJoulesPerKilogramKelvin;
        } else if (meteoriteProfile.meteoriteClass == BolideMeteoriteClass::StonyIronPallasite) {
            fragmentDensityDouble = 0.5 * (speciesCatalog.metallicIronDensityKilogramsPerCubicMeter +
                                           speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter);
            fragmentSpecificHeatDouble = 0.5 * (speciesCatalog.metallicIronSpecificHeatJoulesPerKilogramKelvin +
                                                speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin);
        }
        fragmentAlbedo = tintedMeteoriteAlbedo;
        secondaryAlbedo = darkGlassMeltAlbedo;
        const double projectileSecondaryCeilingKelvin =
            std::max(safeAmbientKelvin, std::max(2'350.0, safeAmbientKelvin + 450.0));
        secondaryTemperatureKelvin =
            std::clamp(initialTemperatureKelvin * 1.08 + 180.0, safeAmbientKelvin, projectileSecondaryCeilingKelvin);
    }

    return StratigraphicEjectaMaterial{
        .densityKilogramsPerCubicMeter = static_cast<float>(fragmentDensityDouble),
        .specificHeatJoulesPerKilogramKelvin = static_cast<float>(fragmentSpecificHeatDouble),
        .radiativeEmissivity = static_cast<float>(fragmentEmissivityDouble),
        .initialTemperatureKelvin = static_cast<float>(initialTemperatureKelvin),
        .matteAlbedoRgb = fragmentAlbedo,
        .secondaryMatteAlbedoRgb = secondaryAlbedo,
        .secondaryInitialTemperatureKelvin = static_cast<float>(secondaryTemperatureKelvin),
    };
}

} // namespace derivean::engine::surfaceBolides::detail
