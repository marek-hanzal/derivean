#pragma once

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

struct RadiativeJumpUniforms {
    std::uint32_t elementCount = 0U;
    float jumpDeltaSeconds = 0.0f;
    float spaceBackgroundTemperatureKelvin = 2.7255f;
    float thermalMixedLayerReferenceDepthMeters = 2000.0f;

    // xyz = ECEF sunDirectionUnit (midpoint), w = mid-interval solarConstant [W/m^2].
    glm::vec4 sunDirectionAndSolarConstant{1.0f, 0.0f, 0.0f, 0.0f};
    // Continuous phase-aware sunlit arc parameters (#80):
    // x = start subsolar west angle (-pi, pi], y = full day count,
    // z = remainder magnitude [0, 2pi), w = signed total hour-angle change.
    glm::vec4 solarArcPhaseParameters{0.0f, 0.0f, 0.0f, 0.0f};
    // Evolving orbital declination geometry across [t0, t0 + dt] (#79):
    // x = wrappedStartOrbitalLongitudeRadians (-pi, pi], y = deltaOrbitalLongitudeRadians, z = sineAxialObliquity, w = midpointSineDeclination.
    glm::vec4 solarArcGeometryParameters{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = landed anchor unit normal (for SurfaceRadiativeJump), w = radiativeCoolingEnabledFlag (1.0 or 0.0).
    glm::vec4 surfaceAnchorDirection{0.0f, 1.0f, 0.0f, 1.0f};
    // Slice 4.1 deep interior parameters:
    // x = initialMantleTempK, y = minMantleTempK, z = mantleArealHeatCap [J/(m^2*K)], w = radiogenicDeltaT [K]
    glm::vec4 interiorReservoirParameters{2250.0f, 2.7255f, 9.827e12f, 0.0f};
    // x = crustConductivity, y = boundaryLayerMinThickness, z = crustDiffusivity, w = maxLithosphereThickness
    glm::vec4 interiorCrustParameters{3.0f, 250.0f, 1.0e-6f, 150000.0f};
    // x = convRefTempK, y = convRefFlux, z = convNusseltExp, w = flags (bit0: geothermal, bit1: crust growth, bit2: plumes)
    glm::vec4 interiorConvectionParameters{1600.0f, 0.080f, 2.5f, 7.0f};
    // x = anchorMantleDeltaK, y = anchorCrustThicknessMeters, z = crustSolidusTemperatureKelvin, w = reserved.
    glm::vec4 surfaceInteriorAnchorState{0.0f, 0.0f, 1400.0f, 0.0f};
    // Slice 4.2b plume/convection parameters:
    // x = heatPipeThresholdK, y = heatPipeRefConductance, z = boundaryLayerThinningSensitivity, w = upperLateralDiffusivity
    glm::vec4 interiorPlumeParameters{2040.0f, 320.0f, 2.4f, 0.25f};
    // x = activeUpperHeatCapFraction, y = upperMantleReferenceTempK, z = lowerLateralDiffusivity, w = broadInhibitionDiffusivity
    glm::vec4 interiorTwoLayerParameters{0.15625f, 1850.0f, 160.0f, 160.0f};
    // x = broadInhibitionLengthMeters, y = rayleighPrefactorPerKelvin, z = rbPlumeConductance, w = rbMaxPlumeConductance
    glm::vec4 interiorRayleighBenardParameters{1000000.0f, 0.0f, 420.0f, 6000.0f};
    // Exact fast-math-safe 48-bit split of 1 / C_u (12-bit hi, 12-bit mid, 24-bit lo) for < 1e-11 multi-kyr closure.
    glm::vec4 interiorInverseHeatCapacitySplit{0.0f, 0.0f, 0.0f, 0.0f};
    // x = criticalRayleighNumber (657.51), y = viscosityTempScaleK (52.7), z = anomalyScaleK (20), w = inhibitionGain (4.5)
    glm::vec4 interiorRayleighPhysicsParameters{657.51136f, 52.7f, 20.0f, 4.5f};
    // Slice 4.3 (#95) differentiation & Airy isostasy parameters:
    // x = rhoMantleAsthenosphere, y = initialMantleSourceMassHigh, z = rhoFelsicGranite, w = log10(etaRef)
    glm::vec4 interiorDifferentiationDensityParameters{3300.0f, 2950.0f, 2680.0f, 22.29f};
    // x = primaryExtractFrac, y = plumeVolcRateAt100K, z = maxChemCrustMeters, w = reworkThresholdMeters
    glm::vec4 interiorDifferentiationRateParameters{0.35f, 4.0e-7f, 35000.0f, 1500.0f};
    // x = reworkTempThresholdK, y = reworkTimescaleSeconds, z = plumeDynamicSwellDepthMeters, w = thermalExpansivityAlpha
    glm::vec4 interiorIsostasyParameters{1880.0f, 6.31152e10f, 120000.0f, 3.0e-5f};
    // x = lithosphericIsothermK, y = maxIsostaticReliefMeters, z = basaltMaterialSlot, w = graniteMaterialSlot
    glm::vec4 interiorIsostasyBoundsParameters{1473.15f, 9000.0f, 0.0f, 0.0f};
    // The three age words and the reservoir residual share the last 16-byte uniform slot.
    std::array<std::uint32_t, 3> crustAgeDurationWords{};
    float initialMantleSourceMassLow = 0.0f;
};

} // namespace derivean::render::simulation
