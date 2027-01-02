// Cohesive real-GPU and CPU continuum contract suite (996 lines) verifying Issues #789 (Unified Multi-Scale GPU Fluid
// Pipeline: Layer A 2D Shallow-Water Clipmap, Layer B 3D PBF/MLS-MPM over Band A Sparse SDF, Layer C Truong & Yuksel
// Narrow-Range Surface), #724 (Shoreline Water Surface Wavelets: refraction, diffraction, depth-limited surf breaking,
// deterministic replay), and #730 (Analytic Refractive Caustics with chromatic dispersion & Submerged Underwater
// God-Rays + Beer-Lambert extinction).
#include "GpuContractTests.hpp"

#include "UnifiedGpuFluidTestHelpers.hpp"
#include "fluid-continuum/fn/BuildDefaultFluidMaterialCatalog.hpp"
#include "fluid-continuum/fn/EvaluateFluidContinuumLaws.hpp"
#include "planet-tour-verifier/fn/DownloadHighDynamicRangeTexture.hpp"
#include "resource/fn/EmbeddedResources.hpp"
#include "unified-fluid/constant/UnifiedFluidConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <string_view>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace derivean::engine::fluidContinuum;
using namespace derivean::render::unifiedFluid;

[[nodiscard]] bool verifyEmbeddedUnifiedFluidShadersPresent() {
    constexpr std::array<std::string_view, 18U> requiredShaders{{
        "shader/unified-fluid/ShallowWaterClipmapInit.comp",
        "shader/unified-fluid/ShallowWaterPipeFlux.comp",
        "shader/unified-fluid/ShallowWaterIntegrateAndFlowPatch.comp",
        "shader/unified-fluid/UpdateShorelineWaveletSpectrum.comp",
        "shader/unified-fluid/ReconstructShorelineWaveletField.comp",
        "shader/unified-fluid/ClearFluidParticleGrid.comp",
        "shader/unified-fluid/EmitFluidParticlesFromShallowWater.comp",
        "shader/unified-fluid/ParticleToGridFluidTransfer.comp",
        "shader/unified-fluid/UpdateFluidParticleGrid.comp",
        "shader/unified-fluid/GridToParticleAndCollideFluid.comp",
        "shader/unified-fluid/SplatFluidParticles.vert",
        "shader/unified-fluid/SplatFluidParticlesDepth.frag",
        "shader/unified-fluid/SplatFluidParticlesThickness.frag",
        "shader/unified-fluid/FilterNarrowRangeFluidDepth.comp",
        "shader/unified-fluid/CompositeNarrowRangeFluidSurface.frag",
        "shader/unified-fluid/ApplySubmergedCaustics.frag",
        "shader/unified-fluid/CompositeUnderwaterExtinction.frag",
        "shader/unified-fluid/CompositeUnderwaterGodRays.frag",
    }};
    for (const std::string_view shaderKey : requiredShaders) {
        if (render::findEmbeddedRenderResource(shaderKey).isEmpty()) {
            std::fprintf(stderr, "[unified-gpu-fluid] Missing embedded shader: %.*s\n",
                         static_cast<int>(shaderKey.size()), shaderKey.data());
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyFluidContinuumCpuReferenceLaws() {
    const FluidMaterialCatalog catalog = buildDefaultFluidMaterialCatalog();
    const FluidMaterialPropertyRow& aqueous = catalog.rows[diluteAqueousFluidRowIndex];
    const FluidMaterialPropertyRow& slurry = catalog.rows[viscoplasticSlurryRowIndex];
    const FluidMaterialPropertyRow& silicateMelt = catalog.rows[incandescentSilicateMeltRowIndex];

    // 1. Arrhenius cooling stiffening: cooling silicate melt viscosity grows monotonically over > 2 orders of
    // magnitude.
    const double viscosityHot = evaluateArrheniusDynamicViscosityPascalSeconds(silicateMelt, 1450.0);
    const double viscosityWarm = evaluateArrheniusDynamicViscosityPascalSeconds(silicateMelt, 1280.0);
    const double viscosityCool = evaluateArrheniusDynamicViscosityPascalSeconds(silicateMelt, 1190.0);
    const bool arrheniusPassed =
        viscosityHot > 10.0 && viscosityWarm > viscosityHot * 4.0 && viscosityCool > viscosityWarm * 4.0;

    // 2. Bingham-Papanastasiou (1987) viscoplastic yield mobilization.
    const double aqueousMobilizationLow =
        evaluateBinghamYieldMobilizationFactor(50.0, aqueous.yieldTensionRefractiveDispersion.x);
    const double slurryMobilizationBelowYield =
        evaluateBinghamYieldMobilizationFactor(150.0, slurry.yieldTensionRefractiveDispersion.x);
    const double slurryMobilizationAboveYield =
        evaluateBinghamYieldMobilizationFactor(600.0, slurry.yieldTensionRefractiveDispersion.x);
    const double slurryEffectiveLowStrain = evaluateBinghamPapanastasiouViscosityPascalSeconds(
        slurry, static_cast<double>(slurry.densityViscosityActivationReference.w), 0.05);
    const double slurryEffectiveHighStrain = evaluateBinghamPapanastasiouViscosityPascalSeconds(
        slurry, static_cast<double>(slurry.densityViscosityActivationReference.w), 20.0);
    const bool binghamPassed = std::abs(aqueousMobilizationLow - 1.0) < 1.0e-9 && slurryMobilizationBelowYield == 0.0 &&
                               slurryMobilizationAboveYield > 0.60 &&
                               slurryEffectiveLowStrain > slurryEffectiveHighStrain * 5.0;

    // 3. Capillary-gravity Airy-Kelvin dispersion limits (Jeschke & Wojtan 2018).
    const double deepPhase = evaluateCapillaryGravityPhaseVelocityMetersPerSecond(0.4, 80.0);
    const double deepGroup = evaluateCapillaryGravityGroupVelocityMetersPerSecond(0.4, 80.0);
    const double shallowPhase = evaluateCapillaryGravityPhaseVelocityMetersPerSecond(0.05, 1.0);
    const double shallowGroup = evaluateCapillaryGravityGroupVelocityMetersPerSecond(0.05, 1.0);
    const double shallowExpected = std::sqrt(standardSurfaceGravityMetersPerSecondSquared * 1.0);
    const bool dispersionPassed = std::abs((deepGroup / deepPhase) - 0.50) < 0.02 &&
                                  std::abs(shallowPhase - shallowExpected) < 0.05 &&
                                  std::abs((shallowGroup / shallowPhase) - 1.0) < 0.02;

    // 4. Analytic 2x2 Jacobian refractive caustics conservation (Shah et al. 2007).
    const double flatCaustic = evaluateRefractiveCausticJacobianMultiplier(0.0, 0.0, 0.0, 2.0, 0.9, 1.334);
    const double focusedCrest = evaluateRefractiveCausticJacobianMultiplier(-0.35, 0.0, -0.35, 2.5, 0.9, 1.334);
    const double defocusedTrough = evaluateRefractiveCausticJacobianMultiplier(0.35, 0.0, 0.35, 2.5, 0.9, 1.334);
    double sinusoidalMean = 0.0;
    constexpr int sampleGrid = 32;
    for (int row = 0; row < sampleGrid; ++row) {
        const double phaseZ = (2.0 * std::numbers::pi * static_cast<double>(row)) / static_cast<double>(sampleGrid);
        for (int column = 0; column < sampleGrid; ++column) {
            const double phaseX =
                (2.0 * std::numbers::pi * static_cast<double>(column)) / static_cast<double>(sampleGrid);
            const double secondX = -0.22 * std::cos(phaseX);
            const double secondZ = -0.22 * std::cos(phaseZ);
            sinusoidalMean += evaluateRefractiveCausticJacobianMultiplier(secondX, 0.0, secondZ, 2.0, 0.9, 1.334);
        }
    }
    sinusoidalMean /= static_cast<double>(sampleGrid * sampleGrid);
    const bool causticsMathPassed = std::abs(flatCaustic - 1.0) < 1.0e-9 && focusedCrest > 1.35 &&
                                    defocusedTrough < 0.80 && sinusoidalMean > 0.85 && sinusoidalMean < 1.25;

    // 5. Truong & Yuksel (2018) narrow-range discontinuity preservation.
    double clampedSmoothDepth = 0.0;
    double clampedFarDepth = 0.0;
    const double smoothNeighborWeight =
        evaluateNarrowRangeBilateralDepthWeight(10.0, 10.05, 0.72, 3.0, 1.0, clampedSmoothDepth);
    const double discontinuityWeight =
        evaluateNarrowRangeBilateralDepthWeight(10.0, 6.0, 0.72, 3.0, 1.0, clampedFarDepth);
    const bool narrowRangePassed = smoothNeighborWeight > 0.90 && discontinuityWeight == 0.0;

    const bool passed = arrheniusPassed && binghamPassed && dispersionPassed && causticsMathPassed && narrowRangePassed;
    std::printf("[unified-gpu-fluid] cpu-laws: arrhenius=(%.1f<%.1f<%.1f) bingham=(%.2f/%.2f/%.2f) "
                "disp=(deepCg/Cp=%.3f shallowCp=%.2f/%.2f) caustic=(flat=%.3f crest=%.2f trough=%.2f mean=%.3f) "
                "narrowRange=(%.3f/%.3f) -> %s\n",
                viscosityHot, viscosityWarm, viscosityCool, aqueousMobilizationLow, slurryMobilizationBelowYield,
                slurryMobilizationAboveYield, deepGroup / deepPhase, shallowPhase, shallowExpected, flatCaustic,
                focusedCrest, defocusedTrough, sinusoidalMean, smoothNeighborWeight, discontinuityWeight,
                passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyLayerAShallowWaterAndRheologyGpu(render::device::GraphicsDevice& graphicsDevice,
                                                          render::world::PlanetSurfaceRenderer& renderer,
                                                          const render::world::SpaceSkyTextures& skyTextures,
                                                          const ClearAtmosphereTestBundle& atmosphere) {
    const auto sunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.45, 0.88, 0.15}));
    const auto explorer = makeTestSurfaceExplorer(true, 18.0, 0.0, -1.10, {0.0, 0.0});
    const auto flatBasinRelief =
        buildUnifiedFluidPlanetaryWaterRelief(-2.0, 2.0f, {0.22f, 0.20f, 0.16f}, 0.0f, 0.0f, 78901U);

    // 1. Hydrostatic flat-basin equilibrium: zero spurious velocity and conserved volume across 6 steps.
    double initialFlatDepthSum = 0.0;
    double finalFlatDepthSum = 0.0;
    float maximumFlatSpuriousSpeed = 0.0f;
    bool allFlatFinite = true;
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        render::world::PlanetSurfaceDrawOptions options{};
        options.explicitUnifiedFluidStepDeltaSecondsOverride = (stepIndex == 0) ? 0.0f : (1.0f / 30.0f);
        options.forceResetUnifiedFluidSimulation = (stepIndex == 0);
        options.enableShorelineWavelets = false;
        options.enableRefractiveWaterCaustics = false;
        options.enableUnderwaterGodRays = false;
        if (!renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, explorer, flatBasinRelief, sunSky,
                                     atmosphere, options, 160U, 100U)) {
            return false;
        }
        if (stepIndex == 0 || stepIndex == 5) {
            std::vector<glm::vec4> ringZeroCells;
            if (!renderer.unifiedFluidRenderer().readbackShallowWaterRingZeroSynchronously(ringZeroCells)) {
                return false;
            }
            double depthSum = 0.0;
            for (const glm::vec4& cell : ringZeroCells) {
                if (!std::isfinite(cell.x) || !std::isfinite(cell.y) || !std::isfinite(cell.z) ||
                    !std::isfinite(cell.w)) {
                    allFlatFinite = false;
                }
                depthSum += static_cast<double>(std::max(cell.x, 0.0f));
                if (stepIndex == 5) {
                    maximumFlatSpuriousSpeed = std::max(maximumFlatSpuriousSpeed, std::hypot(cell.y, cell.z));
                }
            }
            if (stepIndex == 0) {
                initialFlatDepthSum = depthSum;
            } else {
                finalFlatDepthSum = depthSum;
            }
        }
    }
    const double flatVolumeDriftPercent =
        initialFlatDepthSum > 1.0 ? (100.0 * std::abs(finalFlatDepthSum - initialFlatDepthSum) / initialFlatDepthSum)
                                  : 100.0;
    const bool hydrostaticPassed = allFlatFinite && flatVolumeDriftPercent < 1.0 && maximumFlatSpuriousSpeed < 0.01f;

    // 2. Crater/mound spreading conservation + 3-regime 100% data-driven rheology ordering in ONE uniform GPU shader.
    const FluidMaterialCatalog catalog = buildDefaultFluidMaterialCatalog();
    const auto dryPlainRelief =
        buildUnifiedFluidPlanetaryWaterRelief(0.0, 0.0f, {0.22f, 0.20f, 0.16f}, 0.0f, 0.0f, 78902U);

    struct RheologySpreadResult {
        double volumeAfterInjection = 0.0;
        double volumeAfterSpreading = 0.0;
        double meanOuterSpreadDepth = 0.0;
        float peakHorizontalSpeed = 0.0f;
        bool valid = false;
    };

    const auto runMoundSpreadingForMaterialRow = [&](const FluidMaterialPropertyRow& row) -> RheologySpreadResult {
        RheologySpreadResult result{};
        const FluidParticleImpulseInjection moundSource{
            .centerChartAndRadiusMeters = {0.0f, 0.5f, 0.0f, 6.0f},
            .velocityAndVolumeRate = {0.0f, 0.0f, 0.0f, 950.0f},
            .thermalAndRheologyParameters = {row.densityViscosityActivationReference.w,
                                             row.densityViscosityActivationReference.y,
                                             row.yieldTensionRefractiveDispersion.x,
                                             row.densityViscosityActivationReference.x},
            .opticalAndEmissionBudget = {row.yieldTensionRefractiveDispersion.y, 0.2f, 0.1f, 0.0f},
        };
        const std::array<FluidParticleImpulseInjection, 1U> injections{{moundSource}};

        for (int stepIndex = 0; stepIndex < 14; ++stepIndex) {
            render::world::PlanetSurfaceDrawOptions options{};
            options.explicitUnifiedFluidStepDeltaSecondsOverride = 1.0f / 30.0f;
            options.forceResetUnifiedFluidSimulation = (stepIndex == 0);
            options.unifiedFluidMaterialOverride = row;
            options.enableShorelineWavelets = false;
            options.enableRefractiveWaterCaustics = false;
            options.enableUnderwaterGodRays = false;
            if (stepIndex < 3) {
                options.fluidImpulseInjections = injections;
            }
            if (!renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, explorer, dryPlainRelief, sunSky,
                                         atmosphere, options, 160U, 100U)) {
                return result;
            }
            if (stepIndex == 2 || stepIndex == 13) {
                std::vector<glm::vec4> ringZeroCells;
                if (!renderer.unifiedFluidRenderer().readbackShallowWaterRingZeroSynchronously(ringZeroCells)) {
                    return result;
                }
                double volumeSum = 0.0;
                double outerDepthSum = 0.0;
                std::size_t outerCellCount = 0U;
                const int halfSide = static_cast<int>(unifiedFluidShallowWaterRingCellsPerSide / 2U);
                for (std::uint32_t rowIndex = 0U; rowIndex < unifiedFluidShallowWaterRingCellsPerSide; ++rowIndex) {
                    for (std::uint32_t columnIndex = 0U; columnIndex < unifiedFluidShallowWaterRingCellsPerSide;
                         ++columnIndex) {
                        const glm::vec4 cell = ringZeroCells[static_cast<std::size_t>(rowIndex) *
                                                                 unifiedFluidShallowWaterRingCellsPerSide +
                                                             columnIndex];
                        if (!std::isfinite(cell.x) || !std::isfinite(cell.y) || !std::isfinite(cell.z)) {
                            return result;
                        }
                        volumeSum += static_cast<double>(std::max(cell.x, 0.0f));
                        if (stepIndex == 13) {
                            result.peakHorizontalSpeed =
                                std::max(result.peakHorizontalSpeed, std::hypot(cell.y, cell.z));
                            const double distanceMeters =
                                std::hypot(static_cast<double>(static_cast<int>(columnIndex) - halfSide),
                                           static_cast<double>(static_cast<int>(rowIndex) - halfSide)) *
                                static_cast<double>(shallowWaterRingZeroCellSpacingMeters);
                            if (distanceMeters >= 6.0 && distanceMeters <= 24.0) {
                                outerDepthSum += static_cast<double>(std::max(cell.x, 0.0f));
                                ++outerCellCount;
                            }
                        }
                    }
                }
                if (stepIndex == 2) {
                    result.volumeAfterInjection = volumeSum;
                } else {
                    result.volumeAfterSpreading = volumeSum;
                    result.meanOuterSpreadDepth =
                        outerCellCount > 0U ? (outerDepthSum / static_cast<double>(outerCellCount)) : 0.0;
                }
            }
        }
        result.valid = true;
        return result;
    };

    const RheologySpreadResult aqueousResult =
        runMoundSpreadingForMaterialRow(catalog.rows[diluteAqueousFluidRowIndex]);
    const RheologySpreadResult slurryResult = runMoundSpreadingForMaterialRow(catalog.rows[viscoplasticSlurryRowIndex]);
    const RheologySpreadResult silicateMeltResult =
        runMoundSpreadingForMaterialRow(catalog.rows[incandescentSilicateMeltRowIndex]);

    const double aqueousDriftPercent =
        aqueousResult.volumeAfterInjection > 1.0e-3
            ? (100.0 * std::abs(aqueousResult.volumeAfterSpreading - aqueousResult.volumeAfterInjection) /
               aqueousResult.volumeAfterInjection)
            : 100.0;
    const bool conservationPassed = aqueousResult.valid && slurryResult.valid && silicateMeltResult.valid &&
                                    aqueousResult.volumeAfterInjection > 5.0 && aqueousDriftPercent < 2.0;
    const bool rheologyOrderingPassed =
        aqueousResult.peakHorizontalSpeed > 0.20f &&
        aqueousResult.peakHorizontalSpeed > slurryResult.peakHorizontalSpeed * 1.15f &&
        slurryResult.peakHorizontalSpeed > silicateMeltResult.peakHorizontalSpeed * 1.15f;

    const bool passed = hydrostaticPassed && conservationPassed && rheologyOrderingPassed;
    std::printf("[unified-gpu-fluid] layer-a-swe: flatDrift=%.4f%% flatMaxV=%.5f | moundVol=%.2f->%.2f (drift=%.3f%%) "
                "rheologyPeakV=(aqueous=%.3f > slurry=%.3f > melt=%.3f m/s) -> %s\n",
                flatVolumeDriftPercent, maximumFlatSpuriousSpeed, aqueousResult.volumeAfterInjection,
                aqueousResult.volumeAfterSpreading, aqueousDriftPercent, aqueousResult.peakHorizontalSpeed,
                slurryResult.peakHorizontalSpeed, silicateMeltResult.peakHorizontalSpeed, passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyLayerBParticlesAndLayerCNarrowRangeGpu(render::device::GraphicsDevice& graphicsDevice,
                                                                render::world::PlanetSurfaceRenderer& renderer,
                                                                const render::world::SpaceSkyTextures& skyTextures,
                                                                const ClearAtmosphereTestBundle& atmosphere) {
    const auto sunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.45, 0.88, 0.20}));
    const auto explorer = makeTestSurfaceExplorer(true, 6.0, 0.0, -0.35, {0.0, 14.0});
    const auto flatGroundRelief =
        buildUnifiedFluidPlanetaryWaterRelief(0.0, 0.0f, {0.26f, 0.24f, 0.20f}, 0.0f, 0.0f, 78910U);
    const FluidMaterialCatalog catalog = buildDefaultFluidMaterialCatalog();

    // Emit an elevated jet of 3D fluid particles directly in front of the camera (0, +4.2 m, 0) falling onto solid
    // ground at y = 0 m, exercising Layer B P2G/G2P + 1-step Sparse SDF/bed collision + Layer C Narrow-Range Bilateral
    // Filter.
    const FluidMaterialPropertyRow& aqueousRow = catalog.rows[diluteAqueousFluidRowIndex];
    const FluidParticleImpulseInjection jetInjection{
        .centerChartAndRadiusMeters = {0.0f, 4.2f, 0.0f, 1.4f},
        .velocityAndVolumeRate = {1.8f, -1.2f, 0.0f, 16.0f},
        .thermalAndRheologyParameters = {aqueousRow.densityViscosityActivationReference.w,
                                         aqueousRow.densityViscosityActivationReference.y,
                                         aqueousRow.yieldTensionRefractiveDispersion.x,
                                         aqueousRow.densityViscosityActivationReference.x},
        .opticalAndEmissionBudget = {aqueousRow.yieldTensionRefractiveDispersion.y, 0.15f, 0.08f, 48.0f},
    };
    const std::array<FluidParticleImpulseInjection, 1U> injections{{jetInjection}};

    PresentedFrame::Surface finalParticleFrame{nullptr, SDL_DestroySurface};
    for (int stepIndex = 0; stepIndex < 16; ++stepIndex) {
        render::world::PlanetSurfaceDrawOptions options{};
        options.explicitUnifiedFluidStepDeltaSecondsOverride = 1.0f / 30.0f;
        options.forceResetUnifiedFluidSimulation = (stepIndex == 0);
        options.enableShorelineWavelets = false;
        options.enableRefractiveWaterCaustics = false;
        options.enableUnderwaterGodRays = false;
        if (stepIndex < 8) {
            options.fluidImpulseInjections = injections;
        }
        finalParticleFrame = renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, explorer, flatGroundRelief,
                                                     sunSky, atmosphere, options, 320U, 200U);
        if (!finalParticleFrame) {
            return false;
        }
    }

    std::array<std::uint32_t, unifiedFluidCounterBufferWordCount> counters{};
    std::vector<GpuFluidParticle> activeParticles;
    std::vector<float> rawDepth;
    std::vector<float> filteredDepth;
    std::uint32_t depthWidth = 0U;
    std::uint32_t depthHeight = 0U;
    if (!renderer.unifiedFluidRenderer().readbackSimulationCountersSynchronously(counters) ||
        !renderer.unifiedFluidRenderer().readbackActiveParticlesSynchronously(512U, activeParticles) ||
        !renderer.unifiedFluidRenderer().readbackNarrowRangeDepthTexturesSynchronously(rawDepth, filteredDepth,
                                                                                       depthWidth, depthHeight)) {
        return false;
    }

    bool allParticlesFinite = !activeParticles.empty();
    float minimumParticleElevationMeters = 1.0e9f;
    float maximumParticleEastMeters = -1.0e9f;
    for (const GpuFluidParticle& particle : activeParticles) {
        const glm::vec4 position = particle.positionChartAndMassKilograms;
        const glm::vec4 velocity = particle.velocityChartAndRadiusMeters;
        if (!std::isfinite(position.x) || !std::isfinite(position.y) || !std::isfinite(position.z) ||
            !std::isfinite(velocity.x) || !std::isfinite(velocity.y) || !std::isfinite(velocity.z)) {
            allParticlesFinite = false;
        }
        minimumParticleElevationMeters = std::min(minimumParticleElevationMeters, position.y);
        maximumParticleEastMeters = std::max(maximumParticleEastMeters, position.x);
    }

    // Measure Truong & Yuksel (2018) narrow-range depth smoothing vs raw sphere depth on interior fluid pixels.
    std::size_t validRawPixels = 0U;
    std::size_t interiorSmoothSamples = 0U;
    double rawCurvatureSum = 0.0;
    double filteredCurvatureSum = 0.0;
    bool allDepthFinite = true;
    for (std::uint32_t row = 1U; row + 1U < depthHeight; ++row) {
        for (std::uint32_t column = 1U; column + 1U < depthWidth; ++column) {
            const std::size_t centerIndex = static_cast<std::size_t>(row) * depthWidth + column;
            const float rawCenter = rawDepth[centerIndex];
            const float filteredCenter = filteredDepth[centerIndex];
            if (!std::isfinite(rawCenter) || !std::isfinite(filteredCenter)) {
                allDepthFinite = false;
            }
            if (rawCenter > 1.0e-3f) {
                ++validRawPixels;
                const float rawLeft = rawDepth[centerIndex - 1U];
                const float rawRight = rawDepth[centerIndex + 1U];
                const float filteredLeft = filteredDepth[centerIndex - 1U];
                const float filteredRight = filteredDepth[centerIndex + 1U];
                if (rawLeft > 1.0e-3f && rawRight > 1.0e-3f && filteredLeft > 1.0e-3f && filteredRight > 1.0e-3f &&
                    std::abs(rawLeft - rawCenter) < 0.6f && std::abs(rawRight - rawCenter) < 0.6f) {
                    rawCurvatureSum += std::abs(static_cast<double>(rawLeft - 2.0f * rawCenter + rawRight));
                    filteredCurvatureSum +=
                        std::abs(static_cast<double>(filteredLeft - 2.0f * filteredCenter + filteredRight));
                    ++interiorSmoothSamples;
                }
            }
        }
    }
    const double meanRawCurvature =
        interiorSmoothSamples > 0U ? (rawCurvatureSum / static_cast<double>(interiorSmoothSamples)) : 0.0;
    const double meanFilteredCurvature =
        interiorSmoothSamples > 0U ? (filteredCurvatureSum / static_cast<double>(interiorSmoothSamples)) : 0.0;

    const auto hdrAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), renderer.filmicPostProcess().hdrSceneTexture(),
        renderer.filmicPostProcess().hdrSceneFormat(), renderer.filmicPostProcess().hdrSceneWidthPixels(),
        renderer.filmicPostProcess().hdrSceneHeightPixels(), "UnifiedFluidLayerCHdr");

    // Verify 0-cost inactive skip when resetting on a calm frame with zero impulses.
    render::world::PlanetSurfaceDrawOptions resetCalmOptions{};
    resetCalmOptions.forceResetUnifiedFluidSimulation = true;
    resetCalmOptions.explicitUnifiedFluidStepDeltaSecondsOverride = 0.0f;
    const auto calmFrame = renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, explorer, flatGroundRelief,
                                                   sunSky, atmosphere, resetCalmOptions, 320U, 200U);
    const UnifiedFluidTelemetry calmTelemetry = renderer.unifiedFluidRenderer().telemetry();

    const bool passed = counters[5U] >= 32U && allParticlesFinite && minimumParticleElevationMeters >= -0.05f &&
                        maximumParticleEastMeters > 0.5f && allDepthFinite && validRawPixels >= 40U &&
                        interiorSmoothSamples >= 10U && meanFilteredCurvature < meanRawCurvature * 0.85 &&
                        hdrAudit.present && hdrAudit.isZeroNotANumberAndInfinity() && calmFrame &&
                        !calmTelemetry.narrowRangeSurfaceActive;

    std::printf("[unified-gpu-fluid] layer-b-c: activeParticles=%u minY=%.3fm maxEast=%.2fm validDepthPx=%zu "
                "smoothSamples=%zu rawRough=%.5f filteredRough=%.5f hdr(NaN=%zu Inf=%zu) calmSkip=%d -> %s\n",
                counters[5U], minimumParticleElevationMeters, maximumParticleEastMeters, validRawPixels,
                interiorSmoothSamples, meanRawCurvature, meanFilteredCurvature, hdrAudit.notANumberPixelCount,
                hdrAudit.infinityPixelCount, !calmTelemetry.narrowRangeSurfaceActive ? 1 : 0, passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyShorelineWaveletsGpu(render::device::GraphicsDevice& graphicsDevice,
                                              render::world::PlanetSurfaceRenderer& renderer,
                                              const render::world::SpaceSkyTextures& skyTextures,
                                              const ClearAtmosphereTestBundle& atmosphere) {
    const auto sunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.55, 0.82, 0.15}));
    const auto coastalExplorer = makeTestSurfaceExplorer(true, 24.0, 0.5 * std::numbers::pi, -0.75, {0.0, 0.0});
    const glm::vec3 obliqueWind = glm::normalize(glm::vec3{0.7071f, 0.0f, 0.7071f});

    // Coastal bay sloping smoothly upward to dry land along East (+X > +24 m) with an emergent sea stack at (-12, 0).
    const auto coastalRelief = buildUnifiedFluidCustomBathymetryRelief(
        coastalExplorer, 2.0, 48U, 1.8f, 7.5f, obliqueWind, 78920U,
        [](double eastMeters, double southMeters, double& bedElevationMetersOut, float& waterDepthMetersOut,
           float& waveExposureOut, glm::vec3& bedAlbedoRgbOut) {
            const double distanceToStack = std::hypot(eastMeters + 12.0, southMeters);
            if (distanceToStack < 6.0) {
                bedElevationMetersOut = 4.5;
                waterDepthMetersOut = 0.0f;
                waveExposureOut = 0.0f;
                bedAlbedoRgbOut = {0.18f, 0.17f, 0.16f};
                return;
            }
            const double slopingBedMeters = std::clamp((eastMeters - 24.0) * 0.25, -14.0, 5.0);
            bedElevationMetersOut = slopingBedMeters;
            waterDepthMetersOut = slopingBedMeters < 0.0 ? static_cast<float>(-slopingBedMeters) : 0.0f;
            waveExposureOut = slopingBedMeters < 0.0 ? 1.0f : 0.0f;
            bedAlbedoRgbOut = {0.34f, 0.30f, 0.23f};
        });

    // Re-run identically on a fresh cold renderer to verify bitwise deterministic replay (0.0 image & field diff).
    render::world::PlanetSurfaceRenderer firstRunRenderer;
    render::world::PlanetSurfaceRenderer replayRenderer;
    if (!firstRunRenderer.initialize(graphicsDevice) || !replayRenderer.initialize(graphicsDevice)) {
        firstRunRenderer.release();
        replayRenderer.release();
        return false;
    }

    PresentedFrame::Surface firstRunFrame{nullptr, SDL_DestroySurface};
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        render::world::PlanetSurfaceDrawOptions options{};
        options.liveSurfaceElapsedSeconds = static_cast<double>(stepIndex) * (1.0 / 30.0);
        options.explicitUnifiedFluidStepDeltaSecondsOverride = 1.0f / 30.0f;
        options.forceResetUnifiedFluidSimulation = (stepIndex == 0);
        options.enableShorelineWavelets = true;
        options.enableRefractiveWaterCaustics = false;
        options.enableUnderwaterGodRays = false;
        firstRunFrame = renderUnifiedFluidFrame(graphicsDevice, firstRunRenderer, skyTextures, coastalExplorer,
                                                coastalRelief, sunSky, atmosphere, options, 320U, 200U);
        if (!firstRunFrame) {
            firstRunRenderer.release();
            replayRenderer.release();
            return false;
        }
    }

    std::vector<glm::vec4> firstWaveletField;
    if (!firstRunRenderer.unifiedFluidRenderer().readbackWaveletFieldSynchronously(firstWaveletField)) {
        firstRunRenderer.release();
        replayRenderer.release();
        return false;
    }
    const glm::vec2 waveletOrigin = {
        firstRunRenderer.unifiedFluidRenderer().samplingUniforms().shorelineWaveletOriginSpanAndActive.x,
        firstRunRenderer.unifiedFluidRenderer().samplingUniforms().shorelineWaveletOriginSpanAndActive.y,
    };
    firstRunRenderer.release();

    PresentedFrame::Surface replayRunFrame{nullptr, SDL_DestroySurface};
    for (int stepIndex = 0; stepIndex < 6; ++stepIndex) {
        render::world::PlanetSurfaceDrawOptions options{};
        options.liveSurfaceElapsedSeconds = static_cast<double>(stepIndex) * (1.0 / 30.0);
        options.explicitUnifiedFluidStepDeltaSecondsOverride = 1.0f / 30.0f;
        options.forceResetUnifiedFluidSimulation = (stepIndex == 0);
        options.enableShorelineWavelets = true;
        options.enableRefractiveWaterCaustics = false;
        options.enableUnderwaterGodRays = false;
        replayRunFrame = renderUnifiedFluidFrame(graphicsDevice, replayRenderer, skyTextures, coastalExplorer,
                                                 coastalRelief, sunSky, atmosphere, options, 320U, 200U);
        if (!replayRunFrame) {
            replayRenderer.release();
            return false;
        }
    }
    std::vector<glm::vec4> replayWaveletField;
    if (!replayRenderer.unifiedFluidRenderer().readbackWaveletFieldSynchronously(replayWaveletField)) {
        replayRenderer.release();
        return false;
    }
    replayRenderer.release();

    const double replayImageMaximumDelta = measurePatchMaximumRgbDelta(*firstRunFrame, *replayRunFrame, 0, 0, 320, 200);
    double replayFieldMaximumDelta = 0.0;
    double shallowEastSlopeEnergy = 0.0;
    double shallowSouthSlopeEnergy = 0.0;
    double shoalMaximumBreaking = 0.0;
    double deepMaximumBreaking = 0.0;
    double stackShadowSlopeEnergy = 0.0;
    bool allFinite = (firstWaveletField.size() == replayWaveletField.size());
    const float domainSpan = unifiedFluidWaveletDomainSpanMeters;

    for (std::uint32_t row = 0U; row < unifiedFluidWaveletFieldCellsPerSide; ++row) {
        for (std::uint32_t column = 0U; column < unifiedFluidWaveletFieldCellsPerSide; ++column) {
            const std::size_t index = static_cast<std::size_t>(row) * unifiedFluidWaveletFieldCellsPerSide + column;
            const glm::vec4 sample = firstWaveletField[index];
            const glm::vec4 replay = replayWaveletField[index];
            if (!std::isfinite(sample.x) || !std::isfinite(sample.y) || !std::isfinite(sample.z) ||
                !std::isfinite(sample.w)) {
                allFinite = false;
            }
            replayFieldMaximumDelta =
                std::max(replayFieldMaximumDelta,
                         static_cast<double>(std::max({std::abs(sample.x - replay.x), std::abs(sample.y - replay.y),
                                                       std::abs(sample.z - replay.z), std::abs(sample.w - replay.w)})));

            const float chartEast =
                waveletOrigin.x +
                ((static_cast<float>(column) + 0.5f) / unifiedFluidWaveletFieldCellsPerSide) * domainSpan;
            const float chartSouth =
                waveletOrigin.y +
                ((static_cast<float>(row) + 0.5f) / unifiedFluidWaveletFieldCellsPerSide) * domainSpan;
            // Shallow sloping band right offshore of the East beach (east in [10, 22] -> depth in [0.5, 3.5] m).
            if (chartEast >= 10.0f && chartEast <= 22.0f && std::abs(chartSouth) <= 28.0f) {
                shallowEastSlopeEnergy += static_cast<double>(sample.y * sample.y);
                shallowSouthSlopeEnergy += static_cast<double>(sample.z * sample.z);
                shoalMaximumBreaking = std::max(shoalMaximumBreaking, static_cast<double>(sample.w));
            }
            // Deep offshore water west of the sea stack (east in [-55, -35] -> depth >= 14 m).
            if (chartEast >= -55.0f && chartEast <= -35.0f && std::abs(chartSouth) <= 24.0f) {
                deepMaximumBreaking = std::max(deepMaximumBreaking, static_cast<double>(sample.w));
            }
            // Diffracted wake region just leeward of the sea stack (east in [-4, +4], south in [-6, +6]).
            if (chartEast >= -4.0f && chartEast <= 4.0f && std::abs(chartSouth) <= 6.0f) {
                stackShadowSlopeEnergy += static_cast<double>(sample.y * sample.y + sample.z * sample.z);
            }
        }
    }

    // Verify exact 0.0 wavelet field in sheltered zero-exposure water.
    const auto shelteredRelief = buildUnifiedFluidCustomBathymetryRelief(
        coastalExplorer, 2.0, 48U, 1.8f, 7.5f, obliqueWind, 78921U,
        [](double eastMeters, double, double& bedElevationMetersOut, float& waterDepthMetersOut, float& waveExposureOut,
           glm::vec3& bedAlbedoRgbOut) {
            bedElevationMetersOut = std::clamp((eastMeters - 24.0) * 0.25, -14.0, 5.0);
            waterDepthMetersOut = bedElevationMetersOut < 0.0 ? static_cast<float>(-bedElevationMetersOut) : 0.0f;
            waveExposureOut = 0.0f;
            bedAlbedoRgbOut = {0.25f, 0.24f, 0.22f};
        });
    render::world::PlanetSurfaceDrawOptions shelteredOptions{};
    shelteredOptions.forceResetUnifiedFluidSimulation = true;
    shelteredOptions.explicitUnifiedFluidStepDeltaSecondsOverride = 1.0f / 30.0f;
    shelteredOptions.enableShorelineWavelets = true;
    if (!renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, coastalExplorer, shelteredRelief, sunSky,
                                 atmosphere, shelteredOptions, 160U, 100U)) {
        return false;
    }
    std::vector<glm::vec4> shelteredWaveletField;
    if (!renderer.unifiedFluidRenderer().readbackWaveletFieldSynchronously(shelteredWaveletField)) {
        return false;
    }
    double shelteredMaximumMagnitude = 0.0;
    for (const glm::vec4& sample : shelteredWaveletField) {
        shelteredMaximumMagnitude = std::max(shelteredMaximumMagnitude,
                                             static_cast<double>(std::max({std::abs(sample.x), std::abs(sample.y),
                                                                           std::abs(sample.z), std::abs(sample.w)})));
    }

    // Snell refraction bends 45-deg incident waves toward the East shoreward normal -> East slope energy > South slope
    // energy!
    const bool refractionPassed =
        shallowEastSlopeEnergy > 0.25 && shallowEastSlopeEnergy > shallowSouthSlopeEnergy * 1.10;
    const bool diffractionPassed = stackShadowSlopeEnergy > 0.05;
    const bool breakingPassed = shoalMaximumBreaking > 0.05 && deepMaximumBreaking < 1.0e-4;
    const bool shelteredZeroPassed = shelteredMaximumMagnitude < 1.0e-4;
    const bool replayPassed = replayImageMaximumDelta == 0.0 && replayFieldMaximumDelta == 0.0;

    const bool passed =
        allFinite && refractionPassed && diffractionPassed && breakingPassed && shelteredZeroPassed && replayPassed;
    std::printf("[unified-gpu-fluid] wavelets-724: slopeEnergy(east=%.3f > south=%.3f) stackDiffract=%.3f "
                "breaking(shoal=%.3f deep=%.4f) shelteredMax=%.5f replay(img=%.1f field=%.5f) -> %s\n",
                shallowEastSlopeEnergy, shallowSouthSlopeEnergy, stackShadowSlopeEnergy, shoalMaximumBreaking,
                deepMaximumBreaking, shelteredMaximumMagnitude, replayImageMaximumDelta, replayFieldMaximumDelta,
                passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyRefractiveCausticsAndUnderwaterGodRaysGpu(render::device::GraphicsDevice& graphicsDevice,
                                                                   render::world::PlanetSurfaceRenderer& renderer,
                                                                   const render::world::SpaceSkyTextures& skyTextures,
                                                                   const ClearAtmosphereTestBundle& atmosphere) {
    // 1. #730 Analytic Refractive Caustics on a clear sunlit -2.2 m sandy lagoon vs caustics OFF vs flat control.
    const auto middaySunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.25, 0.96, 0.10}));
    const auto lagoonExplorer = makeTestSurfaceExplorer(true, 10.0, 0.0, -1.25, {0.0, 0.0});
    const auto wavyLagoonRelief =
        buildUnifiedFluidPlanetaryWaterRelief(-2.2, 2.2f, {0.42f, 0.38f, 0.30f}, 1.2f, 6.0f, 78930U);
    const auto flatLagoonRelief =
        buildUnifiedFluidPlanetaryWaterRelief(-2.2, 2.2f, {0.42f, 0.38f, 0.30f}, 0.0f, 0.0f, 78931U);

    render::world::PlanetSurfaceDrawOptions causticsOnOptions{};
    causticsOnOptions.forceResetUnifiedFluidSimulation = true;
    causticsOnOptions.explicitUnifiedFluidStepDeltaSecondsOverride = 0.0f;
    causticsOnOptions.enableRefractiveWaterCaustics = true;
    causticsOnOptions.enableUnderwaterGodRays = true;

    render::world::PlanetSurfaceDrawOptions causticsOffOptions = causticsOnOptions;
    causticsOffOptions.enableRefractiveWaterCaustics = false;

    // Settle temporal passes (Hi-Z / Radiance Cascades) per relief before paired caustics ON vs OFF A/B capture.
    if (!renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, lagoonExplorer, wavyLagoonRelief, middaySunSky,
                                 atmosphere, causticsOffOptions, 320U, 200U)) {
        return false;
    }
    const auto wavyCausticsOnFrame =
        renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, lagoonExplorer, wavyLagoonRelief, middaySunSky,
                                atmosphere, causticsOnOptions, 320U, 200U);
    const auto wavyCausticsOffFrame =
        renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, lagoonExplorer, wavyLagoonRelief, middaySunSky,
                                atmosphere, causticsOffOptions, 320U, 200U);
    if (!renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, lagoonExplorer, flatLagoonRelief, middaySunSky,
                                 atmosphere, causticsOffOptions, 320U, 200U)) {
        return false;
    }
    const auto flatCausticsOnFrame =
        renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, lagoonExplorer, flatLagoonRelief, middaySunSky,
                                atmosphere, causticsOnOptions, 320U, 200U);
    const auto flatCausticsOffFrame =
        renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, lagoonExplorer, flatLagoonRelief, middaySunSky,
                                atmosphere, causticsOffOptions, 320U, 200U);
    if (!wavyCausticsOnFrame || !wavyCausticsOffFrame || !flatCausticsOnFrame || !flatCausticsOffFrame) {
        return false;
    }

    const double wavyOnContrast = measurePatchSpatialLuminanceContrast(*wavyCausticsOnFrame, 60, 40, 200, 120);
    const double wavyOffContrast = measurePatchSpatialLuminanceContrast(*wavyCausticsOffFrame, 60, 40, 200, 120);
    const double wavyCausticDelta =
        measurePatchMeanAbsoluteRgbDelta(*wavyCausticsOnFrame, *wavyCausticsOffFrame, 60, 40, 200, 120);
    const double flatCausticDelta =
        measurePatchMeanAbsoluteRgbDelta(*flatCausticsOnFrame, *flatCausticsOffFrame, 60, 40, 200, 120);
    const bool aboveWaterNotSubmerged = !renderer.unifiedFluidRenderer().isCameraSubmergedUnderwater();

    // 2. #730 Submerged Underwater Camera: RGB Beer-Lambert spectral extinction + directional underwater god-rays.
    const auto deepLagoonRelief =
        buildUnifiedFluidPlanetaryWaterRelief(-16.0, 16.0f, {0.36f, 0.34f, 0.28f}, 1.4f, 6.5f, 78932U);
    const auto underwaterSunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.72, 0.69, 0.0}));
    // Eye at y = -3.0 m (submerged 3.0 m below water surface at y = 0 m): yaw = pi/2 looks East (+X, toward Sun),
    // yaw = -pi/2 looks West (-X, away from Sun).
    auto sunwardUnderwaterExplorer = makeTestSurfaceExplorer(true, -4.7, 0.5 * std::numbers::pi, 0.16, {0.0, 0.0});
    sunwardUnderwaterExplorer.hasAbsoluteFlightElevation = true;
    sunwardUnderwaterExplorer.absoluteFlightElevationMeters = -4.7;
    sunwardUnderwaterExplorer.synchronizedFlightAltitudeMeters = -4.7;
    auto antisolarUnderwaterExplorer = sunwardUnderwaterExplorer;
    antisolarUnderwaterExplorer.yawRadians = -0.5 * std::numbers::pi;

    render::world::PlanetSurfaceDrawOptions underwaterOnOptions{};
    underwaterOnOptions.forceResetUnifiedFluidSimulation = true;
    underwaterOnOptions.explicitUnifiedFluidStepDeltaSecondsOverride = 0.0f;
    underwaterOnOptions.enableRefractiveWaterCaustics = true;
    underwaterOnOptions.enableUnderwaterGodRays = true;

    render::world::PlanetSurfaceDrawOptions underwaterOffOptions = underwaterOnOptions;
    underwaterOffOptions.enableUnderwaterGodRays = false;

    const auto underwaterSunwardOnFrame =
        renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, sunwardUnderwaterExplorer, deepLagoonRelief,
                                underwaterSunSky, atmosphere, underwaterOnOptions, 320U, 200U);
    const bool detectedSubmerged = renderer.unifiedFluidRenderer().isCameraSubmergedUnderwater();
    const auto underwaterHdrAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), renderer.filmicPostProcess().hdrSceneTexture(),
        renderer.filmicPostProcess().hdrSceneFormat(), renderer.filmicPostProcess().hdrSceneWidthPixels(),
        renderer.filmicPostProcess().hdrSceneHeightPixels(), "UnifiedFluidUnderwaterHdr");
    const auto underwaterAntisolarOnFrame =
        renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, antisolarUnderwaterExplorer, deepLagoonRelief,
                                underwaterSunSky, atmosphere, underwaterOnOptions, 320U, 200U);
    const auto underwaterSunwardOffFrame =
        renderUnifiedFluidFrame(graphicsDevice, renderer, skyTextures, sunwardUnderwaterExplorer, deepLagoonRelief,
                                underwaterSunSky, atmosphere, underwaterOffOptions, 320U, 200U);
    if (!underwaterSunwardOnFrame || !underwaterAntisolarOnFrame || !underwaterSunwardOffFrame) {
        return false;
    }

    const PatchColorStatistics sunwardOnPatch = measureSurfacePatchColor(*underwaterSunwardOnFrame, 80, 40, 160, 110);
    const PatchColorStatistics antisolarOnPatch =
        measureSurfacePatchColor(*underwaterAntisolarOnFrame, 80, 40, 160, 110);
    const PatchColorStatistics sunwardOffPatch = measureSurfacePatchColor(*underwaterSunwardOffFrame, 80, 40, 160, 110);
    const double underwaterEffectDelta =
        measurePatchMeanAbsoluteRgbDelta(*underwaterSunwardOnFrame, *underwaterSunwardOffFrame, 80, 40, 160, 110);

    const bool causticsPassed = wavyCausticDelta > 0.35 && wavyOnContrast >= wavyOffContrast && flatCausticDelta < 0.05;
    const bool underwaterPassed = aboveWaterNotSubmerged && detectedSubmerged && underwaterHdrAudit.present &&
                                  underwaterHdrAudit.isZeroNotANumberAndInfinity() && underwaterEffectDelta > 2.0 &&
                                  sunwardOnPatch.meanLuminance > antisolarOnPatch.meanLuminance + 2.0 &&
                                  (sunwardOnPatch.meanBlue + sunwardOnPatch.meanGreen) > sunwardOnPatch.meanRed * 1.45;

    const bool passed = causticsPassed && underwaterPassed;
    std::printf("[unified-gpu-fluid] caustics-underwater-730: wavyDelta=%.3f contrast(on=%.2f off=%.2f) "
                "flatDelta=%.4f | submerged=%d sunwardRGB=(%.1f,%.1f,%.1f L=%.1f) antiSolarL=%.1f offL=%.1f "
                "effectDelta=%.2f hdr(NaN=%zu Inf=%zu) -> %s\n",
                wavyCausticDelta, wavyOnContrast, wavyOffContrast, flatCausticDelta, detectedSubmerged ? 1 : 0,
                sunwardOnPatch.meanRed, sunwardOnPatch.meanGreen, sunwardOnPatch.meanBlue, sunwardOnPatch.meanLuminance,
                antisolarOnPatch.meanLuminance, sunwardOffPatch.meanLuminance, underwaterEffectDelta,
                underwaterHdrAudit.notANumberPixelCount, underwaterHdrAudit.infinityPixelCount,
                passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyReviewHardeningContractsGpu(render::device::GraphicsDevice& graphicsDevice,
                                                     const render::world::SpaceSkyTextures& skyTextures,
                                                     const ClearAtmosphereTestBundle& atmosphere) {
    const auto sunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.45, 0.88, 0.15}));
    const auto explorer = makeTestSurfaceExplorer(true, 10.0, 0.0, -0.80, {0.0, 0.0});
    const auto wavyBasinRelief =
        buildUnifiedFluidPlanetaryWaterRelief(-2.0, 2.0f, {0.34f, 0.30f, 0.24f}, 1.4f, 6.5f, 78940U);

    // 1. Live gameplay cold-start (forceReset=false, explicitStepOverride=-1.0f): Frame 1 at t=0 runs wavelets/caustics
    //    only; Frame 2 at t=1/30 must still cold-initialize Layer A from ColumnContextClipmap (depth ~= 2.0 m) &
    //    Layer B particle pool cleanly (activeCount == 0).
    render::world::PlanetSurfaceRenderer liveStartRenderer;
    if (!liveStartRenderer.initialize(graphicsDevice)) {
        return false;
    }
    render::world::PlanetSurfaceDrawOptions liveOptions{};
    liveOptions.liveSurfaceElapsedSeconds = 0.0;
    liveOptions.forceResetUnifiedFluidSimulation = false;
    liveOptions.explicitUnifiedFluidStepDeltaSecondsOverride = -1.0f;
    const auto liveFrameOne = renderUnifiedFluidFrame(graphicsDevice, liveStartRenderer, skyTextures, explorer,
                                                      wavyBasinRelief, sunSky, atmosphere, liveOptions, 160U, 100U);
    liveOptions.liveSurfaceElapsedSeconds = 1.0 / 30.0;
    const auto liveFrameTwo = renderUnifiedFluidFrame(graphicsDevice, liveStartRenderer, skyTextures, explorer,
                                                      wavyBasinRelief, sunSky, atmosphere, liveOptions, 160U, 100U);
    std::vector<glm::vec4> liveRingZero;
    std::array<std::uint32_t, unifiedFluidCounterBufferWordCount> liveCounters{};
    bool liveStartPassed = false;
    double liveCenterDepthMeters = 0.0;
    if (liveFrameOne && liveFrameTwo &&
        liveStartRenderer.unifiedFluidRenderer().readbackShallowWaterRingZeroSynchronously(liveRingZero) &&
        liveStartRenderer.unifiedFluidRenderer().readbackSimulationCountersSynchronously(liveCounters) &&
        liveRingZero.size() == static_cast<std::size_t>(unifiedFluidShallowWaterRingCellsPerSide) *
                                   unifiedFluidShallowWaterRingCellsPerSide) {
        const std::size_t centerIndex = static_cast<std::size_t>(unifiedFluidShallowWaterRingCellsPerSide / 2U) *
                                            unifiedFluidShallowWaterRingCellsPerSide +
                                        (unifiedFluidShallowWaterRingCellsPerSide / 2U);
        liveCenterDepthMeters = static_cast<double>(liveRingZero[centerIndex].x);
        liveStartPassed = std::abs(liveCenterDepthMeters - 2.0) < 0.05 && liveCounters[5U] == 0U;
    }

    // 2. Open-water transient 3D particle persistence across subsequent zero-impulse steps (with default step mode) +
    //    dry-scene reset clearing shallowWaterMassExchangeBuffer cleanly to 0.0 m.
    const FluidMaterialCatalog catalog = buildDefaultFluidMaterialCatalog();
    const FluidMaterialPropertyRow& aqueousRow = catalog.rows[diluteAqueousFluidRowIndex];
    const FluidParticleImpulseInjection splashImpulse{
        .centerChartAndRadiusMeters = {0.0f, 3.5f, 0.0f, 1.4f},
        .velocityAndVolumeRate = {1.5f, -0.8f, 0.0f, 18.0f},
        .thermalAndRheologyParameters = {aqueousRow.densityViscosityActivationReference.w,
                                         aqueousRow.densityViscosityActivationReference.y,
                                         aqueousRow.yieldTensionRefractiveDispersion.x,
                                         aqueousRow.densityViscosityActivationReference.x},
        .opticalAndEmissionBudget = {aqueousRow.yieldTensionRefractiveDispersion.y, 0.15f, 0.08f, 40.0f},
    };
    const std::array<FluidParticleImpulseInjection, 1U> splashArray{{splashImpulse}};
    liveOptions.liveSurfaceElapsedSeconds = 2.0 / 30.0;
    liveOptions.fluidImpulseInjections = splashArray;
    const auto splashEmitFrame = renderUnifiedFluidFrame(graphicsDevice, liveStartRenderer, skyTextures, explorer,
                                                         wavyBasinRelief, sunSky, atmosphere, liveOptions, 160U, 100U);
    liveOptions.liveSurfaceElapsedSeconds = 3.0 / 30.0;
    liveOptions.fluidImpulseInjections = {};
    const auto splashPersistFrame =
        renderUnifiedFluidFrame(graphicsDevice, liveStartRenderer, skyTextures, explorer, wavyBasinRelief, sunSky,
                                atmosphere, liveOptions, 160U, 100U);
    std::array<std::uint32_t, unifiedFluidCounterBufferWordCount> persistCounters{};
    const bool splashPersisted =
        splashEmitFrame && splashPersistFrame &&
        liveStartRenderer.unifiedFluidRenderer().readbackSimulationCountersSynchronously(persistCounters) &&
        persistCounters[5U] >= 16U;

    const auto calmResetBasinRelief =
        buildUnifiedFluidPlanetaryWaterRelief(-1.0, 1.0f, {0.26f, 0.24f, 0.20f}, 0.0f, 0.0f, 78941U);
    render::world::PlanetSurfaceDrawOptions resetBasinOptions{};
    resetBasinOptions.forceResetUnifiedFluidSimulation = true;
    resetBasinOptions.explicitUnifiedFluidStepDeltaSecondsOverride = 0.0f;
    const auto resetZeroFrame =
        renderUnifiedFluidFrame(graphicsDevice, liveStartRenderer, skyTextures, explorer, calmResetBasinRelief, sunSky,
                                atmosphere, resetBasinOptions, 160U, 100U);
    resetBasinOptions.forceResetUnifiedFluidSimulation = false;
    resetBasinOptions.explicitUnifiedFluidStepDeltaSecondsOverride = 1.0f / 30.0f;
    const auto resetStepFrame =
        renderUnifiedFluidFrame(graphicsDevice, liveStartRenderer, skyTextures, explorer, calmResetBasinRelief, sunSky,
                                atmosphere, resetBasinOptions, 160U, 100U);
    std::vector<glm::vec4> resetRingZero;
    float maximumResetDepthDriftMeters = 0.0f;
    bool dryResetClean = false;
    if (resetZeroFrame && resetStepFrame &&
        liveStartRenderer.unifiedFluidRenderer().readbackShallowWaterRingZeroSynchronously(resetRingZero)) {
        for (const glm::vec4& cell : resetRingZero) {
            maximumResetDepthDriftMeters = std::max(maximumResetDepthDriftMeters, std::abs(cell.x - 1.0f));
        }
        dryResetClean = maximumResetDepthDriftMeters < 1.0e-3f;
    }
    liveStartRenderer.release();

    // 3. Layer C opaque solid-terrain occlusion: place a solid +16 m wall directly between camera (0, 14) and jet (0,
    // 0)
    //    so particles behind the wall are rejected against VisBuffer depth (0 leaked particle pixels on wall center).
    const auto occlusionExplorer = makeTestSurfaceExplorer(true, 6.0, 0.0, -0.35, {0.0, 14.0});
    const auto wallRelief = buildUnifiedFluidCustomBathymetryRelief(
        occlusionExplorer, 2.0, 24U, 0.0f, 0.0f, {1.0f, 0.0f, 0.0f}, 78942U,
        [](double eastMeters, double southMeters, double& bedElevationMetersOut, float& waterDepthMetersOut,
           float& waveExposureOut, glm::vec3& bedAlbedoRgbOut) {
            const bool insideWall = std::abs(eastMeters) <= 14.0 && southMeters >= 4.0 && southMeters <= 10.0;
            bedElevationMetersOut = insideWall ? 16.0 : 0.0;
            waterDepthMetersOut = 0.0f;
            waveExposureOut = 0.0f;
            bedAlbedoRgbOut = {0.28f, 0.26f, 0.24f};
        });
    render::world::PlanetSurfaceRenderer occlusionRenderer;
    bool occlusionPassed = false;
    std::size_t leakedCenterWallPixels = 0U;
    if (occlusionRenderer.initialize(graphicsDevice)) {
        const FluidParticleImpulseInjection behindWallJet{
            .centerChartAndRadiusMeters = {0.0f, 4.2f, -2.0f, 1.4f},
            .velocityAndVolumeRate = {0.0f, -0.5f, 0.0f, 18.0f},
            .thermalAndRheologyParameters = {aqueousRow.densityViscosityActivationReference.w,
                                             aqueousRow.densityViscosityActivationReference.y,
                                             aqueousRow.yieldTensionRefractiveDispersion.x,
                                             aqueousRow.densityViscosityActivationReference.x},
            .opticalAndEmissionBudget = {aqueousRow.yieldTensionRefractiveDispersion.y, 0.15f, 0.08f, 48.0f},
        };
        const std::array<FluidParticleImpulseInjection, 1U> wallJetArray{{behindWallJet}};
        for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
            render::world::PlanetSurfaceDrawOptions wallOptions{};
            wallOptions.explicitUnifiedFluidStepDeltaSecondsOverride = 1.0f / 30.0f;
            wallOptions.forceResetUnifiedFluidSimulation = (stepIndex == 0);
            wallOptions.fluidImpulseInjections = wallJetArray;
            wallOptions.enableShorelineWavelets = false;
            wallOptions.enableRefractiveWaterCaustics = false;
            wallOptions.enableUnderwaterGodRays = false;
            if (!renderUnifiedFluidFrame(graphicsDevice, occlusionRenderer, skyTextures, occlusionExplorer, wallRelief,
                                         sunSky, atmosphere, wallOptions, 160U, 100U)) {
                break;
            }
        }
        std::vector<float> occludedRawDepth;
        std::vector<float> occludedFilteredDepth;
        std::uint32_t occludedWidth = 0U;
        std::uint32_t occludedHeight = 0U;
        if (occlusionRenderer.unifiedFluidRenderer().readbackNarrowRangeDepthTexturesSynchronously(
                occludedRawDepth, occludedFilteredDepth, occludedWidth, occludedHeight) &&
            occludedWidth == 160U && occludedHeight == 100U) {
            for (std::uint32_t row = 25U; row < 75U; ++row) {
                for (std::uint32_t column = 45U; column < 115U; ++column) {
                    if (occludedRawDepth[static_cast<std::size_t>(row) * occludedWidth + column] > 1.0e-3f) {
                        ++leakedCenterWallPixels;
                    }
                }
            }
            occlusionPassed = (leakedCenterWallPixels == 0U);
        }
        occlusionRenderer.release();
    }

    // 4. Cancelled-submission rollback parity: encode a frame on a fresh renderer, cancel command buffer + call
    //    finishSubmission(false), then render cleanly and assert 0.0 max RGB delta against an untouched renderer.
    render::world::PlanetSurfaceRenderer cancelledRenderer;
    render::world::PlanetSurfaceRenderer controlRenderer;
    double cancelledParityDelta = 255.0;
    bool cancelledRollbackPassed = false;
    if (cancelledRenderer.initialize(graphicsDevice) && controlRenderer.initialize(graphicsDevice)) {
        render::world::PlanetSurfaceDrawOptions rollbackOptions{};
        rollbackOptions.allowStaggeredClipmapReset = false;
        rollbackOptions.exposureAdaptationDeltaSeconds = 0.0f;
        rollbackOptions.blueNoiseDitherFrameIndexOverride = 0U;
        rollbackOptions.surfaceAtmosphericPressureScale = 1.0f;
        rollbackOptions.atmosphericScaleHeightMeters = static_cast<float>(atmosphere.state.scaleHeightMeters);
        rollbackOptions.atmosphericOptics = atmosphere.optics;
        rollbackOptions.depthTargetWidthPixels = 160U;
        rollbackOptions.depthTargetHeightPixels = 100U;
        rollbackOptions.liveSurfaceElapsedSeconds = 0.10;
        rollbackOptions.explicitUnifiedFluidStepDeltaSecondsOverride = 1.0f / 30.0f;

        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(160U, 100U);
        const SDL_GPUTextureCreateInfo scratchTargetInformation{
            .type = SDL_GPU_TEXTURETYPE_2D,
            .format = graphicsDevice.swapchainFormat(),
            .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
            .width = 160U,
            .height = 100U,
            .layer_count_or_depth = 1U,
            .num_levels = 1U,
            .sample_count = SDL_GPU_SAMPLECOUNT_1,
        };
        SDL_GPUTexture* scratchColor = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &scratchTargetInformation);
        SDL_GPUCommandBuffer* cancelledCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (depthTarget != nullptr && scratchColor != nullptr && cancelledCommands != nullptr) {
            static_cast<void>(cancelledRenderer.draw(cancelledCommands, scratchColor, depthTarget, skyTextures,
                                                     explorer, unifiedFluidTestPlanetRadiusMeters, 1.6f, sunSky,
                                                     &wavyBasinRelief, rollbackOptions));
            SDL_CancelGPUCommandBuffer(cancelledCommands);
            cancelledRenderer.finishSubmission(false);
        }
        if (scratchColor != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), scratchColor);
        }

        const auto recoveredFrame =
            renderUnifiedFluidFrame(graphicsDevice, cancelledRenderer, skyTextures, explorer, wavyBasinRelief, sunSky,
                                    atmosphere, rollbackOptions, 160U, 100U);
        const auto controlFrame =
            renderUnifiedFluidFrame(graphicsDevice, controlRenderer, skyTextures, explorer, wavyBasinRelief, sunSky,
                                    atmosphere, rollbackOptions, 160U, 100U);
        if (recoveredFrame && controlFrame) {
            cancelledParityDelta = measurePatchMaximumRgbDelta(*recoveredFrame, *controlFrame, 0, 0, 160, 100);
            cancelledRollbackPassed = (cancelledParityDelta == 0.0);
        }
    }
    cancelledRenderer.release();
    controlRenderer.release();

    const bool passed =
        liveStartPassed && splashPersisted && dryResetClean && occlusionPassed && cancelledRollbackPassed;
    std::printf(
        "[unified-gpu-fluid] review-hardening: liveStart(depth=%.3fm count=%u ok=%d) "
        "splashPersist(count=%u ok=%d) massExchangeReset(maxDrift=%.5fm ok=%d) wallOcclusion(leakedPx=%zu ok=%d) "
        "cancelRollback(delta=%.1f ok=%d) -> %s\n",
        liveCenterDepthMeters, liveCounters[5U], liveStartPassed ? 1 : 0, persistCounters[5U], splashPersisted ? 1 : 0,
        maximumResetDepthDriftMeters, dryResetClean ? 1 : 0, leakedCenterWallPixels, occlusionPassed ? 1 : 0,
        cancelledParityDelta, cancelledRollbackPassed ? 1 : 0, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool verifyUnifiedGpuFluidPipelineGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyEmbeddedUnifiedFluidShadersPresent() || !verifyFluidContinuumCpuReferenceLaws()) {
        return false;
    }

    const ClearAtmosphereTestBundle atmosphere = buildClearEarthAtmosphereTestBundle();
    render::world::PlanetSurfaceRenderer renderer;
    render::world::SpaceSkyTextures skyTextures;
    if (!renderer.initialize(graphicsDevice) || !skyTextures.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[unified-gpu-fluid] Failed initializing PlanetSurfaceRenderer or SpaceSkyTextures.\n");
        skyTextures.release();
        renderer.release();
        return false;
    }

    bool passed = true;
    passed &= verifyLayerAShallowWaterAndRheologyGpu(graphicsDevice, renderer, skyTextures, atmosphere);
    passed &= verifyLayerBParticlesAndLayerCNarrowRangeGpu(graphicsDevice, renderer, skyTextures, atmosphere);
    passed &= verifyShorelineWaveletsGpu(graphicsDevice, renderer, skyTextures, atmosphere);
    passed &= verifyRefractiveCausticsAndUnderwaterGodRaysGpu(graphicsDevice, renderer, skyTextures, atmosphere);
    passed &= verifyReviewHardeningContractsGpu(graphicsDevice, skyTextures, atmosphere);

    skyTextures.release();
    renderer.release();
    return passed;
}

} // namespace derivean::application::test
