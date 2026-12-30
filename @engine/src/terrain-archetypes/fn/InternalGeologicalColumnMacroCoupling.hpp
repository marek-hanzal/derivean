#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/GeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"

#include <algorithm>
#include <array>
#include <variant>

namespace derivean::engine::terrainArchetypes::detail {

// Extracts purely physical local surface coupling scalars from an already-evaluated macro point sample (zero extra
// field evaluations) so Pass 1-5 VolumeStack laws respond identically in Band A and Band B without named entities.
[[nodiscard]] inline GeologicalColumnMacroCoupling extractGeologicalColumnMacroCoupling(
    const ArchetypeCachedPointSample& cachedPoint, double solidBedElevationMeters,
    double baseMacroElevationMeters) noexcept {
    GeologicalColumnMacroCoupling coupling{};
    coupling.localMacroReliefMeters =
        sanitizeFiniteDouble(solidBedElevationMeters, 0.0) - sanitizeFiniteDouble(baseMacroElevationMeters, 0.0);
    if (!cachedPoint.valid) {
        return coupling;
    }

    if (const auto* sample = std::get_if<BolideImpactPointSample>(&cachedPoint.payload)) {
        coupling.localSurfaceDebrisCoverFraction =
            std::clamp(0.85 * sample->slumpChuteTalusMask + 0.60 * sample->terraceBenchMask, 0.0, 1.0);
        coupling.localDifferentialCarvingGate = std::clamp(
            std::max({sample->rimScarpMask, sample->centralUpliftMask, 0.65 * sample->radialRidgeCrestMask}) *
                (1.0 - 0.85 * sample->craterFloorMask),
            0.12, 1.0);
        coupling.localSoilMantleRetentionFactor = 0.0;
        return coupling;
    }

    if (const auto* sample = std::get_if<GlacialCryospherePointSample>(&cachedPoint.payload)) {
        const double nunatakRockMask = evaluateHermiteSmoothStep(0.14, 0.68, sample->nunatakExposure);
        coupling.localCryosphereIceMask =
            std::clamp((1.0 - 0.92 * nunatakRockMask) * (1.0 - 0.72 * sample->wallRockTrimlineMask), 0.0, 1.0);
        coupling.localCryosphereCrevasseStrain =
            std::clamp(std::max({sample->crevasseDepthFraction, 0.52 * sample->crevasseRimWeight,
                                 0.24 * sample->ogiveBlueIceFraction}),
                       0.0, 1.0);
        coupling.localSurfaceDebrisCoverFraction =
            std::clamp(std::max(sample->medialMoraineWeight, sample->lateralMoraineWeight), 0.0, 1.0);
        coupling.localSoilMantleRetentionFactor = 0.0;
        // Zero bedrock differential carving/jointing under the smooth ice tongue; full fracture carving on nunataks.
        coupling.localDifferentialCarvingGate =
            std::clamp(std::max(nunatakRockMask, 0.85 * sample->wallRockTrimlineMask), 0.0, 1.0);
        return coupling;
    }

    if (const auto* sample = std::get_if<CarbonateCascadePointSample>(&cachedPoint.payload)) {
        coupling.localSurfaceFluidMask = std::clamp(sample->poolWaterMask, 0.0, 1.0);
        coupling.localSurfaceFluidWetness =
            std::clamp(std::max({sample->poolWaterMask, sample->spillwayWaterfallMask, sample->waterfallSplashMask,
                                 0.48 * sample->damCurtainWallMask}),
                       0.0, 1.0);
        coupling.localSoilMantleRetentionFactor =
            std::clamp(1.0 - std::max({sample->corridorInteriorMask, sample->travertineRimMask,
                                       sample->damCurtainWallMask, sample->poolWaterMask}),
                       0.0, 1.0);
        // Keep corridor differential carving gate spatially smooth across pools and terrace steps (1-Lipschitz safe);
        // the 3D undercut terrace ledge operator naturally reduces to identity on flat pool interiors.
        coupling.localDifferentialCarvingGate =
            std::clamp(sample->corridorInteriorMask * (1.0 - 0.12 * sample->spillwayWaterfallMask), 0.0, 1.0);
        return coupling;
    }

    if (const auto* sample = std::get_if<HumusCanopyFloorPointSample>(&cachedPoint.payload)) {
        coupling.localSurfaceFluidMask = std::clamp(sample->streamWaterMask, 0.0, 1.0);
        coupling.localSurfaceFluidWetness = std::clamp(
            std::max({sample->streamWaterMask, 0.72 * sample->gravelBarMask, 0.36 * sample->tributaryBedMask}), 0.0,
            1.0);
        coupling.localSurfaceDebrisCoverFraction =
            std::clamp(sample->gravelBarMask * (1.0 - sample->streamWaterMask), 0.0, 1.0);
        coupling.localSoilMantleRetentionFactor =
            std::clamp((1.0 - sample->streamWaterMask) * (1.0 - 0.85 * sample->gravelBarMask), 0.0, 1.0);
        coupling.localDifferentialCarvingGate = std::clamp(
            (1.0 - evaluateHermiteSmoothStep(0.02, 0.25, sample->streamWaterMask)) * sample->cutBankWallMask * 0.72,
            0.0, 1.0);
        return coupling;
    }

    return coupling;
}

inline void applyGeologicalColumnMacroCoupling(const GeologicalColumnMacroCoupling& coupling,
                                               PreparedGeologicalColumnStack& stackInOut) noexcept {
    stackInOut.localMacroReliefMeters = sanitizeFiniteDouble(coupling.localMacroReliefMeters, 0.0);
    stackInOut.localSurfaceFluidMask = static_cast<float>(sanitizeClampedUnitDouble(coupling.localSurfaceFluidMask));
    stackInOut.localSurfaceFluidWetness =
        static_cast<float>(sanitizeClampedUnitDouble(coupling.localSurfaceFluidWetness));
    stackInOut.localSurfaceDebrisCoverFraction =
        static_cast<float>(sanitizeClampedUnitDouble(coupling.localSurfaceDebrisCoverFraction));
    stackInOut.localCryosphereIceMask = static_cast<float>(sanitizeClampedUnitDouble(coupling.localCryosphereIceMask));
    stackInOut.localCryosphereCrevasseStrain =
        static_cast<float>(sanitizeClampedUnitDouble(coupling.localCryosphereCrevasseStrain));
    stackInOut.localSoilMantleRetentionFactor =
        static_cast<float>(sanitizeClampedUnitDouble(coupling.localSoilMantleRetentionFactor));
    stackInOut.localDifferentialCarvingGate =
        static_cast<float>(sanitizeClampedUnitDouble(coupling.localDifferentialCarvingGate));
}

[[nodiscard]] inline GeologicalColumnMacroCoupling blendGeologicalColumnMacroCouplings(
    const std::array<GeologicalColumnMacroCoupling, 4U>& corners, const std::array<double, 4U>& weights) noexcept {
    const auto mixField = [&](double GeologicalColumnMacroCoupling::* memberPointer) noexcept -> double {
        return weights[0U] * (corners[0U].*memberPointer) + weights[1U] * (corners[1U].*memberPointer) +
               weights[2U] * (corners[2U].*memberPointer) + weights[3U] * (corners[3U].*memberPointer);
    };
    return GeologicalColumnMacroCoupling{
        .localMacroReliefMeters = mixField(&GeologicalColumnMacroCoupling::localMacroReliefMeters),
        .localSurfaceFluidMask = mixField(&GeologicalColumnMacroCoupling::localSurfaceFluidMask),
        .localSurfaceFluidWetness = mixField(&GeologicalColumnMacroCoupling::localSurfaceFluidWetness),
        .localSurfaceDebrisCoverFraction = mixField(&GeologicalColumnMacroCoupling::localSurfaceDebrisCoverFraction),
        .localCryosphereIceMask = mixField(&GeologicalColumnMacroCoupling::localCryosphereIceMask),
        .localCryosphereCrevasseStrain = mixField(&GeologicalColumnMacroCoupling::localCryosphereCrevasseStrain),
        .localSoilMantleRetentionFactor = mixField(&GeologicalColumnMacroCoupling::localSoilMantleRetentionFactor),
        .localDifferentialCarvingGate = mixField(&GeologicalColumnMacroCoupling::localDifferentialCarvingGate),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
