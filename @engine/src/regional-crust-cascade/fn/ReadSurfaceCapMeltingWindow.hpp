#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::regionalCrustCascade {

// Visits each positive-thickness species entry in the topmost active surface-cap multi-species CSR inventory for one
// Voronoi cell. Returns true when at least one inventory entry was visited (shared zero-clone helper for EOS density,
// viscosity, and solidus/liquidus mixture calculations).
template <typename Visitor>
[[nodiscard]] inline bool visitSurfaceCapMultiSpeciesInventory(
    const simulation::crustalSurface::CrustalSurfaceState& crustalSurface, std::uint32_t cellIndex,
    Visitor&& visitor) noexcept {
    const std::uint32_t capLayer = simulation::crustalSurface::surfaceCapLayerIndex;
    const auto& capInventory = crustalSurface.layerMultiSpeciesInventories[capLayer];
    if (capInventory.cellIndices.empty() || capInventory.entryOffsets.size() != capInventory.cellIndices.size() + 1U) {
        return false;
    }
    const auto iterator = std::lower_bound(capInventory.cellIndices.begin(), capInventory.cellIndices.end(), cellIndex);
    if (iterator == capInventory.cellIndices.end() || *iterator != cellIndex) {
        return false;
    }
    const std::size_t cellSlot = static_cast<std::size_t>(std::distance(capInventory.cellIndices.begin(), iterator));
    const std::size_t beginEntry = capInventory.entryOffsets[cellSlot];
    const std::size_t endEntry =
        std::min<std::size_t>(capInventory.entryOffsets[cellSlot + 1U], capInventory.speciesEntries.size());
    bool visitedAny = false;
    for (std::size_t entryIndex = beginEntry; entryIndex < endEntry; ++entryIndex) {
        const auto& entry = capInventory.speciesEntries[entryIndex];
        if (!std::isfinite(entry.thicknessMeters) || !(entry.thicknessMeters > 0.0f)) {
            continue;
        }
        visitor(entry.speciesKey, static_cast<double>(entry.thicknessMeters));
        visitedAny = true;
    }
    return visitedAny;
}

struct SurfaceCapMeltingWindowKelvin {
    double solidusKelvin = 1'200.0;
    double liquidusKelvin = 1'400.0;
};

// Reads thickness-weighted EOS solidus and liquidus temperatures [K] for the topmost active surface-cap species from
// the complete multi-species CSR inventory first, falling back to the top-2 summary only for single-species cells.
[[nodiscard]] inline SurfaceCapMeltingWindowKelvin readSurfaceCapMeltingWindowKelvin(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface,
    const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup, std::uint32_t cellIndex) noexcept {
    SurfaceCapMeltingWindowKelvin window{};
    if (crustalSurface == nullptr || cellIndex >= crustalSurface->cellCount) {
        return window;
    }

    const auto readSpeciesWindow = [&](std::uint8_t speciesKey, double& solidusOut, double& liquidusOut) noexcept {
        solidusOut = 1'200.0;
        liquidusOut = 1'400.0;
        if (speciesKey < simulation::crustalSurface::maximumIndexedSpeciesKey &&
            speciesLookup.equations[speciesKey] != nullptr) {
            const auto& equation = *speciesLookup.equations[speciesKey];
            if (equation.solidus.referenceTemperatureKelvin > 100.0) {
                solidusOut = equation.solidus.referenceTemperatureKelvin;
                const double bandFallback = solidusOut + std::max(equation.meltingBandKelvin, 40.0);
                if (equation.liquidus.has_value() &&
                    equation.liquidus->referenceTemperatureKelvin > solidusOut + 10.0) {
                    liquidusOut = equation.liquidus->referenceTemperatureKelvin;
                } else {
                    liquidusOut = bandFallback;
                }
            }
        }
    };

    double totalThickness = 0.0;
    double solidusSum = 0.0;
    double liquidusSum = 0.0;
    if (visitSurfaceCapMultiSpeciesInventory(*crustalSurface, cellIndex,
                                             [&](std::uint8_t speciesKey, double thicknessMeters) noexcept {
                                                 double entrySolidus = 0.0;
                                                 double entryLiquidus = 0.0;
                                                 readSpeciesWindow(speciesKey, entrySolidus, entryLiquidus);
                                                 totalThickness += thicknessMeters;
                                                 solidusSum += thicknessMeters * entrySolidus;
                                                 liquidusSum += thicknessMeters * entryLiquidus;
                                             }) &&
        totalThickness > 0.0) {
        window.solidusKelvin = solidusSum / totalThickness;
        window.liquidusKelvin = std::max(liquidusSum / totalThickness, window.solidusKelvin + 20.0);
        return window;
    }

    const std::uint32_t capLayer = simulation::crustalSurface::surfaceCapLayerIndex;
    if (cellIndex < crustalSurface->layerPrimarySpeciesKeys[capLayer].size()) {
        const std::uint8_t primaryKey = crustalSurface->layerPrimarySpeciesKeys[capLayer][cellIndex];
        const std::uint8_t secondaryKey = crustalSurface->layerSecondarySpeciesKeys[capLayer][cellIndex];
        const double secondaryFraction =
            static_cast<double>(crustalSurface->layerSecondaryFractionBytes[capLayer][cellIndex]) / 255.0;
        double primarySolidus = 0.0;
        double primaryLiquidus = 0.0;
        readSpeciesWindow(primaryKey, primarySolidus, primaryLiquidus);
        if (secondaryKey != 0U && secondaryFraction > 0.0) {
            double secondarySolidus = 0.0;
            double secondaryLiquidus = 0.0;
            readSpeciesWindow(secondaryKey, secondarySolidus, secondaryLiquidus);
            window.solidusKelvin = (1.0 - secondaryFraction) * primarySolidus + secondaryFraction * secondarySolidus;
            window.liquidusKelvin =
                std::max((1.0 - secondaryFraction) * primaryLiquidus + secondaryFraction * secondaryLiquidus,
                         window.solidusKelvin + 20.0);
        } else {
            window.solidusKelvin = primarySolidus;
            window.liquidusKelvin = std::max(primaryLiquidus, primarySolidus + 20.0);
        }
    }
    return window;
}

// Smooth C^1 thermodynamic melt-mobility fraction in [0, 1] across [solidus, liquidus].
// Strictly independent of transient surfaceFluidHeatFluxWattsPerSquareMeter so cold solidified rock (T <= solidus)
// NEVER shifts elevation when residual heat flux decays to zero.
[[nodiscard]] inline double computeRegionalSurfaceFluidMobilityFraction(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface,
    const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup, std::uint32_t cellIndex) noexcept {
    if (crustalSurface == nullptr || cellIndex >= crustalSurface->cellCount ||
        cellIndex >= crustalSurface->surfaceSkinTemperatureKelvin.size()) {
        return 0.0;
    }
    const float skinKelvin = crustalSurface->surfaceSkinTemperatureKelvin[cellIndex];
    if (!std::isfinite(skinKelvin)) {
        return 0.0;
    }
    const auto window = readSurfaceCapMeltingWindowKelvin(crustalSurface, speciesLookup, cellIndex);
    const double meltingSpanKelvin = std::max(window.liquidusKelvin - window.solidusKelvin, 20.0);
    const double meltProgress =
        std::clamp((static_cast<double>(skinKelvin) - window.solidusKelvin) / meltingSpanKelvin, 0.0, 1.0);
    return meltProgress * meltProgress * (3.0 - 2.0 * meltProgress);
}

} // namespace derivean::engine::regionalCrustCascade
