#pragma once

#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "column-hydrosphere/fn/EvaluateOceanWindAndFetch.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::surfaceExplorer {

// Populates per-column authoritative ocean wind-wave JONSWAP fields from PlanetColumns via columnHydrosphere.
inline void populateHydrosphereWindWaveFields(
    const planetRun::Snapshot& snapshot, bool anySurfaceWater,
    const simulation::columnClimate::TwoDimensionalSurfaceWindField& sharedSurfaceWindField, core::WorkQueue* workQueue,
    SurfaceHydrosphereReliefFields& hydrosphereOut) {
    static_cast<void>(sharedSurfaceWindField);
    const auto* columns = snapshot.columns();
    if (columns == nullptr) {
        return;
    }
    hydrosphereOut.surfaceGravityMetersPerSecondSquared =
        std::max(columns->parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    if (!anySurfaceWater || !columns->parameters.enableAtmosphere ||
        !(columns->atmosphere.surfacePressurePascals > 0.0)) {
        return;
    }
    const double elapsedSeconds = snapshot.sample ? snapshot.sample->time.elapsedSeconds.toDouble() : 0.0;
    // Post-merge swap target: evaluatePlanetaryOceanWindAndFetch(*columns, sharedSurfaceWindField, workQueue).
    const auto windWaveField =
        simulation::columnHydrosphere::evaluatePlanetaryOceanWindAndFetch(*columns, elapsedSeconds, workQueue);
    if (!windWaveField.hasAnyWindWaves || windWaveField.columnSamples.empty()) {
        return;
    }
    const std::size_t cellCount = windWaveField.columnSamples.size();
    hydrosphereOut.cellOceanSignificantWaveHeightMeters.resize(cellCount, 0.0f);
    hydrosphereOut.cellOceanPeakWavePeriodSeconds.resize(cellCount, 0.0f);
    hydrosphereOut.cellOceanWindDirectionX.resize(cellCount, 0.0f);
    hydrosphereOut.cellOceanWindDirectionY.resize(cellCount, 0.0f);
    hydrosphereOut.cellOceanWindDirectionZ.resize(cellCount, 0.0f);
    hydrosphereOut.cellMarginalIcePenetrationMeters.resize(cellCount, 0.0f);
    hydrosphereOut.cellSeaIceFlexuralBreakupFraction.resize(cellCount, 0.0f);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& sample = windWaveField.columnSamples[cellIndex];
        hydrosphereOut.cellOceanSignificantWaveHeightMeters[cellIndex] = sample.significantWaveHeightMeters;
        hydrosphereOut.cellOceanPeakWavePeriodSeconds[cellIndex] = sample.peakWavePeriodSeconds;
        hydrosphereOut.cellOceanWindDirectionX[cellIndex] = sample.dominantWaveDirectionX;
        hydrosphereOut.cellOceanWindDirectionY[cellIndex] = sample.dominantWaveDirectionY;
        hydrosphereOut.cellOceanWindDirectionZ[cellIndex] = sample.dominantWaveDirectionZ;
        hydrosphereOut.cellMarginalIcePenetrationMeters[cellIndex] = sample.marginalIcePenetrationMeters;
        hydrosphereOut.cellSeaIceFlexuralBreakupFraction[cellIndex] = sample.seaIceFlexuralBreakupFraction;
    }
}

} // namespace derivean::engine::surfaceExplorer
