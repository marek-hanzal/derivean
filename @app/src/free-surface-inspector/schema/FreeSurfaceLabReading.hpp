#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "conductive-layer-column/schema/ConductiveLayer.hpp"
#include <span>

namespace derivean::application {

struct FreeSurfaceLabReading {
    std::span<const double> surfaceOffsetsMeters;
    std::span<const simulation::conductiveLayerColumn::ConductiveLayer> centerLayers;
    const simulation::conductiveLayerColumn::ConductiveColumnProperties* columnProperties = nullptr;
    bool flatStart = false;
    bool covered = false;
    bool jumping = false;
    bool solid = false;
    bool complete = false;
    double elapsedSeconds = 0.0;
    double initialReliefMeters = 0.0;
    double centerDepthMeters = 0.0;
    double surfaceTemperatureKelvin = 0.0;
    double peakFlowMetersPerSecond = 0.0;
    double radiatedJoules = 0.0;
    double relativeEnergyDrift = 0.0;
    std::span<const double> lidPressureAnomaliesPascals;
};

} // namespace derivean::application
