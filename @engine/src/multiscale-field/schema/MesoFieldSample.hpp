#pragma once

namespace derivean::engine::multiscaleField {

// Mesoscale (~2-15 km) zero-mean structural skeleton partitioning ridges, slopes, valleys, escarpments, and basins.
struct MesoFieldSample {
    double ridgeSpineFactor = 0.0;
    double midslopeGradientFactor = 0.0;
    double valleyFloorWeight = 0.0;
    double plateauEscarpmentWeight = 0.0;
    double drainageChannelProximity = 0.0;
    double enclosedBasinWeight = 0.0;
    double signedMesoReliefMeters = 0.0;

    bool operator==(const MesoFieldSample&) const = default;
};

} // namespace derivean::engine::multiscaleField
