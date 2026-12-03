#pragma once

namespace derivean::mantle {

struct MantleWaterPartition {
    double meltKgM2;
    double isolatedKgM2;
    double trappedKgM2;
};

struct MantleWaterInput {
    double equilibratingMeltKgM2{}; // kg/m² mantle melt in the previous volatile partition
    double dissolvedWaterVolume{};  // m³ liquid equivalent dissolved in mantle melt
    double trappedWaterVolume{};    // m³ liquid equivalent retained in mantle cumulates
    double surfacePressurePa{};     // Pa surface confining pressure
    double lithosphereM{};          // m area-weighted conductive lid thickness
    bool magmaOceanClosed{};        // true once connected magma ocean acquires a stiff lid
};

double dissolvedWaterCapacity(double meltKgM2);
MantleWaterPartition mantleWaterAt(const MantleWaterInput& input, double potentialKelvin);

} // namespace derivean::mantle
